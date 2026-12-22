#!/usr/bin/env python3
"""Self-contained certified verifier for PC-006251 partial result.

Verifies:
  1. Complete forensic audit (incl. full 8,192-row exact diagonalization) of
     the sanitized 4-task exploratory Fano-Anderson / Friedrichs-Lee toy proxy
     bundle (audited_data.json.gz), distinguishing the 817 semi-infinite labels
     (|g| > 2 - k^2) from the 811 finite-chain out-of-band states
     (|g| > 2 - k^2*(L-1)/L).
  2. Theorem 1: Exact (1+1)D SU(2) LSH physical-sector dimensions (cross-checked
     against Banuls et al. 2017 App. A total counts and Davoudi-Raychowdhury-
     Shaw 2021 Table 5 count 19,404 at N=10, Q=10, q=0), exact N/2 sector
     ceiling, exact N=2 and N=4 Kogut-Susskind <-> LSH spectral equivalence,
     exact single-bond and nested commutator norms, and electric-norm upper
     bound Lambda(Lambda+2)/4.
  3. Theorem 2: Certified outward-rounded exponential-moment / Bessel-tail
     electric-flux truncation bounds Phi(d, rho) and Duhamel error bounds vs
     exact (1+1)D SU(2) LSH real-time dynamics, plus evaluations of our
     sufficient formula with 2x vs 8x (4x-norm) hopping norms and exact N/2
     sector ceiling.
  4. Theorem 3: Certified 1D interaction-picture Lieb-Robinson boundary/volume
     error bounds vs exact N=6 vs N=10 and N=4 vs N=8 dynamics, Debye/Chernoff
     threshold c_* = 4*alpha_* of the Bessel majorant (alpha_* = X_0 of Wang &
     Hazzard 2020 Eq. (49)), and cutoff-dependent observable norm bounds.
  5. Theorem 4: Certified even-odd second-order Suzuki-Trotter bounds (unsplit
     and split SVD-compatible) vs exact matrix exponentials and cross-
     truncation / cross-algorithm estimates vs Davoudi-Shaw-Stryker (2023)
     rho^LSH, plus joint (Lambda, s) error budgets (noting exact N/2 ceiling).
  6. Audit of the weak-coupling approximation in arXiv:2602.18080 (worst-case
     Theta((l_i+1)N^2) linear-tilt scaling, fixed x=16 scan, Fig. 5 regime
     x=100, l_i=12, tau<=0.0285, and joint scaling x=l_i^2 per arXiv:2009.13969
     Eqs. (82)-(84)) and exact N=6,8 vacuum flux and N=8 string-breaking quench
     benchmarks.

All rigorous numerical enclosures use python-flint Arb balls converted strictly
outward via exact arf.man_exp() and Decimal ROUND_FLOOR / ROUND_CEILING.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import pathlib
import sys
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from math import comb

import flint
import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal, expm
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import eigsh, expm_multiply
from sympy import Rational
from sympy.physics.quantum.cg import CG

flint.ctx.dps = 80
HERE = pathlib.Path(__file__).resolve().parent


# ---------------------------------------------------------------------------
# Strictly outward Arb -> Decimal interval formatting (zero inward/degenerate)
# ---------------------------------------------------------------------------

def _arf_to_decimal_exact(x: flint.arf, dps: int, rounding: str) -> Decimal:
    """Convert a finite flint.arf to Decimal with strict directional rounding."""
    if x.is_zero():
        return Decimal(0)
    man, exp = x.man_exp()
    m_i = int(man)
    e_i = int(exp)
    if e_i >= 0:
        num = m_i * (1 << e_i)
        den = 1
    else:
        num = m_i
        den = 1 << (-e_i)
    with localcontext() as ctx:
        ctx.prec = max(dps + 40, 120)
        ctx.rounding = rounding
        return Decimal(num) / Decimal(den)


def arb_enclosure(val: flint.arb, digits: int = 10) -> tuple[Decimal, Decimal, str]:
    """Return strictly outward [lo, hi] Decimal enclosure for an Arb ball."""
    assert val.is_finite(), f"Non-finite Arb value: {val}"
    lo_arb = val.lower()
    hi_arb = val.upper()
    assert lo_arb <= hi_arb, f"Inverted Arb bounds: {lo_arb} > {hi_arb}"
    # Determine decimal scale from magnitude
    mag = max(abs(float(lo_arb)), abs(float(hi_arb)))
    if mag == 0.0:
        q = Decimal(10) ** (-digits)
        return (-q, q, f"[{ -q:.{digits}e}, {q:.{digits}e}]")
    exp10 = math.floor(math.log10(mag))
    place = Decimal(10) ** (exp10 - digits + 1)
    # Round endpoints outward to decimal grid using high-precision exact ratio
    with localcontext() as ctx:
        ctx.prec = max(digits + 60, 120)
        lo_raw = _arf_to_decimal_exact(lo_arb, digits + 20, ROUND_FLOOR)
        hi_raw = _arf_to_decimal_exact(hi_arb, digits + 20, ROUND_CEILING)
        lo_q = (lo_raw / place).to_integral_value(rounding=ROUND_FLOOR) * place
        hi_q = (hi_raw / place).to_integral_value(rounding=ROUND_CEILING) * place
    if lo_q == hi_q:
        # Ensure strictly non-degenerate interval for non-integer certified bounds
        lo_q = lo_q - place
        hi_q = hi_q + place
    assert lo_q < hi_q, f"Degenerate enclosure: {lo_q} >= {hi_q}"
    # Cross-check containment against original Arb ball
    assert flint.arb(str(lo_q)) <= val.lower() and lo_q <= lo_raw
    assert flint.arb(str(hi_q)) >= val.upper() and hi_q >= hi_raw
    fmt = f".{max(digits - 1, 1)}e" if (exp10 < -3 or exp10 >= 6) else f".{max(0, digits - 1 - exp10)}f"
    return lo_q, hi_q, f"[{lo_q:{fmt}}, {hi_q:{fmt}}]"


def arb_upper_float(val: flint.arb) -> float:
    """Strict IEEE-754 upper bound (with 1-ULP upward step if finite)."""
    assert val.is_finite()
    hi_d = _arf_to_decimal_exact(val.upper(), 40, ROUND_CEILING)
    f = float(hi_d)
    if Decimal.from_float(f) < hi_d:
        f = math.nextafter(f, math.inf)
    assert Decimal.from_float(f) >= hi_d
    return f


def arb_from_frac(num: int, den: int) -> flint.arb:
    return flint.arb(num) / flint.arb(den)


def arb_Phi(d: int, rho: flint.arb) -> flint.arb:
    """Exact certified Chernoff bound Phi(d, rho) for d > rho >= 0."""
    da = flint.arb(d)
    if not (rho < da):
        return flint.arb(1)
    if rho.is_zero():
        return flint.arb(0)
    disc = (da * da - rho * rho).sqrt()
    base = rho / (da + disc)
    return (base ** (2 * d)) * (flint.arb(2) * disc).exp()


def arb_duhamel_trunc_bound(N: int, Lam: int, Lam0: int, x: flint.arb, tt: flint.arb, K: int = 128) -> flint.arb:
    """Certified upper bound on 2x(N-1) int_0^{tt} sqrt(Phi(Lam-Lam0, 2xs)) ds."""
    d = Lam - Lam0
    assert d >= 1
    pref = flint.arb(2) * x * flint.arb(N - 1)
    if not (flint.arb(2) * x * tt < flint.arb(d)):
        # Monotone cap at 1 inside integrand
        return pref * tt
    # Upper Riemann sum using monotonicity of Phi(d, 2xs) on [0, d/(2x))
    acc = flint.arb(0)
    ds = tt / flint.arb(K)
    for k in range(1, K + 1):
        s_hi = ds * flint.arb(k)
        # Ensure s_hi uses upper endpoint of interval arithmetic
        rho_hi = flint.arb(2) * x * s_hi
        acc += arb_Phi(d, rho_hi).sqrt()
    riem = pref * ds * acc
    # Also exact analytical bound from sqrt(Phi(d,2xs)) <= (e*x*s/d)^d
    e_val = flint.arb(1).exp()
    ana = pref * (tt / flint.arb(d + 1)) * ((e_val * x * tt / flint.arb(d)) ** d)
    # Return tighter valid upper bound
    if riem.upper() <= ana.upper():
        return riem
    return ana


def arb_bessel_i(n: int, z: flint.arb) -> flint.arb:
    """Certified Arb enclosure for modified Bessel function I_n(z), n >= 0, z >= 0."""
    assert n >= 0
    if z.is_zero():
        return flint.arb(1) if n == 0 else flint.arb(0)
    hz = z / flint.arb(2)
    hz2 = hz * hz
    term = (hz ** n) / flint.arb(math.factorial(n))
    total = term
    k = 0
    while True:
        k += 1
        term = term * hz2 / flint.arb(k * (n + k))
        total += term
        # Certified geometric tail bound when hz^2 / ((k+1)*(n+k+1)) <= 1/2
        ratio = hz2 / flint.arb((k + 1) * (n + k + 1))
        if ratio.upper() < flint.arf(0.5) and term.upper() < flint.arf(1e-60) * total.lower():
            tail = term * ratio / (flint.arb(1) - ratio)
            # Enclose tail strictly in [0, tail_u]
            tail_u = tail.upper()
            return total + flint.arb(0).union(tail_u)
        if k > 2000:
            raise RuntimeError(f"arb_bessel_i did not converge for n={n}, z={z}")


def arb_bessel_debye_F(alpha: flint.arb) -> flint.arb:
    """Exponent F(alpha) = sqrt(alpha^2 + 1) - alpha * arsinh(alpha) for I_{alpha*z}(z)."""
    r = (alpha * alpha + flint.arb(1)).sqrt()
    return r - alpha * (alpha + r).log()


def arb_bessel_threshold() -> tuple[flint.arb, flint.arb, flint.arb]:
    """Certified (alpha_*, beta_*, c_* = 4*alpha_*) where F(alpha_*) = 0, beta_* tanh(beta_*) = 1."""
    lo = flint.arb(1)
    hi = flint.arb(2)
    for _ in range(260):
        mid = (lo + hi) / flint.arb(2)
        if arb_bessel_debye_F(mid).lower() > 0:
            lo = mid
        else:
            hi = mid
    a_star = lo.union(hi)
    r = (a_star * a_star + flint.arb(1)).sqrt()
    b_star = (a_star + r).log()
    c_star = flint.arb(4) * a_star
    # Certify root enclosure directly
    assert arb_bessel_debye_F(a_star).contains(flint.arb(0))
    assert (b_star * b_star.tanh() - flint.arb(1)).contains(flint.arb(0))
    return a_star, b_star, c_star


def lsh_basis_loop(N: int, Lam_nl: int, l0: int = 0, Q: int | None = None, q: int = 0) -> list[tuple[tuple[int, int, int], ...]]:
    """Physical LSH basis under loop-number cutoff 0 <= n_l(r) <= Lam_nl (DSS23 convention)."""
    if Q is None:
        Q = N
    states: list[tuple[tuple[int, int, int], ...]] = []

    def dfs(r: int, NL_prev: int, Q_rem: int, q_rem: int, acc: list[tuple[int, int, int]]) -> None:
        rem = N - r
        if Q_rem < 0 or Q_rem > 2 * rem or abs(q_rem) > rem:
            return
        if r == N:
            if Q_rem == 0 and q_rem == 0:
                states.append(tuple(acc))
            return
        for ni in (0, 1):
            for no in (0, 1):
                nl = NL_prev - ni * (1 - no)
                if nl < 0 or nl > Lam_nl:
                    continue
                NL_cur = nl + no * (1 - ni)
                if r == N - 1 and NL_cur != l0 + q:
                    continue
                acc.append((nl, ni, no))
                dfs(r + 1, NL_cur, Q_rem - (ni + no), q_rem - (no - ni), acc)
                acc.pop()

    dfs(0, l0, Q, q, [])
    return states


def build_loop_N_terms(N: int, Lam_nl: int) -> tuple[list, list[np.ndarray], list[np.ndarray], list[np.ndarray], list[np.ndarray]]:
    """Build single-site/link operators on loop-cutoff subspace n_l(r) <= Lam_nl (l0=0, Q=N, q=0)."""
    states = lsh_basis_loop(N, Lam_nl)
    idx = {s: i for i, s in enumerate(states)}
    d = len(states)
    hE = [np.zeros((d, d)) for _ in range(N - 1)]
    hM = [np.zeros((d, d)) for _ in range(N)]
    h1 = [np.zeros((d, d)) for _ in range(N - 1)]
    h2 = [np.zeros((d, d)) for _ in range(N - 1)]
    for i, st in enumerate(states):
        for r in range(N - 1):
            nl, ni, no = st[r]
            NL = nl + no * (1 - ni)
            hE[r][i, i] = 0.5 * NL * (0.5 * NL + 1.0)
        for r in range(N):
            hM[r][i, i] = ((-1) ** (r + 1)) * (st[r][1] + st[r][2])
        for r in range(N - 1):
            nl1, ni1, no1 = st[r]
            nl2, ni2, no2 = st[r + 1]
            NL1_in = nl1 + no1 * (1 - ni1)
            NR2_in = nl2 + ni2 * (1 - no2)
            assert NL1_in == NR2_in
            pref_r = 1.0 / math.sqrt(NR2_in + 1.0)
            for which, mat in (("1", h1[r]), ("2", h2[r])):
                f2 = [ni1, no1, ni2, no2]
                if which == "1":
                    if f2[3] != 1:
                        continue
                    fac2 = math.sqrt(nl2 + 1 + ni2)
                    nl2p = nl2 + (1 - ni2)
                    sg2 = -1 if (sum(f2[:3]) % 2) else 1
                    f2[3] = 0
                    if f2[1] != 0:
                        continue
                    fac1 = math.sqrt(nl1 + 2 - ni1)
                    nl1p = nl1 + ni1
                    sg1 = -1 if (sum(f2[:1]) % 2) else 1
                    f2[1] = 1
                else:
                    if f2[2] != 1:
                        continue
                    fac2 = math.sqrt(nl2 + 2 * (1 - no2))
                    nl2p = nl2 - no2
                    if nl2p < 0:
                        continue
                    sg2 = -1 if (sum(f2[:2]) % 2) else 1
                    f2[2] = 0
                    if f2[0] != 0:
                        continue
                    fac1 = math.sqrt(nl1 + 2 * no1)
                    nl1p = nl1 - (1 - no1)
                    if nl1p < 0:
                        continue
                    sg1 = -1 if (sum(f2[:0]) % 2) else 1
                    f2[0] = 1
                if nl1p > Lam_nl or nl2p > Lam_nl:
                    continue
                ni1p, no1p, ni2p, no2p = f2
                NL1_out = nl1p + no1p * (1 - ni1p)
                pref_l = 1.0 / math.sqrt(NL1_out + 1.0)
                nst = list(st)
                nst[r] = (nl1p, ni1p, no1p)
                nst[r + 1] = (nl2p, ni2p, no2p)
                j = idx.get(tuple(nst))
                if j is not None:
                    v = pref_l * fac1 * sg1 * sg2 * fac2 * pref_r
                    mat[j, i] += v
                    mat[i, j] += v
    return states, hE, hM, h1, h2


# ---------------------------------------------------------------------------
# (1+1)D SU(2) LSH basis and sparse/dense Hamiltonian constructors
# ---------------------------------------------------------------------------

def lsh_basis(N: int, Lam: int, l0: int = 0, Q: int | None = None, q: int = 0) -> list[tuple[tuple[int, int, int], ...]]:
    if Q is None:
        Q = N
    states: list[tuple[tuple[int, int, int], ...]] = []

    def dfs(r: int, NL_prev: int, Q_rem: int, q_rem: int, acc: list[tuple[int, int, int]]) -> None:
        rem = N - r
        if Q_rem < 0 or Q_rem > 2 * rem or abs(q_rem) > rem:
            return
        if r == N:
            if Q_rem == 0 and q_rem == 0:
                states.append(tuple(acc))
            return
        for ni in (0, 1):
            for no in (0, 1):
                nl = NL_prev - ni * (1 - no)
                if nl < 0:
                    continue
                NL_cur = nl + no * (1 - ni)
                if r < N - 1 and NL_cur > Lam:
                    continue
                if r == N - 1 and NL_cur != l0 + q:
                    continue
                acc.append((nl, ni, no))
                dfs(r + 1, NL_cur, Q_rem - (ni + no), q_rem - (no - ni), acc)
                acc.pop()

    dfs(0, l0, Q, q, [])
    return states


def build_lsh_terms_chain(
    nsites: int, Lam: int, NR0: int, NLend: int, NI: int, NO: int
) -> tuple[list, list[np.ndarray], list[np.ndarray], list[np.ndarray], list[np.ndarray]]:
    """Build dense single-bond operators hE, hM, hI1, hI2 on fixed (NR0, NLend, NI, NO)."""
    states: list[tuple[tuple[int, int, int], ...]] = []

    def dfs(r: int, NL_prev: int, NI_r: int, NO_r: int, acc: list[tuple[int, int, int]]) -> None:
        rem = nsites - r
        if NI_r < 0 or NI_r > rem or NO_r < 0 or NO_r > rem:
            return
        if r == nsites:
            if NI_r == 0 and NO_r == 0 and NL_prev == NLend:
                states.append(tuple(acc))
            return
        for ni in (0, 1):
            for no in (0, 1):
                nl = NL_prev - ni * (1 - no)
                if nl < 0:
                    continue
                NL_cur = nl + no * (1 - ni)
                if r < nsites - 1 and NL_cur > Lam:
                    continue
                acc.append((nl, ni, no))
                dfs(r + 1, NL_cur, NI_r - ni, NO_r - no, acc)
                acc.pop()

    dfs(0, NR0, NI, NO, [])
    idx = {s: i for i, s in enumerate(states)}
    d = len(states)
    if d == 0:
        return [], [], [], [], []
    hE = [np.zeros((d, d)) for _ in range(nsites - 1)]
    hM = [np.zeros((d, d)) for _ in range(nsites)]
    h1 = [np.zeros((d, d)) for _ in range(nsites - 1)]
    h2 = [np.zeros((d, d)) for _ in range(nsites - 1)]
    for i, st in enumerate(states):
        for r in range(nsites - 1):
            nl, ni, no = st[r]
            NL = nl + no * (1 - ni)
            hE[r][i, i] = 0.5 * NL * (0.5 * NL + 1.0)
        for r in range(nsites):
            nl, ni, no = st[r]
            hM[r][i, i] = ((-1) ** (r + 1)) * (ni + no)
        for r in range(nsites - 1):
            nl1, ni1, no1 = st[r]
            nl2, ni2, no2 = st[r + 1]
            NL1_in = nl1 + no1 * (1 - ni1)
            NR2_in = nl2 + ni2 * (1 - no2)
            assert NL1_in == NR2_in
            pref_r = 1.0 / math.sqrt(NR2_in + 1.0)
            for which, mat in (("1", h1[r]), ("2", h2[r])):
                f2 = [ni1, no1, ni2, no2]
                if which == "1":
                    if f2[3] != 1:
                        continue
                    fac2 = math.sqrt(nl2 + 1 + ni2)
                    nl2p = nl2 + (1 - ni2)
                    sg2 = -1 if (sum(f2[:3]) % 2) else 1
                    f2[3] = 0
                    if f2[1] != 0:
                        continue
                    fac1 = math.sqrt(nl1 + 2 - ni1)
                    nl1p = nl1 + ni1
                    sg1 = -1 if (sum(f2[:1]) % 2) else 1
                    f2[1] = 1
                else:
                    if f2[2] != 1:
                        continue
                    fac2 = math.sqrt(nl2 + 2 * (1 - no2))
                    nl2p = nl2 - no2
                    if nl2p < 0:
                        continue
                    sg2 = -1 if (sum(f2[:2]) % 2) else 1
                    f2[2] = 0
                    if f2[0] != 0:
                        continue
                    fac1 = math.sqrt(nl1 + 2 * no1)
                    nl1p = nl1 - (1 - no1)
                    if nl1p < 0:
                        continue
                    sg1 = -1 if (sum(f2[:0]) % 2) else 1
                    f2[0] = 1
                ni1p, no1p, ni2p, no2p = f2
                NL1_out = nl1p + no1p * (1 - ni1p)
                if NL1_out > Lam:
                    continue
                pref_l = 1.0 / math.sqrt(NL1_out + 1.0)
                nst = list(st)
                nst[r] = (nl1p, ni1p, no1p)
                nst[r + 1] = (nl2p, ni2p, no2p)
                j = idx.get(tuple(nst))
                if j is not None:
                    v = pref_l * fac1 * sg1 * sg2 * fac2 * pref_r
                    mat[j, i] += v
                    mat[i, j] += v
    return states, hE, hM, h1, h2


def build_lsh_sparse(N: int, Lam: int, l0: int = 0) -> tuple[list, dict, np.ndarray, np.ndarray, csr_matrix, csr_matrix, np.ndarray]:
    states = lsh_basis(N, Lam, l0=l0)
    idx = {s: i for i, s in enumerate(states)}
    d = len(states)
    HE_d = np.zeros(d)
    HM_d = np.zeros(d)
    link_NL = np.zeros((N - 1, d), dtype=np.int32)
    rows_e: list[int] = []
    cols_e: list[int] = []
    vals_e: list[float] = []
    rows_o: list[int] = []
    cols_o: list[int] = []
    vals_o: list[float] = []
    for i, st in enumerate(states):
        for r in range(N - 1):
            nl, ni, no = st[r]
            NL = nl + no * (1 - ni)
            link_NL[r, i] = NL
            HE_d[i] += 0.5 * NL * (0.5 * NL + 1.0)
        HM_d[i] = sum(((-1) ** (r + 1)) * (st[r][1] + st[r][2]) for r in range(N))
        for r in range(N - 1):
            nl1, ni1, no1 = st[r]
            nl2, ni2, no2 = st[r + 1]
            NL1_in = nl1 + no1 * (1 - ni1)
            NR2_in = nl2 + ni2 * (1 - no2)
            pref_r = 1.0 / math.sqrt(NR2_in + 1.0)
            for which in ("1", "2"):
                f2 = [ni1, no1, ni2, no2]
                if which == "1":
                    if f2[3] != 1:
                        continue
                    fac2 = math.sqrt(nl2 + 1 + ni2)
                    nl2p = nl2 + (1 - ni2)
                    sg2 = -1 if (sum(f2[:3]) % 2) else 1
                    f2[3] = 0
                    if f2[1] != 0:
                        continue
                    fac1 = math.sqrt(nl1 + 2 - ni1)
                    nl1p = nl1 + ni1
                    sg1 = -1 if (sum(f2[:1]) % 2) else 1
                    f2[1] = 1
                else:
                    if f2[2] != 1:
                        continue
                    fac2 = math.sqrt(nl2 + 2 * (1 - no2))
                    nl2p = nl2 - no2
                    if nl2p < 0:
                        continue
                    sg2 = -1 if (sum(f2[:2]) % 2) else 1
                    f2[2] = 0
                    if f2[0] != 0:
                        continue
                    fac1 = math.sqrt(nl1 + 2 * no1)
                    nl1p = nl1 - (1 - no1)
                    if nl1p < 0:
                        continue
                    sg1 = -1 if (sum(f2[:0]) % 2) else 1
                    f2[0] = 1
                ni1p, no1p, ni2p, no2p = f2
                NL1_out = nl1p + no1p * (1 - ni1p)
                if NL1_out > Lam:
                    continue
                pref_l = 1.0 / math.sqrt(NL1_out + 1.0)
                nst = list(st)
                nst[r] = (nl1p, ni1p, no1p)
                nst[r + 1] = (nl2p, ni2p, no2p)
                j = idx.get(tuple(nst))
                if j is not None:
                    v = pref_l * fac1 * sg1 * sg2 * fac2 * pref_r
                    if r % 2 == 0:
                        rows_e.extend([j, i])
                        cols_e.extend([i, j])
                        vals_e.extend([v, v])
                    else:
                        rows_o.extend([j, i])
                        cols_o.extend([i, j])
                        vals_o.extend([v, v])
    HIe = csr_matrix((vals_e, (rows_e, cols_e)), shape=(d, d))
    HIo = csr_matrix((vals_o, (rows_o, cols_o)), shape=(d, d))
    return states, idx, HE_d, HM_d, HIe, HIo, link_NL


def comm(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    return A @ B - B @ A


def rho_DSS23(x: flint.arb, Lam_nl: int, mu: flint.arb) -> flint.arb:
    """Davoudi-Shaw-Stryker (2023) per-site 2nd-order Trotter factor (app:commutators_LSH)."""
    L = flint.arb(Lam_nl)
    s2 = flint.arb(2).sqrt()
    return (
        flint.arb(47) * s2 * (x ** 3) / flint.arb(3)
        + flint.arb(2) * L * (x ** 2)
        + flint.arb(25) * mu * (x ** 2) / flint.arb(3)
        + flint.arb(3) * (x ** 2)
        + (L ** 2) * x / (flint.arb(24) * s2)
        + L * mu * x / (flint.arb(3) * s2)
        + L * x / (flint.arb(8) * s2)
        + flint.arb(5) * (mu ** 2) * x / (flint.arb(6) * s2)
        + mu * x / (flint.arb(2) * s2)
        + flint.arb(3) * x / (flint.arb(32) * s2)
    )


def rho_eo_total(N: int, x: flint.arb, Lam: int, mu: flint.arb) -> flint.arb:
    """Theorem 4(a) airtight total (not per-site) bound for V_2^{eo} on even N >= 2."""
    assert N >= 2 and N % 2 == 0 and Lam >= 1
    Nb = flint.arb(N - 1)
    La = flint.arb(Lam)
    # Term 1: (1/24) ||[H_0, [H_0, H_I]]||
    t1 = (Nb / flint.arb(24)) * flint.arb(2) * x * ((La + flint.arb(1)) / flint.arb(2) + flint.arb(2) * mu) ** 2
    # Term 2: (1/12) ||[H_I, [H_I, H_0]]||
    deg_sum = flint.arb(2 * (N - 2))
    t2 = (
        (Nb * (flint.arb(4) * La + flint.arb(6) + flint.arb(8) * mu)
         + deg_sum * (La + flint.arb(1) + flint.arb(4) * mu))
        * (x ** 2)
        / flint.arb(12)
    )
    # Term 3: (1/24)||[H_{Ie},[H_{Ie},H_{Io}]]|| + (1/12)||[H_{Io},[H_{Io},H_{Ie}]]||
    if N == 2:
        t3 = flint.arb(0)
    else:
        # M_o = N/2 - 1 odd bonds (each has 2 even neighbors -> <= 32 x^3)
        # M_e = N/2 even bonds: 2 boundary bonds (1 odd neighbor -> <= 8 x^3), N/2 - 2 interior (<= 32 x^3)
        c_eo = flint.arb((N // 2 - 1) * 32)
        c_oe = flint.arb(2 * 8 + (N // 2 - 2) * 32)
        t3 = (c_eo / flint.arb(24) + c_oe / flint.arb(12)) * (x ** 3)
    return t1 + t2 + t3


def rho_eo_split_total(N: int, x: flint.arb, Lam: int, mu: flint.arb) -> flint.arb:
    """Theorem 4(b) airtight total bound for SVD-split V_2^{eo,split} on even N >= 2."""
    assert N >= 2 and N % 2 == 0 and Lam >= 1
    Nb = flint.arb(N - 1)
    La = flint.arb(Lam)
    s2 = flint.arb(2).sqrt()
    t1 = (Nb / flint.arb(24)) * flint.arb(2) * x * ((La + flint.arb(1)) / flint.arb(2) + flint.arb(2) * mu) ** 2
    t2 = (
        (Nb * (flint.arb(4) * La + flint.arb(6) + flint.arb(8) * mu)
         + flint.arb(2 * (N - 2)) * (La + flint.arb(1) + flint.arb(4) * mu))
        * (x ** 2)
        / flint.arb(12)
    )
    if N == 2:
        t3 = (flint.arb(4) * s2 / flint.arb(24) + flint.arb(4) * s2 / flint.arb(12)) * (x ** 3)
    else:
        Me = flint.arb(N // 2)
        Mo = flint.arb(N // 2 - 1)
        # Using ||h_j(r)|| <= sqrt(2) x, ||h_I(r)|| <= 2 x, ||[h_1,h_2]|| <= 2 x^2,
        # and triangle-inequality ||[h_j(r),h_I(r+-1)]|| <= (sqrt(2) + 1) x^2 (zero casework!)
        # i=2 (A_{e1} vs A_{e2} + A_o): c1 <= Me*(16 + 12 sqrt(2))/24, c2 <= Me*(48 + 28 sqrt(2))/12
        # i=3 (A_{e2} vs A_o):           c1 <= Me*(16 + 8 sqrt(2))/24,  c2 <= Me*(16 + 16 sqrt(2))/12
        # i=4 (A_{o1} vs A_{o2}):        c1 <= Mo*(4 sqrt(2))/24,        c2 <= Mo*(4 sqrt(2))/12
        t3 = (
            Me * ((flint.arb(16) + flint.arb(12) * s2) / flint.arb(24) + (flint.arb(48) + flint.arb(28) * s2) / flint.arb(12))
            + Me * ((flint.arb(16) + flint.arb(8) * s2) / flint.arb(24) + (flint.arb(16) + flint.arb(16) * s2) / flint.arb(12))
            + Mo * (flint.arb(4) * s2 / flint.arb(24) + flint.arb(4) * s2 / flint.arb(12))
        ) * (x ** 3)
    return t1 + t2 + t3


# ---------------------------------------------------------------------------
# Check 1: Complete forensic audit of audited_data.json.gz (8,192 rows)
# ---------------------------------------------------------------------------

def check_toy_audit() -> dict:
    path = HERE / "audited_data.json.gz"
    assert path.exists(), f"Missing {path}"
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        payload = json.load(fh)
    assert payload["pc"] == 6251
    assert len(payload["tasks"]) == 4

    expected_cols = [
        "length", "defect_or_detuning", "momentum_or_coupling",
        "probability", "separation", "reference", "diagnostic",
        "time_error", "norm_error",
    ]
    total_rows = 0
    total_semi = 0
    total_fin = 0
    max_p_diff = 0.0
    max_ratio_1e10 = 0.0
    max_ratio_1e6 = 0.0
    max_ratio_1e5 = 0.0
    max_ratio_1e10_loc = (-1, -1, 0.0, 0.0)
    max_sep_diff = 0.0
    max_sep_loc = (-1, -1)
    max_bs_err_fin = 0.0
    max_bs_err_deep = 0.0
    n_deep = 0
    max_edge_pop = 0.0
    sel_max_ratio = 0.0
    sel_max_sep_diff = 0.0
    sel_max_bs_err = 0.0
    sel_max_edge_pop = 0.0
    semi_only_rows = 0
    task_stats = []

    for t, td in enumerate(payload["tasks"]):
        assert td["pc"] == 6251 and td["task"] == t
        assert td["columns"] == expected_cols
        rows = td["rows"]
        assert len(rows) == 2048
        arr = np.array(rows, dtype=np.float64)
        L = 96 + 32 * t
        T = 0.32 * L
        assert np.all(np.isfinite(arr))
        assert np.all(arr[:, 0] == L)
        assert np.all(arr[:, 5] == 0.0)
        assert np.all((arr[:, 1] >= -2.0) & (arr[:, 1] <= 2.0))
        assert np.all((arr[:, 2] >= 0.08) & (arr[:, 2] <= 0.73))
        assert np.all((arr[:, 3] >= 0.0) & (arr[:, 3] <= 1.0 + 1e-12))
        assert np.all((arr[:, 6] >= 0.0) & (arr[:, 6] <= 1.0 + 1e-12))
        assert np.all(arr[:, 6] >= (1.0 - arr[:, 3]) - 1e-10)
        assert np.all(arr[:, 8] <= 1e-12)

        semi_mask = np.abs(arr[:, 1]) > (2.0 - arr[:, 2] ** 2)
        fin_mask = np.abs(arr[:, 1]) > (2.0 - (arr[:, 2] ** 2) * (L - 1.0) / L)
        assert np.all(fin_mask <= semi_mask)
        n_semi = int(semi_mask.sum())
        n_fin = int(fin_mask.sum())
        total_semi += n_semi
        total_fin += n_fin
        total_rows += len(arr)

        # Exact diagonalization over ALL 2,048 rows per task (8,192 rows total),
        # while also tracking the 6 representative rows per task (24 total).
        sel_set = {0, 1, 2, int(np.argmax(arr[:, 7])), int(np.argmax(arr[:, 3])), int(np.argmin(arr[:, 3]))}
        idx_arr = np.arange(L, dtype=np.float64)
        d_tri = np.zeros(L)
        e_tri = np.full(L - 1, -1.0)
        for idx_i in range(len(arr)):
            _, g, k, p_sol, sep_sol, _, _, terr, _ = arr[idx_i]
            d_tri[0] = g
            e_tri[0] = -k
            ev, ec = eigh_tridiagonal(d_tri, e_tri)
            c0 = ec[0, :]
            psi = ec @ (c0 * np.exp(-1j * ev * T))
            pr = np.abs(psi) ** 2
            p_ed = float(pr[0])
            sep_ed = float(np.sum(idx_arr * pr) / max(1e-14, 1.0 - p_ed))
            ep = float(pr[-1])
            max_edge_pop = max(max_edge_pop, ep)
            diff = abs(p_sol - p_ed)
            max_p_diff = max(max_p_diff, diff)
            ratio = (diff / terr) if terr > 1e-10 else 0.0
            if terr > 1e-10:
                if ratio > max_ratio_1e10:
                    max_ratio_1e10 = ratio
                    max_ratio_1e10_loc = (t, idx_i, diff, terr)
                if terr > 1e-6:
                    max_ratio_1e6 = max(max_ratio_1e6, ratio)
                if terr > 1e-5:
                    max_ratio_1e5 = max(max_ratio_1e5, ratio)
            sd = abs(sep_sol - sep_ed)
            if sd > max_sep_diff:
                max_sep_diff = sd
                max_sep_loc = (t, idx_i)

            # Verify exact finite-chain out-of-band criterion on ALL 8,192 rows
            oob = bool(np.max(np.abs(ev)) > 2.0)
            is_semi = bool(semi_mask[idx_i])
            is_fin = bool(fin_mask[idx_i])
            assert oob == is_fin, f"Finite bound-state criterion mismatch t={t} i={idx_i}: oob={oob}, fin={is_fin}"
            if is_semi and not is_fin:
                semi_only_rows += 1
                assert float(np.max(np.abs(ev))) <= 2.0

            bs_err = 0.0
            if is_fin:
                y = 0.5 * (abs(g) + math.sqrt(g * g - 4.0 * (1.0 - k * k)))
                Eb_an = math.copysign(y + 1.0 / y, g)
                Zb_an = (y * y - 1.0) / (y * y - 1.0 + k * k)
                j_bs = int(np.argmax(np.abs(ev)))
                bs_err = max(abs(float(ev[j_bs]) - Eb_an), abs(float(c0[j_bs] ** 2) - Zb_an))
                max_bs_err_fin = max(max_bs_err_fin, bs_err)
                if y ** (-L) < 1e-10:
                    n_deep += 1
                    max_bs_err_deep = max(max_bs_err_deep, bs_err)

            if idx_i in sel_set:
                sel_max_edge_pop = max(sel_max_edge_pop, ep)
                if terr > 1e-10:
                    sel_max_ratio = max(sel_max_ratio, ratio)
                sel_max_sep_diff = max(sel_max_sep_diff, sd)
                if is_fin:
                    sel_max_bs_err = max(sel_max_bs_err, bs_err)

        task_stats.append({
            "task": t,
            "L": L,
            "n_semi": n_semi,
            "n_fin": n_fin,
            "max_terr": float(arr[:, 7].max()),
            "max_nerr": float(arr[:, 8].max()),
            "max_sep": float(arr[:, 4].max()),
        })

    assert total_rows == 8192
    assert total_semi == 817
    assert total_fin == 811
    assert semi_only_rows == 6
    assert sel_max_ratio < 0.35
    assert max_ratio_1e5 < 0.40
    assert sel_max_bs_err < 1e-13
    assert max_bs_err_deep < 1e-13
    assert max_edge_pop < 1e-20

    # Certified theoretical bound-state fractions:
    # semi-infinite (|g|>2-k^2): (0.73^3 - 0.08^3) / (6 * 0.65)
    # finite-chain average over L in {96,128,160,192} (|g|>2-k^2*(L-1)/L)
    p_bs_semi = (arb_from_frac(73, 100) ** 3 - arb_from_frac(8, 100) ** 3) / (flint.arb(6) * arb_from_frac(65, 100))
    avg_fin_fac = sum(arb_from_frac(L_i - 1, L_i) for L_i in (96, 128, 160, 192)) / flint.arb(4)
    p_bs_fin = p_bs_semi * avg_fin_fac
    _, _, p_bs_semi_str = arb_enclosure(p_bs_semi, 10)
    _, _, p_bs_fin_str = arb_enclosure(p_bs_fin, 10)
    # Certified Gronwall bound for toy edge population at L=96, T=0.32*96=30.72:
    T96 = arb_from_frac(32 * 96, 100)
    toy_edge_96 = arb_Phi(95, flint.arb(2) * T96)
    _, _, toy_edge_96_str = arb_enclosure(toy_edge_96, 6)
    assert max_edge_pop <= arb_upper_float(toy_edge_96)

    print("=== CHECK 1: FORENSIC AUDIT OF TOY PROXY BUNDLE ===")
    print(f"  data_sha256: {sha}")
    print(f"  rows_total: {total_rows}, semi_inf_labels: {total_semi} ({100.0 * total_semi / total_rows:.4f}%), finite_out_of_band: {total_fin} ({100.0 * total_fin / total_rows:.4f}%), in_gap: {semi_only_rows}")
    print(f"  exact_semi_inf_fraction: {p_bs_semi_str}, exact_finite_avg_fraction: {p_bs_fin_str}")
    for ts in task_stats:
        print(f"  task {ts['task']} L={ts['L']:3d}: semi={ts['n_semi']:3d}, fin={ts['n_fin']:3d}, max_terr={ts['max_terr']:.5e}, max_nerr={ts['max_nerr']:.3e}, max_sep={ts['max_sep']:.4f}")
    print(f"  full_ed_8192 max |p-p_ed|: {max_p_diff:.5e}; max |p-p_ed|/terr: {max_ratio_1e10:.5f} (terr>1e-10, at t={max_ratio_1e10_loc[0]} i={max_ratio_1e10_loc[1]} terr={max_ratio_1e10_loc[3]:.3e}), {max_ratio_1e6:.5f} (terr>1e-6), {max_ratio_1e5:.5f} (terr>1e-5); 24-row={sel_max_ratio:.5f} (Strang asymptotic dt->0 ratio: 1/3)")
    print(f"  full_ed_8192 max_sep_diff: {max_sep_diff:.5e} (at t={max_sep_loc[0]} i={max_sep_loc[1]}; 24-row={sel_max_sep_diff:.5e}; unmonitored)")
    print(f"  semi_inf_formula_err(Eb,Zb): all_811_fin={max_bs_err_fin:.5e}, deep(y^-L<1e-10, n={n_deep})={max_bs_err_deep:.3e}, 24-row={sel_max_bs_err:.3e}")
    print(f"  edge_pop_max_observed: all_8192={max_edge_pop:.3e} (24-row={sel_max_edge_pop:.3e}), certified_Phi(95, 61.44): {toy_edge_96_str}")
    return {
        "data_sha256": sha,
        "total_rows": total_rows,
        "semi_inf_labels": total_semi,
        "finite_bound_states": total_fin,
        "exact_semi_bs_fraction": p_bs_semi_str,
        "exact_fin_bs_fraction": p_bs_fin_str,
        "max_p_diff": max_p_diff,
        "max_strang_ratio_full": max_ratio_1e10,
        "max_strang_ratio_sel24": sel_max_ratio,
        "max_sep_diff_full": max_sep_diff,
        "max_sep_diff_sel24": sel_max_sep_diff,
        "max_bs_err_fin": max_bs_err_fin,
        "max_bs_err_deep": max_bs_err_deep,
        "max_edge_pop_full": max_edge_pop,
        "certified_edge_bound_L96": toy_edge_96_str,
        "task_stats": task_stats,
    }


# ---------------------------------------------------------------------------
# Check 2: Theorem 1 — dimensions, KS<->LSH equivalence, exact norm algebra
# ---------------------------------------------------------------------------

def exact_dim_weyl(n: int) -> int:
    return comb(2 * n, n) ** 2 - comb(2 * n, n - 1) * comb(2 * n, n + 1)


def arb_dim_truncated(N: int, Lam: int) -> flint.arb:
    n = N // 2
    pi = flint.arb.pi()
    tot = flint.arb(0)
    for k in range(1, Lam + 2):
        th = pi * flint.arb(k) / flint.arb(Lam + 2)
        c = flint.arb(2) * th.cos()
        s = flint.arb(0)
        for j in range(n + 1):
            s += flint.arb(comb(2 * n, 2 * j) * comb(2 * n - 2 * j, n - j)) * (c ** (2 * j))
        tot += (th.sin() ** 2) * s
    return (flint.arb(2) / flint.arb(Lam + 2)) * tot


def build_ks_N4_gauge_invariant(x: float, mu: float) -> tuple[np.ndarray, int]:
    """Explicitly construct N=4 physical KS Hamiltonian via SU(2) Clebsch-Gordan projection."""
    # Single-link truncated operator V^{ab} = P_2 U^{ab} P_2 for j <= 1 (Lam = 2 suffices for N=4!)
    # Actually, gauge-invariant basis on N=4 (OBC, l0=0, q=0, Q=4):
    # At each site r=0..3, color spin s_r = 0 (n_r in {0,2}) or 1/2 (n_r = 1).
    # Link r has j_r = 0, 1/2, 1, ..., coupled sequentially to total j = 0 at right boundary!
    # State labeled by (n_0, n_1, n_2, n_3; j_0, j_1, j_2) with j_{-1}=0, j_3=0, |j_{r-1}-j_r|=s_r (triangle).
    # This is the exact Wigner-Eckart reduced KS basis; verify dim = 20 and exact H_KS matrix elements!
    # For explicit CG verification (without using LSH formulas at all), represent full fermion x link
    # states |n0,c0; n1,c1; n2,c2; n3,c3> (with 0<=n<=2) coupled to local Gauss-law singlets!
    # Even simpler and 100% explicit: use Racah/6j-free direct CG construction of |j_0, m_0; j_1, m_1; j_2, m_2; f>
    # restricted to G^a(r)|psi> = 0 at all 4 sites!
    # For each fermion occupancy tuple (n0,n1,n2,n3) with sum=4 and link tuple (j0,j1,j2) with j0 in {0,1/2},
    # j2 in {0,1/2}, j1 in {0,1/2,1} satisfying triangle rules with s_r = 1/2 if n_r==1 else 0:
    def allowed_s(n: int) -> Rational:
        return Rational(1, 2) if n == 1 else Rational(0)

    def cg_f(j1, m1, j2, m2, j3, m3) -> float:
        return float(CG(j1, m1, j2, m2, j3, m3).doit())

    # Fermion single-site states: (n, m_color), ordered as site 0..3, color 0 (+1/2), 1 (-1/2)
    def site_states(n: int):
        if n == 0:
            return [(0, Rational(0), ())]
        if n == 2:
            return [(2, Rational(0), (0, 1))]
        return [(1, Rational(1, 2), (0,)), (1, Rational(-1, 2), (1,))]

    # Enumerate gauge-invariant orthonormal basis vectors as dicts:
    # (f_occ_8tuple, (j0, mL0, mR0), (j1, mL1, mR1), (j2, mL2, mR2)) -> coeff
    phys_specs = []
    for n0 in (0, 1, 2):
        for n1 in (0, 1, 2):
            for n2 in (0, 1, 2):
                n3 = 4 - (n0 + n1 + n2)
                if n3 not in (0, 1, 2):
                    continue
                s0, s1, s2, s3 = map(allowed_s, (n0, n1, n2, n3))
                j0 = s0
                j2 = s3
                for j1_2 in range(int(2 * abs(j0 - s1)), int(2 * (j0 + s1)) + 1, 2):
                    j1 = Rational(j1_2, 2)
                    if abs(j1 - j2) <= s2 <= j1 + j2 and (j1 + j2 + s2).is_integer:
                        phys_specs.append(((n0, n1, n2, n3), (j0, j1, j2)))

    # Build sparse dictionary state for each phys_spec using exact Clebsch-Gordan singlet coupling:
    # Gauss law at site r: E_R^a(r) + E_L^a(r) + psi_r^dag T^a psi_r = 0
    # So total spin of (j_{r-1}, j_r, s_r) = 0!
    # At link r, E_L^a(r) and E_R^a(r+1) are parallel-transported: basis |j_r, mL_r, mR_r> transforms
    # as (mL_r under L at site r, mR_r under R at site r+1), wait: standard Wigner D^{j}_{mL, mR}
    # transforms with D^* on left (mL) and D on right (mR), i.e., |j, -mL> transforms like |j, m>!
    # Build site-singlet vectors using standard CG:
    #   |S(jL, jR, s)> = sum_{mL,mR,ms} <jL,mL; jR,mR | s,-ms> <s,-ms; s,ms | 0,0> |mL, mR, ms>
    # with dual-rep phase on left ends enforcing parallel transport across each link.
    def build_vec(spec):
        (n0, n1, n2, n3), (j0, j1, j2) = spec
        vec: dict[tuple, float] = {}
        ms_list = [site_states(n) for n in (n0, n1, n2, n3)]
        for _, mf0, o0 in ms_list[0]:
            for mL0_2 in range(-int(2 * j0), int(2 * j0) + 1, 2):
                mL0 = Rational(mL0_2, 2)
                c0 = cg_f(j0, mL0, allowed_s(n0), mf0, Rational(0), Rational(0))
                if abs(c0) < 1e-15:
                    continue
                for _, mf1, o1 in ms_list[1]:
                    for mR0_2 in range(-int(2 * j0), int(2 * j0) + 1, 2):
                        mR0 = Rational(mR0_2, 2)
                        for mL1_2 in range(-int(2 * j1), int(2 * j1) + 1, 2):
                            mL1 = Rational(mL1_2, 2)
                            m_tot = mR0 + mL1
                            if abs(m_tot) > allowed_s(n1):
                                continue
                            c1a = cg_f(j0, mR0, j1, mL1, allowed_s(n1), m_tot)
                            c1b = cg_f(allowed_s(n1), m_tot, allowed_s(n1), mf1, Rational(0), Rational(0))
                            c1 = c1a * c1b
                            if abs(c1) < 1e-15:
                                continue
                            # Remember D^{j}_{mL, mR} carries opposite mR sign in standard convention:
                            # Using <j, mL, mR | U^{ab} | j', mL', mR'> = sqrt((2j'+1)/(2j+1)) <j' mL'; 1/2 a | j mL> <j' mR'; 1/2 b | j mR>
                            # means BOTH mL and mR transform as standard spin-|j> with +T^a; Wait:
                            # [E_L^a, U] = -T^a U, [E_R^a, U] = U T^a -> E_L uses (-mL) and E_R uses (+mR)!
                            # Putting c0(mL0) with (-mL0) and c1(mR0) with (+mR0) implements the exact parallel transport!
                            for _, mf2, o2 in ms_list[2]:
                                for mR1_2 in range(-int(2 * j1), int(2 * j1) + 1, 2):
                                    mR1 = Rational(mR1_2, 2)
                                    for mL2_2 in range(-int(2 * j2), int(2 * j2) + 1, 2):
                                        mL2 = Rational(mL2_2, 2)
                                        m_tot2 = mR1 + mL2
                                        if abs(m_tot2) > allowed_s(n2):
                                            continue
                                        c2 = cg_f(j1, mR1, j2, mL2, allowed_s(n2), m_tot2) * cg_f(allowed_s(n2), m_tot2, allowed_s(n2), mf2, Rational(0), Rational(0))
                                        if abs(c2) < 1e-15:
                                            continue
                                        for _, mf3, o3 in ms_list[3]:
                                            mR2 = -mf3
                                            if abs(mR2) > j2:
                                                continue
                                            c3 = cg_f(j2, mR2, allowed_s(n3), mf3, Rational(0), Rational(0))
                                            val = c0 * c1 * c2 * c3
                                            if abs(val) < 1e-15:
                                                continue
                                            # Map color-transformed mL -> -mL, with SU(2) phase (-1)^{j-m} for dual rep!
                                            ph0 = (-1) ** int(j0 - mL0)
                                            ph1 = (-1) ** int(j1 - mL1)
                                            ph2 = (-1) ** int(j2 - mL2)
                                            focc = [0] * 8
                                            for k in o0:
                                                focc[k] = 1
                                            for k in o1:
                                                focc[2 + k] = 1
                                            for k in o2:
                                                focc[4 + k] = 1
                                            for k in o3:
                                                focc[6 + k] = 1
                                            # Note: phase for site-1 mR0 -> -mR0? Check G^a(0) = E_L^a(0) + Q^a(0):
                                            # E_L acts on mL0 via -J^a^T (so dual rep (-1)^{j-m}|j,-m>), E_R acts on mR0 via +J^a!
                                            key = (tuple(focc), (int(2 * j0), int(-2 * mL0), int(2 * mR0)), (int(2 * j1), int(-2 * mL1), int(2 * mR1)), (int(2 * j2), int(-2 * mL2), int(2 * mR2)))
                                            vec[key] = vec.get(key, 0.0) + val * ph0 * ph1 * ph2
        nrm = math.sqrt(sum(v * v for v in vec.values()))
        assert abs(nrm - 1.0) < 1e-12, f"Unnormalized KS state {spec}: {nrm}"
        return vec

    vecs = [build_vec(sp) for sp in phys_specs]
    dim = len(vecs)
    assert dim == 20

    # Precompute link matrix elements <j1, mL1, mR1 | U_{a,b} | j2, mL2, mR2>
    ss = [Rational(1, 2), Rational(-1, 2)]
    U_me = {}
    for j2_2 in range(3):
        j2 = Rational(j2_2, 2)
        for j1_2 in (j2_2 - 1, j2_2 + 1):
            if j1_2 < 0 or j1_2 > 2:
                continue
            j1 = Rational(j1_2, 2)
            pref = math.sqrt((j2_2 + 1.0) / (j1_2 + 1.0))
            for mL2_2 in range(-j2_2, j2_2 + 1, 2):
                for mR2_2 in range(-j2_2, j2_2 + 1, 2):
                    for a in range(2):
                        for b in range(2):
                            mL1_2 = mL2_2 + int(2 * ss[a])
                            mR1_2 = mR2_2 + int(2 * ss[b])
                            if abs(mL1_2) > j1_2 or abs(mR1_2) > j1_2:
                                continue
                            val = pref * cg_f(j2, Rational(mL2_2, 2), Rational(1, 2), ss[a], j1, Rational(mL1_2, 2)) * cg_f(j2, Rational(mR2_2, 2), Rational(1, 2), ss[b], j1, Rational(mR1_2, 2))
                            if abs(val) > 1e-15:
                                U_me.setdefault((a, b, (j2_2, mL2_2, mR2_2)), []).append(((j1_2, mL1_2, mR1_2), val))

    # Build H_KS = H_E + mu H_M + x sum_{r=0}^2 (psi_r^dag U_r psi_{r+1} + h.c.) in basis vecs
    H = np.zeros((dim, dim))
    for i, sp in enumerate(phys_specs):
        (n0, n1, n2, n3), (j0, j1, j2) = sp
        H[i, i] += float(j0 * (j0 + 1) + j1 * (j1 + 1) + j2 * (j2 + 1))
        H[i, i] += mu * ((-1) * n0 + 1 * n1 + (-1) * n2 + 1 * n3)

    # Apply psi_r^dag U_r psi_{r+1} to each basis vector and overlap with vecs[j]
    # Note: gauge-invariant projector automatically keeps only physical components!
    for i, vi in enumerate(vecs):
        out: dict[tuple, float] = {}
        for key, coeff in vi.items():
            focc, lk0, lk1, lk2 = key
            lks = (lk0, lk1, lk2)
            for r in range(3):
                for a in range(2):
                    if focc[2 * r + a] != 0:
                        continue
                    for b in range(2):
                        if focc[2 * (r + 1) + b] != 1:
                            continue
                        # Annihilate 2*(r+1)+b then create 2*r+a
                        f = list(focc)
                        s_b = -1 if (sum(f[:2 * (r + 1) + b]) % 2) else 1
                        f[2 * (r + 1) + b] = 0
                        s_a = -1 if (sum(f[:2 * r + a]) % 2) else 1
                        f[2 * r + a] = 1
                        ft = tuple(f)
                        for lk_new, uv in U_me.get((a, b, lks[r]), ()):
                            nlks = list(lks)
                            nlks[r] = lk_new
                            nk = (ft, nlks[0], nlks[1], nlks[2])
                            out[nk] = out.get(nk, 0.0) + coeff * s_a * s_b * uv
        for j in range(dim):
            ov = sum(vj_c * out[k] for k, vj_c in vecs[j].items() if k in out)
            if abs(ov) > 1e-15:
                H[j, i] += x * ov
                H[i, j] += x * ov
    return H, dim


def check_theorem1() -> dict:
    print("\n=== CHECK 2: THEOREM 1 (DIMENSIONS, KS<->LSH EQUIVALENCE, NORM ALGEBRA) ===")
    # 2a. Exact dimensions
    dim_table = []
    for N in (2, 4, 6, 8, 10):
        d_un = exact_dim_weyl(N // 2)
        b_un = lsh_basis(N, N // 2)
        b_p1 = lsh_basis(N, N // 2 + 1)
        d_enum = len(b_un)
        assert d_un == d_enum and b_un == b_p1
        max_nl_sector = max(s[r][0] + s[r][2] * (1 - s[r][1]) for s in b_un for r in range(N - 1))
        assert max_nl_sector == N // 2
        # Cross-check Banuls et al. (2017) App. A all-sector count = binom(2N+1, N)
        d_banuls = (4 ** N) - sum((comb(2 * k_i, k_i) // (k_i + 1)) * (4 ** (N - k_i)) for k_i in range(1, N + 1))
        assert d_banuls == comb(2 * N + 1, N)
        for Lam in range(1, min(N // 2, 5) + 1):
            d_t = len(lsh_basis(N, Lam))
            d_f = arb_dim_truncated(N, Lam)
            assert d_f.contains(flint.arb(d_t)), f"Dimension mismatch N={N}, Lam={Lam}: {d_t} not in {d_f}"
            if N in (4, 6, 8, 10) and Lam <= 4:
                dim_table.append((N, Lam, d_t, d_un))
        print(f"  N={N:2d}: untruncated d={d_un} (Weyl exact, ceiling Lam=N/2={N//2}, all-sector={d_banuls}), truncated Lam=1..{min(N//2,5)} Chebyshev verified")
    assert exact_dim_weyl(5) == 19404
    print("  Prior-art cross-check: N=10,Q=10,q=0 d=19404 matches 2009.11802 Table 5; all-sector binom(2N+1,N) matches 1707.06434 App. A & 2009.11802 Table 4")
    # Electric-norm upper bound ||h_{E,Lambda}(r)||_op <= Lambda(Lambda+2)/4 (strict at boundary link)
    st_e6, _, HE6_d, _, _, _, NL6_e = build_lsh_sparse(6, 3)
    hE_r0_max = float(np.max(0.5 * NL6_e[0] * (0.5 * NL6_e[0] + 1.0)))
    hE_mid_max = float(np.max(0.5 * NL6_e[2] * (0.5 * NL6_e[2] + 1.0)))
    assert hE_r0_max == 0.75 < 3.75 and hE_mid_max == 3.75
    print(f"  Electric norm upper bound (N=6, Lam=3): link r=0 max={hE_r0_max:.2f} < Lam(Lam+2)/4=3.75; mid link r=2 max={hE_mid_max:.2f}")

    # 2b. N=2 analytic KS <-> LSH equivalence
    _, _, HE2, HM2, HIe2, HIo2, _ = build_lsh_sparse(2, 5)
    H_lsh2 = np.diag(HE2 + 0.6 * HM2) + 1.7 * (HIe2 + HIo2).toarray()
    H_ks2 = np.array([
        [-1.2, math.sqrt(2) * 1.7, 0.0],
        [math.sqrt(2) * 1.7, 0.75, math.sqrt(2) * 1.7],
        [0.0, math.sqrt(2) * 1.7, 1.2],
    ])
    ks2_diff = float(np.max(np.abs(np.linalg.eigvalsh(H_lsh2) - np.linalg.eigvalsh(H_ks2))))
    assert ks2_diff < 1e-13
    print(f"  KS<->LSH N=2 max eigenvalue diff (x=1.7, mu=0.6): {ks2_diff:.3e}")

    # 2c. N=4 explicit Clebsch-Gordan KS <-> LSH equivalence
    x_t, mu_t = 1.3, 0.7
    _, _, HE4, HM4, HIe4, HIo4, _ = build_lsh_sparse(4, 2)
    H_lsh4 = np.diag(HE4 + mu_t * HM4) + x_t * (HIe4 + HIo4).toarray()
    H_ks4, d_ks4 = build_ks_N4_gauge_invariant(x_t, mu_t)
    ev_lsh4 = np.linalg.eigvalsh(H_lsh4)
    ev_ks4 = np.linalg.eigvalsh(H_ks4)
    ks4_diff = float(np.max(np.abs(ev_lsh4 - ev_ks4)))
    assert d_ks4 == 20 and ks4_diff < 1e-12, f"N=4 KS/LSH mismatch: {ks4_diff}"
    print(f"  KS<->LSH N=4 full CG (dim=20, x=1.3, mu=0.7) max eig diff: {ks4_diff:.3e}")

    # 2d. Exhaustive bond & nested commutator norms across Lam=1..5 (and boundary walls)
    max_hI = 0.0
    max_h1 = 0.0
    max_h2 = 0.0
    max_c12 = 0.0
    max_c01 = 0.0
    max_c001 = 0.0
    max_cA = 0.0
    max_EI_r = 0.0
    max_EEI_r = 0.0
    max_EMI_r = 0.0
    max_IIE_r = 0.0
    max_I1IE_r = 0.0
    max_MI = 0.0
    max_MMI = 0.0
    max_IIM = 0.0
    max_I1IM = 0.0
    max_dNL = set()
    max_I1h1 = 0.0
    max_h1h1 = 0.0
    max_h2h2 = 0.0
    max_h1h2_adj = 0.0
    max_h2h1_adj = 0.0
    max_Bp = 0.0

    # 2c-bis. Partial-transpose hopping lemma: color-link swap counterexample,
    # projected SU(2) link matrices V_r and product V_0 V_1, and random checks.
    cd4 = []
    for k in range(4):
        mk = np.zeros((16, 16), dtype=np.complex128)
        for s_i in range(16):
            if not ((s_i >> k) & 1):
                sg = -1.0 if (bin(s_i & ((1 << k) - 1)).count("1") % 2) else 1.0
                mk[s_i | (1 << k), s_i] = sg
        cd4.append(mk)
    c4 = [mk.conj().T for mk in cd4]

    def _hop_from_blocks(blocks: list[list[np.ndarray]]) -> tuple[np.ndarray, float, float]:
        M_mat = np.block([[blocks[0][0], blocks[0][1]], [blocks[1][0], blocks[1][1]]])
        MTc_mat = np.block([[blocks[0][0], blocks[1][0]], [blocks[0][1], blocks[1][1]]])
        dL_b = blocks[0][0].shape[0]
        B_op = np.zeros((16 * dL_b, 16 * dL_b), dtype=np.complex128)
        for a_i in range(2):
            for b_i in range(2):
                B_op += np.kron(cd4[a_i] @ c4[2 + b_i], blocks[a_i][b_i])
        return B_op, float(np.linalg.norm(M_mat, 2)), float(np.linalg.norm(MTc_mat, 2))

    swap_blk = [[np.zeros((2, 2), dtype=np.complex128) for _ in range(2)] for _ in range(2)]
    for a_i in range(2):
        for b_i in range(2):
            swap_blk[a_i][b_i][b_i, a_i] = 1.0
    B_swap, nM_swap, nMTc_swap = _hop_from_blocks(swap_blk)
    nB_swap = float(np.linalg.norm(B_swap, 2))
    nH_swap = float(np.linalg.norm(B_swap + B_swap.conj().T, 2))
    idx_n2 = [s_i * 2 + l_i for s_i in range(16) if bin(s_i).count("1") == 2 for l_i in range(2)]
    idx_n3 = [s_i * 2 + l_i for s_i in range(16) if bin(s_i).count("1") == 3 for l_i in range(2)]
    nB_swap_n2 = float(np.linalg.norm(B_swap[np.ix_(idx_n2, idx_n2)], 2))
    nB_swap_n3 = float(np.linalg.norm(B_swap[np.ix_(idx_n3, idx_n3)], 2))
    tol = 1e-11
    assert abs(nM_swap - 1.0) < tol and abs(nMTc_swap - 2.0) < tol
    assert abs(nB_swap - 2.0) < tol and abs(nH_swap - 2.0) < tol
    assert abs(nB_swap_n2 - math.sqrt(2)) < tol and abs(nB_swap_n3 - 2.0) < tol

    ss_half = [Rational(1, 2), Rational(-1, 2)]

    def _proj_su2_link(Lam_v: int) -> list[list[np.ndarray]]:
        bas = [(j2, mL2, mR2) for j2 in range(Lam_v + 1) for mL2 in range(-j2, j2 + 1, 2) for mR2 in range(-j2, j2 + 1, 2)]
        bidx = {b_t: i_b for i_b, b_t in enumerate(bas)}
        dL_v = len(bas)
        Vb = [[np.zeros((dL_v, dL_v), dtype=np.complex128) for _ in range(2)] for _ in range(2)]
        for col, (j2, mL2, mR2) in enumerate(bas):
            for j1 in (j2 - 1, j2 + 1):
                if j1 < 0 or j1 > Lam_v:
                    continue
                pref = math.sqrt((j2 + 1.0) / (j1 + 1.0))
                for a_i in range(2):
                    for b_i in range(2):
                        mL1 = mL2 + int(2 * ss_half[a_i])
                        mR1 = mR2 + int(2 * ss_half[b_i])
                        if abs(mL1) > j1 or abs(mR1) > j1:
                            continue
                        val = (
                            pref
                            * float(CG(Rational(j2, 2), Rational(mL2, 2), Rational(1, 2), ss_half[a_i], Rational(j1, 2), Rational(mL1, 2)).doit())
                            * float(CG(Rational(j2, 2), Rational(mR2, 2), Rational(1, 2), ss_half[b_i], Rational(j1, 2), Rational(mR1, 2)).doit())
                        )
                        Vb[a_i][b_i][bidx[(j1, mL1, mR1)], col] = val
        return Vb

    max_V_nrm = 0.0
    max_VTc_nrm = 0.0
    max_VB_nrm = 0.0
    max_VH_nrm = 0.0
    V1_blk = None
    for Lam_v in (1, 2, 3):
        Vb = _proj_su2_link(Lam_v)
        if Lam_v == 1:
            V1_blk = Vb
        Bv, nV, nVTc = _hop_from_blocks(Vb)
        max_V_nrm = max(max_V_nrm, nV)
        max_VTc_nrm = max(max_VTc_nrm, nVTc)
        max_VB_nrm = max(max_VB_nrm, float(np.linalg.norm(Bv, 2)))
        max_VH_nrm = max(max_VH_nrm, float(np.linalg.norm(Bv + Bv.conj().T, 2)))
    assert V1_blk is not None
    P_blk = [[sum(np.kron(V1_blk[a_i][c_i], V1_blk[c_i][b_i]) for c_i in range(2)) for b_i in range(2)] for a_i in range(2)]
    Bp_mat, nP, nPTc = _hop_from_blocks(P_blk)
    nPB = float(np.linalg.norm(Bp_mat, 2))
    nPHp = float(np.linalg.norm(Bp_mat + Bp_mat.conj().T, 2))
    nPHm = float(np.linalg.norm(Bp_mat - Bp_mat.conj().T, 2))
    assert max_V_nrm <= 1.0 + tol and max_VTc_nrm <= 1.0 + tol
    assert max_VB_nrm <= math.sqrt(2) + tol and max_VH_nrm <= 2.0 + tol
    assert nP <= 1.0 + tol and nPTc <= 1.0 + tol
    assert nPB <= math.sqrt(2) + tol and nPHp <= 2.0 + tol and nPHm <= 2.0 + tol

    # Deterministic random check of the corrected partial-transpose lemma
    rng_pt = np.random.default_rng(0)
    max_rand_B = 0.0
    max_rand_H = 0.0
    for dL_r in (2, 3):
        for _ in range(30):
            Mr = rng_pt.normal(size=(2 * dL_r, 2 * dL_r)) + 1j * rng_pt.normal(size=(2 * dL_r, 2 * dL_r))
            rblk = [[Mr[a_i * dL_r:(a_i + 1) * dL_r, b_i * dL_r:(b_i + 1) * dL_r] for b_i in range(2)] for a_i in range(2)]
            MTcr = np.block([[rblk[0][0], rblk[1][0]], [rblk[0][1], rblk[1][1]]])
            sc_r = max(float(np.linalg.norm(Mr, 2)), float(np.linalg.norm(MTcr, 2)))
            rblk = [[b_m / sc_r for b_m in row] for row in rblk]
            Br, _, _ = _hop_from_blocks(rblk)
            zeta_r = np.exp(1j * float(rng_pt.uniform(0.0, 2.0 * math.pi)))
            max_rand_B = max(max_rand_B, float(np.linalg.norm(Br, 2)))
            max_rand_H = max(max_rand_H, float(np.linalg.norm(Br + zeta_r * Br.conj().T, 2)))
    assert max_rand_B <= math.sqrt(2) + tol and max_rand_H <= 2.0 + tol

    # 2d. Exhaustive bond & nested commutator norms across Lam=1..5 (and boundary walls)
    for Lam in range(1, 6):
        for NR0 in range(Lam + 1):
            for NL1 in range(Lam + 1):
                for NI in range(3):
                    for NO in range(3):
                        st, hE, hM, h1, h2 = build_lsh_terms_chain(2, Lam, NR0, NL1, NI, NO)
                        if not st:
                            continue
                        hI = h1[0] + h2[0]
                        HM = hM[0] + hM[1]
                        # Isolate B_{0,+} (strictly Delta H_M = +2)
                        hm_d = np.diag(HM)
                        Bp = hI * ((hm_d[:, None] - hm_d[None, :]) > 1.5)
                        max_Bp = max(max_Bp, float(np.linalg.norm(Bp, 2)))
                        max_hI = max(max_hI, float(np.linalg.norm(hI, 2)))
                        max_h1 = max(max_h1, float(np.linalg.norm(h1[0], 2)))
                        max_h2 = max(max_h2, float(np.linalg.norm(h2[0], 2)))
                        max_c12 = max(max_c12, float(np.linalg.norm(comm(h1[0], h2[0]), 2)))
                        max_EI_r = max(max_EI_r, float(np.linalg.norm(comm(hE[0], hI), 2)) / (Lam + 1))
                        max_EEI_r = max(max_EEI_r, float(np.linalg.norm(comm(hE[0], comm(hE[0], hI)), 2)) / ((Lam + 1) ** 2 / 2))
                        max_EMI_r = max(max_EMI_r, float(np.linalg.norm(comm(hE[0], comm(HM, hI)), 2)) / (2 * (Lam + 1)))
                        max_IIE_r = max(max_IIE_r, float(np.linalg.norm(comm(hI, comm(hI, hE[0])), 2)) / (4 * Lam + 6))
                        max_MI = max(max_MI, float(np.linalg.norm(comm(HM, hI), 2)))
                        max_MMI = max(max_MMI, float(np.linalg.norm(comm(HM, comm(HM, hI)), 2)))
                        max_IIM = max(max_IIM, float(np.linalg.norm(comm(hI, comm(hI, HM)), 2)))
                        for i, s1 in enumerate(st):
                            for j, s2 in enumerate(st):
                                if abs(hI[i, j]) > 1e-14:
                                    max_dNL.add((s1[0][0] + s1[0][2] * (1 - s1[0][1])) - (s2[0][0] + s2[0][2] * (1 - s2[0][1])))

    # 3-site exhaustive for Lam=1..3
    for Lam in (1, 2, 3):
        for NR0 in range(Lam + 1):
            for NL2 in range(Lam + 1):
                for NI in range(4):
                    for NO in range(4):
                        st, hE, hM, h1, h2 = build_lsh_terms_chain(3, Lam, NR0, NL2, NI, NO)
                        if not st:
                            continue
                        hI0 = h1[0] + h2[0]
                        hI1 = h1[1] + h2[1]
                        HM = hM[0] + hM[1] + hM[2]
                        max_c01 = max(max_c01, float(np.linalg.norm(comm(hI0, hI1), 2)))
                        max_c001 = max(max_c001, float(np.linalg.norm(comm(hI0, comm(hI0, hI1)), 2)))
                        max_I1IE_r = max(max_I1IE_r, float(np.linalg.norm(comm(hI1, comm(hE[0], hI0)), 2)) / (Lam + 1))
                        max_I1IM = max(max_I1IM, float(np.linalg.norm(comm(hI1, comm(hI0, HM)), 2)))
                        max_I1h1 = max(max_I1h1, float(np.linalg.norm(comm(hI0, h1[1]), 2)), float(np.linalg.norm(comm(hI0, h2[1]), 2)))
                        max_h1h1 = max(max_h1h1, float(np.linalg.norm(comm(h1[0], h1[1]), 2)))
                        max_h2h2 = max(max_h2h2, float(np.linalg.norm(comm(h2[0], h2[1]), 2)))
                        max_h1h2_adj = max(max_h1h2_adj, float(np.linalg.norm(comm(h1[0], h2[1]), 2)))
                        max_h2h1_adj = max(max_h2h1_adj, float(np.linalg.norm(comm(h2[0], h1[1]), 2)))

    # Explicit boundary checks for split-bond proof:
    # (i) s_3 = (0,1,1; 0,0,0) IS allowed at p=0 in [h1(0), h2(0)] (gives ad = 2)
    st_p0, _, _, h1_p0, h2_p0 = build_lsh_terms_chain(2, 2, 0, 0, 1, 1)
    idx_p0 = {s_t: i_t for i_t, s_t in enumerate(st_p0)}
    s0_p0 = ((0, 0, 0), (0, 1, 1))
    s2_p0 = ((0, 0, 1), (0, 1, 0))
    s3_p0 = ((0, 1, 1), (0, 0, 0))
    assert s0_p0 in idx_p0 and s2_p0 in idx_p0 and s3_p0 in idx_p0
    c_p0 = comm(h1_p0[0], h2_p0[0])
    c_p0_val = float(c_p0[idx_p0[s0_p0], idx_p0[s3_p0]])
    assert abs(c_p0_val - 2.0) < 1e-12
    # And p = Lambda = 2 gives bc = 2/3
    st_pL, _, _, h1_pL, h2_pL = build_lsh_terms_chain(2, 2, 2, 2, 1, 1)
    idx_pL = {s_t: i_t for i_t, s_t in enumerate(st_pL)}
    c_pL_val = float(comm(h1_pL[0], h2_pL[0])[idx_pL[((2, 0, 0), (2, 1, 1))], idx_pL[((2, 1, 1), (2, 0, 0))]])
    assert abs(abs(c_pL_val) - 2.0 / 3.0) < 1e-12

    # (ii) Exact mixed-channel [h1(0), h2(1)] formula incl. L_0=0, site r=(0,1,0), and Case-2 cancellation
    mixed_L0_0_010_vals = []
    for L0_m in range(4):
        for ni0_m in (0, 1):
            for no2_m in (0, 1):
                nl2_m = L0_m + no2_m
                st_m, _, _, h1_m, h2_m = build_lsh_terms_chain(3, L0_m + 2, L0_m + ni0_m, nl2_m, ni0_m + 1, 1 + no2_m)
                im = {s_t: i_t for i_t, s_t in enumerate(st_m)}
                s_in = ((L0_m, ni0_m, 0), (L0_m, 0, 1), (nl2_m, 1, no2_m))
                s_out = ((L0_m + ni0_m, ni0_m, 1), (L0_m, 1, 0), (L0_m, 0, no2_m))
                val_m = float(comm(h1_m[0], h2_m[1])[im[s_out], im[s_in]])
                pred_m = math.sqrt((L0_m + 2 - ni0_m) * (L0_m + 2 - no2_m)) / ((L0_m + 1) * (L0_m + 2))
                assert abs(val_m - pred_m) < 1e-12, f"Mixed mismatch L0={L0_m} ni0={ni0_m} no2={no2_m}: {val_m} vs {pred_m}"
                if L0_m == 0 and ni0_m == 1:
                    mixed_L0_0_010_vals.append(val_m)
                # Case-2 cancellation: (no(r+1)=1, ni(r+1)=1)
                for Lam_c in (L0_m + 1, L0_m + 2):
                    st_c, _, _, h1_c, h2_c = build_lsh_terms_chain(3, Lam_c, L0_m + ni0_m, L0_m + no2_m, ni0_m + 1, 1 + no2_m)
                    ic = {s_t: i_t for i_t, s_t in enumerate(st_c)}
                    sc_in = ((L0_m, ni0_m, 0), (L0_m, 1, 1), (L0_m, 0, no2_m))
                    sc_out = ((L0_m + ni0_m, ni0_m, 1), (L0_m + 1, 0, 0), (L0_m + no2_m, 1, no2_m))
                    assert abs(float(comm(h1_c[0], h2_c[1])[ic[sc_out], ic[sc_in]])) < 1e-12
    assert abs(mixed_L0_0_010_vals[0] - 1.0 / math.sqrt(2)) < 1e-12 and abs(mixed_L0_0_010_vals[1] - 0.5) < 1e-12

    # 4-site exhaustive for Lam=1..2 (plus Lam=3 boundary check)
    for Lam in (1, 2):
        for NR0 in range(Lam + 1):
            for NL3 in range(Lam + 1):
                for NI in range(5):
                    for NO in range(5):
                        st, hE, hM, h1, h2 = build_lsh_terms_chain(4, Lam, NR0, NL3, NI, NO)
                        if not st:
                            continue
                        hI0 = h1[0] + h2[0]
                        hI1 = h1[1] + h2[1]
                        hI2 = h1[2] + h2[2]
                        max_cA = max(max_cA, float(np.linalg.norm(comm(hI0 + hI2, comm(hI0 + hI2, hI1)), 2)))

    tol = 1e-11
    assert max_dNL == {-1, 1}
    assert max_hI <= 2.0 + tol and max_hI >= 2.0 - tol
    assert max_h1 <= math.sqrt(2) + tol and max_h2 <= math.sqrt(2) + tol
    assert max_c12 <= 2.0 + tol and max_c01 <= 2.0 + tol and max_c001 <= 2.0 + tol
    assert max_cA <= 8.0 + tol
    assert max_EI_r <= 1.0 + tol and max_EEI_r <= 1.0 + tol and max_EMI_r <= 1.0 + tol
    assert max_IIE_r <= 1.0 + tol and max_I1IE_r <= 1.0 + tol
    assert max_MI <= 4.0 + tol and max_MMI <= 8.0 + tol and max_IIM <= 8.0 + tol and max_I1IM <= 4.0 + tol
    assert max_I1h1 <= math.sqrt(2) + tol
    assert max_h1h1 <= math.sqrt(2) + tol and max_h2h2 <= math.sqrt(2) + tol
    assert max_h1h2_adj <= 1.0 + tol and max_h2h1_adj <= 1.0 + tol
    assert max_Bp <= math.sqrt(2) + tol

    print(f"  color-link swap counterex: ||M||={nM_swap:.1f}, ||M^Tc||={nMTc_swap:.1f}, ||B||={nB_swap:.1f} (n=2: {nB_swap_n2:.6f}, n=3: {nB_swap_n3:.1f}), ||B+B^d||={nH_swap:.1f}")
    print(f"  proj SU(2) V_r (Lam=1..3): max ||V||={max_V_nrm:.8f}, ||V^Tc||={max_VTc_nrm:.8f}, ||B||={max_VB_nrm:.8f}, ||B+B^d||={max_VH_nrm:.8f}")
    print(f"  proj SU(2) V_0 V_1 (Lam=1): ||V0V1||={nP:.8f}, ||(V0V1)^Tc||={nPTc:.8f}, ||B||={nPB:.8f}, ||B+-B^d||=({nPHp:.8f},{nPHm:.8f})")
    print(f"  random partial-transpose check (60 trials): max ||B||={max_rand_B:.6f} <= sqrt(2), max ||B+zB^d||={max_rand_H:.6f} <= 2")
    print(f"  split-bond checks: s3(p=0) [h1,h2]={c_p0_val:+.6f} (p=Lam: {c_pL_val:+.6f}); L0=0,(0,1,0) [h1,h2']=({mixed_L0_0_010_vals[0]:.6f},{mixed_L0_0_010_vals[1]:.6f}); Case-2 cancel OK")
    print(f"  adj split norms: [h1,h1']={max_h1h1:.8f}, [h2,h2']={max_h2h2:.8f} (<=sqrt(2)), [h1,h2']={max_h1h2_adj:.8f}, [h2,h1']={max_h2h1_adj:.8f} (<=1)")
    print(f"  delta_NL values: {sorted(max_dNL)}")
    print(f"  max ||hI||/x={max_hI:.8f} (bound 2), ||h1||/x={max_h1:.8f} (sqrt(2)), ||B_+||/x={max_Bp:.8f} (sqrt(2)), ||[h1,h2]||/x^2={max_c12:.8f} (2)")
    print(f"  max ||[hI0,hI1]||/x^2={max_c01:.8f} (2), ||[hI0,[hI0,hI1]]||/x^3={max_c001:.8f} (2), ||[hI0+hI2,[hI0+hI2,hI1]]||/x^3={max_cA:.8f} (8)")
    print(f"  max ratios vs Thm1 bounds (must be <= 1): [E,I]={max_EI_r:.4f}, [E,[E,I]]={max_EEI_r:.4f}, [E,[M,I]]={max_EMI_r:.4f}, [I,[I,E]]={max_IIE_r:.4f}, [I1,[E0,I0]]={max_I1IE_r:.4f}")
    print(f"  max mass norms: [M,I]={max_MI:.4f} (4), [M,[M,I]]={max_MMI:.4f} (8), [I,[I,M]]={max_IIM:.4f} (8), [I1,[I0,M]]={max_I1IM:.4f} (4)")
    return {
        "ks2_diff": ks2_diff,
        "ks4_diff": ks4_diff,
        "swap_counterex_norm": nB_swap,
        "max_hI": max_hI,
        "max_c01": max_c01,
        "max_cA": max_cA,
        "max_EI_ratio": max_EI_r,
        "max_IIE_ratio": max_IIE_r,
        "max_I1IE_ratio": max_I1IE_r,
        "dim_table": dim_table,
    }


# ---------------------------------------------------------------------------
# Check 3: Theorem 2 — certified truncation bound vs exact N=8 dynamics
# ---------------------------------------------------------------------------

def check_theorem2() -> dict:
    print("\n=== CHECK 3: THEOREM 2 (ELECTRIC-FLUX TRUNCATION BOUND) ===")
    st8, idx8, HE8, HM8, HIe8, HIo8, NL8 = build_lsh_sparse(8, 4)
    scv8 = ((0, 1, 1), (0, 0, 0)) * 4
    psi_scv = np.zeros(len(st8), dtype=np.complex128)
    psi_scv[idx8[scv8]] = 1.0
    str8 = ((0, 1, 1), (0, 0, 0), (0, 0, 1), (1, 0, 0), (1, 1, 1), (0, 1, 0), (0, 1, 1), (0, 0, 0))
    psi_str = np.zeros(len(st8), dtype=np.complex128)
    psi_str[idx8[str8]] = 1.0

    rows = []
    for label, psi0, Lam0, x, mg, gts in [
        ("SCV", psi_scv, 0, 4, 0.5, [0.2, 0.5, 1.0]),
        ("STR3", psi_str, 1, 4, 0.5, [0.2, 0.5, 1.0]),
        ("SCV", psi_scv, 0, 9, 0.2, [0.2, 0.5]),
    ]:
        mu = 2.0 * mg * math.sqrt(x)
        H = diags(HE8 + mu * HM8) + float(x) * (HIe8 + HIo8)
        for gt in gts:
            tt_a = arb_from_frac(round(gt * 100), 100) / (flint.arb(2) * flint.arb(x).sqrt())
            tt = float(tt_a.mid())
            rho_a = flint.arb(2 * x) * tt_a
            psi = expm_multiply(-1j * H * tt, psi0)
            p = np.abs(psi) ** 2
            for Lam in (1, 2, 3):
                if Lam < Lam0:
                    continue
                d = Lam + 1 - Lam0
                p_leak = max(float(p[NL8[r] >= Lam + 1].sum()) for r in range(7))
                phi_a = arb_Phi(d, rho_a)
                phi_hi = arb_upper_float(phi_a)
                assert p_leak <= phi_hi + 1e-16, f"Thm2 violation: {p_leak} > {phi_hi}"
                _, _, phi_str = arb_enclosure(phi_a, 6)
                # Also check unitary truncation error ||e^{-iHt}psi0 - e^{-iH_Lam t}psi0|| vs Duhamel bound
                keep = np.all(NL8 <= Lam, axis=0)
                stL, idxL, HEL, HML, HIeL, HIoL, _ = build_lsh_sparse(8, Lam)
                psi0L = np.zeros(len(stL), dtype=np.complex128)
                src_st = scv8 if label == "SCV" else str8
                psi0L[idxL[src_st]] = 1.0
                HL = diags(HEL + mu * HML) + float(x) * (HIeL + HIoL)
                psiL = expm_multiply(-1j * HL * tt, psi0L)
                emb = np.zeros(len(st8), dtype=np.complex128)
                emb[keep] = psiL
                u_err = float(np.linalg.norm(psi - emb))
                duh_a = flint.arb(2) if Lam == Lam0 else arb_duhamel_trunc_bound(8, Lam, Lam0, flint.arb(x), tt_a)
                duh_hi = arb_upper_float(duh_a)
                assert u_err <= duh_hi + 1e-15, f"Duhamel violation: {u_err} > {duh_hi}"
                _, _, duh_str = arb_enclosure(duh_a, 6)
                rows.append((label, x, mg, gt, Lam, p_leak, phi_str, u_err, duh_str))
                if Lam == 3 or (label == "STR3" and gt == 0.5):
                    print(f"  {label:4s} x={x} m/g={mg} gt={gt:.1f} Lam={Lam} (d={d}): leak={p_leak:.3e} <= {phi_str} | u_err={u_err:.3e} <= {duh_str}")

    # Raw evaluations of our Theorem 2 sufficient formula using hopping norm 2x vs 8x (4x-norm),
    # alongside the exact Q=N,q=0,l0=0 sector ceiling Lambda_ceil = N/2.
    thresh_table = []
    for (N, x, gt, eps_pow) in [(10, 4, 1.0, 3), (10, 4, 1.0, 6), (128, 16, 8.0, 3), (128, 16, 8.0, 6), (60, 100, 0.75, 3), (60, 100, 0.75, 6)]:
        tt_a = arb_from_frac(round(gt * 100), 100) / (flint.arb(2) * flint.arb(x).sqrt())
        eps_a = flint.arb(10) ** (-eps_pow)
        lam_ours = 1
        while arb_duhamel_trunc_bound(N, lam_ours, 0, flint.arb(x), tt_a).upper() > eps_a.lower():
            lam_ours += 1
        # Same sufficient formula evaluated with the 4x-larger entrywise hopping norm (8x instead of 2x)
        lam_4x = 1
        while arb_duhamel_trunc_bound(N, lam_4x, 0, flint.arb(4 * x), tt_a).upper() > eps_a.lower():
            lam_4x += 1
        assert lam_ours < lam_4x
        ceil_N = N // 2
        eff_ours = min(lam_ours, ceil_N)
        eff_4x = min(lam_4x, ceil_N)
        thresh_table.append((N, x, gt, f"1e-{eps_pow}", lam_ours, lam_4x, ceil_N, eff_ours, eff_4x))
        print(
            f"  Thm2_suf(N={N:3d}, x={x:3d}, gt={gt:4.2f}, eps=1e-{eps_pow}): "
            f"2x-norm={lam_ours:3d} vs 8x-norm={lam_4x:3d} (raw={lam_4x/lam_ours:.2f}x) | "
            f"ceiling N/2={ceil_N:2d} -> eff=({eff_ours:2d} vs {eff_4x:2d})"
        )

    return {"checked_cases": len(rows), "thresholds": thresh_table}


# ---------------------------------------------------------------------------
# Check 4: Theorem 3 — certified 1D Lieb-Robinson boundary error bound
# ---------------------------------------------------------------------------

def check_theorem3() -> dict:
    print("\n=== CHECK 4: THEOREM 3 (1D LIEB-ROBINSON BOUNDARY/VOLUME BOUND) ===")
    comparisons = [
        (4, 8, 1, 2, 1.0, 0.5, [0.05, 0.1, 0.2, 0.4]),
        (6, 10, 2, 3, 1.0, 0.5, [0.05, 0.1, 0.2, 0.4, 0.8]),
        (6, 10, 2, 3, 2.0, 2.0, [0.05, 0.1, 0.2, 0.4]),
    ]
    n_cases = 0
    sample_rows = []
    for Ns, Nl, rs, ell, x, mg, tts in comparisons:
        Lam_s = Ns // 2
        Lam_l = Nl // 2
        # Both lattices start in SCV (same local state on embedded region!)
        mu = 2.0 * mg * math.sqrt(x)
        sts, idxs, HEs, HMs, HIes, HIos, NLs = build_lsh_sparse(Ns, Lam_s)
        stl, idxl, HEl, HMl, HIel, HIol, NLl = build_lsh_sparse(Nl, Lam_l)
        p0s = np.zeros(len(sts), dtype=np.complex128)
        p0s[idxs[((0, 1, 1), (0, 0, 0)) * (Ns // 2)]] = 1.0
        p0l = np.zeros(len(stl), dtype=np.complex128)
        p0l[idxl[((0, 1, 1), (0, 0, 0)) * (Nl // 2)]] = 1.0
        Hs = diags(HEs + mu * HMs) + float(x) * (HIes + HIos)
        Hl = diags(HEl + mu * HMl) + float(x) * (HIel + HIol)
        rl = rs + (Nl - Ns) // 2
        op_s = 0.5 * NLs[rs] * (0.5 * NLs[rs] + 1.0)
        op_l = 0.5 * NLl[rl] * (0.5 * NLl[rl] + 1.0)
        # Operator norm of h_E(r) on Lam_l
        norm_O = flint.arb(Lam_l) * (flint.arb(Lam_l) + flint.arb(2)) / flint.arb(4)
        for tt in tts:
            tt_a = arb_from_frac(round(tt * 100), 100)
            ps = expm_multiply(-1j * Hs * tt, p0s)
            pl = expm_multiply(-1j * Hl * tt, p0l)
            es = float((np.abs(ps) ** 2) @ op_s)
            el = float((np.abs(pl) ** 2) @ op_l)
            diff = abs(es - el)
            # Certified bound: 4 * x * ||O|| * tt * (2 * I_ell(8 x tt))
            bnd_a = flint.arb(8) * flint.arb(x) * norm_O * tt_a * arb_bessel_i(ell, flint.arb(8 * x) * tt_a)
            bnd_hi = arb_upper_float(bnd_a)
            assert diff <= bnd_hi + 1e-15, f"Thm3 violation: {diff} > {bnd_hi}"
            _, _, bnd_str = arb_enclosure(bnd_a, 6)
            n_cases += 1
            if Ns == 6 and x == 1.0:
                sample_rows.append((tt, diff, bnd_str))
                print(f"  N=6 vs 10 (ell={ell}, x={x}, m/g={mg}, tt={tt:.2f}): |dE^2|={diff:.4e} <= {bnd_str}")
            elif tt in (0.1, 0.2):
                print(f"  N={Ns} vs {Nl} (ell={ell}, x={x}, m/g={mg}, tt={tt:.2f}): |dE^2|={diff:.4e} <= {bnd_str}")

    # Certified threshold of the Bessel majorant I_ell(z):
    # F(alpha) = sqrt(alpha^2 + 1) - alpha * arsinh(alpha) = 0 => alpha_* = X_0 of Wang & Hazzard (2020) Eq. (49),
    # c_* = 4*alpha_* ~ 6.035518 (threshold of majorant, not sharp dynamical speed).
    a_star, b_star, c_star = arb_bessel_threshold()
    _, _, a_star_str = arb_enclosure(a_star, 9)
    _, _, b_star_str = arb_enclosure(b_star, 9)
    _, _, c_star_str = arb_enclosure(c_star, 9)
    two_e = flint.arb(2) * flint.arb(1).exp()
    assert c_star.lower() > two_e.upper()
    print(f"  Bessel majorant threshold: alpha_*={a_star_str} (=X_0, 1908.03997 Eq.49), beta_*={b_star_str}, c_*=4*alpha_*={c_star_str} (> 2e)")

    # Demonstrate failure of the incorrect 2e buffer at gt=8.0, ga=0.10 (z=320, ell=435)
    z_fail = flint.arb(320)
    b_435 = z_fail * arb_bessel_i(435, z_fail)
    assert b_435.lower() > flint.arb(10) ** 23
    _, _, b_435_str = arb_enclosure(b_435, 7)
    print(f"  2e-buffer counterex (gt=8.0, ga=0.10, z=320, ell=435, ||O||=1): z*I_435(320)={b_435_str} (> 1e23)")

    # Certified minimum buffer ell_min for ||O||=1 and electric-norm upper bound ||h_{E,Lambda}|| <= Lambda(Lambda+2)/4
    # (showing both raw Thm 2 sufficient Lambda_128 and sector-ceiling-capped Lam_eff = min(Lam_128, 64))
    buf_table = []
    for (gt, ga_inv, eps_pow) in [(1.0, 4, 3), (1.0, 4, 6), (8.0, 4, 3), (8.0, 10, 3), (8.0, 10, 6)]:
        x = ga_inv * ga_inv
        tt_a = arb_from_frac(round(gt * 100), 100) / (flint.arb(2) * flint.arb(ga_inv))
        z = flint.arb(8 * x) * tt_a  # = 4 * gt / ga
        eps_a = flint.arb(10) ** (-eps_pow)
        ell_m = max(1, int(float((a_star * z).mid())) - 2)
        while (z * arb_bessel_i(ell_m, z)).upper() > eps_a.lower():
            ell_m += 1
        # Verify global Chernoff bound I_ell(z) <= exp(z*F(ell/z)) and concavity margin
        ch_m = z * (z * arb_bessel_debye_F(flint.arb(ell_m) / z)).exp()
        assert (z * arb_bessel_i(ell_m, z)).upper() <= ch_m.upper()
        ell_suf = int(math.ceil(arb_upper_float(a_star * z + (z / eps_a).log() / b_star)))
        assert ell_m <= ell_suf
        assert (z * arb_bessel_i(ell_suf, z)).upper() <= eps_a.lower()
        # Electric-norm upper bound ||h_{E,Lambda}|| <= Lambda(Lambda+2)/4 at N=128 raw vs ceiling-capped Lambda
        lam_128 = 1
        while arb_duhamel_trunc_bound(128, lam_128, 0, flint.arb(x), tt_a).upper() > eps_a.lower():
            lam_128 += 1
        lam_eff = min(lam_128, 64)
        norm_E = flint.arb(lam_128) * flint.arb(lam_128 + 2) / flint.arb(4)
        norm_eff = flint.arb(lam_eff) * flint.arb(lam_eff + 2) / flint.arb(4)
        ell_E = ell_m
        while (z * norm_E * arb_bessel_i(ell_E, z)).upper() > eps_a.lower():
            ell_E += 1
        ell_E_suf = int(math.ceil(arb_upper_float(a_star * z + (z * norm_E / eps_a).log() / b_star)))
        assert ell_E <= ell_E_suf
        assert (z * norm_E * arb_bessel_i(ell_E_suf, z)).upper() <= eps_a.lower()
        ell_Ec = ell_m
        while (z * norm_eff * arb_bessel_i(ell_Ec, z)).upper() > eps_a.lower():
            ell_Ec += 1
        ell_Ec_suf = int(math.ceil(arb_upper_float(a_star * z + (z * norm_eff / eps_a).log() / b_star)))
        assert ell_Ec <= ell_Ec_suf
        assert (z * norm_eff * arb_bessel_i(ell_Ec_suf, z)).upper() <= eps_a.lower()
        gL_buf = float(ell_m) / float(ga_inv)
        gL_E = float(ell_E) / float(ga_inv)
        buf_table.append((gt, 1.0 / ga_inv, f"1e-{eps_pow}", ell_m, gL_buf, ell_suf, lam_128, lam_eff, ell_E, gL_E, ell_E_suf, ell_Ec, ell_Ec_suf))
        cap_note = f", cap64->{ell_Ec}(suf={ell_Ec_suf})" if lam_eff < lam_128 else ""
        print(
            f"  ell_min(gt={gt:3.1f}, ga={1/ga_inv:4.2f}, eps=1e-{eps_pow}): "
            f"||O||=1 -> ell={ell_m:3d} (gL/gt={gL_buf/gt:.3f}, suf={ell_suf:3d}) | "
            f"h_E<=L(L+2)/4 (rawL={lam_128:3d}) -> ell={ell_E:3d} (gL/gt={gL_E/gt:.3f}, suf={ell_E_suf:3d}{cap_note})"
        )

    return {"checked_cases": n_cases, "sample_rows": sample_rows, "buf_table": buf_table, "bessel_c_star": float(c_star.mid())}


# ---------------------------------------------------------------------------
# Check 5: Theorem 4 — even-odd 2nd-order Trotter bounds vs exact & DSS23
# ---------------------------------------------------------------------------

def trotter_eo_2nd_dense(HE_d: np.ndarray, HM_d: np.ndarray, HIe: np.ndarray, HIo: np.ndarray, x: float, mu: float, dt: float, s: int) -> np.ndarray:
    U0 = np.diag(np.exp(-1j * (0.5 * dt) * (HE_d + mu * HM_d)))
    Ue = expm(-1j * (0.5 * dt * x) * HIe)
    Uo = expm(-1j * (dt * x) * HIo)
    V = U0 @ Ue @ Uo @ Ue @ U0
    return np.linalg.matrix_power(V, s)


def check_theorem4() -> dict:
    print("\n=== CHECK 5: THEOREM 4 (EVEN-ODD 2ND-ORDER TROTTER BOUNDS; DISTINCT-TRUNCATION/ALGO DSS23 EST.) ===")
    # 5a. Distinct truncation spaces: loop cutoff n_l <= Lam_nl vs link cutoff N_L <= Lam
    loop_link_counts = {}
    for N_c in (4, 6, 8):
        for Lam_nl in range(0, N_c // 2):
            s_lp = set(lsh_basis_loop(N_c, Lam_nl))
            s_lk = set(lsh_basis(N_c, Lam_nl + 1))
            assert s_lp.issubset(s_lk)
            if Lam_nl + 1 <= N_c // 2 - 1:
                assert len(s_lp) < len(s_lk)
                s_lp_hi = set(lsh_basis_loop(N_c, Lam_nl + 1))
                assert s_lk.issubset(s_lp_hi) and len(s_lk) < len(s_lp_hi)
            loop_link_counts[(N_c, Lam_nl)] = (len(s_lp), len(s_lk))
    assert loop_link_counts[(4, 0)] == (13, 19)
    print(
        f"  Cutoff mismatch (Q=N,q=0,l0=0): "
        f"N=4 (loop0={loop_link_counts[(4,0)][0]}, link1={loop_link_counts[(4,0)][1]}, loop1={len(lsh_basis_loop(4,1))}); "
        f"N=6 (loop0={loop_link_counts[(6,0)][0]}, link1={loop_link_counts[(6,0)][1]}, loop1={loop_link_counts[(6,1)][0]}, link2={loop_link_counts[(6,1)][1]}); "
        f"N=8 (loop1={loop_link_counts[(8,1)][0]}, link2={loop_link_counts[(8,1)][1]}, loop2={loop_link_counts[(8,2)][0]}, link3={loop_link_counts[(8,2)][1]})"
    )
    # Mixed-channel obstruction on 3-site loop-cutoff subspace: ||[h1(0), h2(1)]|| = 2, 3/2, 4/3 > 1
    obs_vals = []
    for Lam_nl in (0, 1, 2):
        Lam_c = Lam_nl + 1
        mx_lp = 0.0
        for NR0_c in range(Lam_c + 1):
            for NL2_c in range(Lam_c + 1):
                for NI_c in range(4):
                    for NO_c in range(4):
                        st_c, _, _, h1_c, h2_c = build_lsh_terms_chain(3, Lam_c, NR0_c, NL2_c, NI_c, NO_c)
                        keep_c = [i_c for i_c, sc in enumerate(st_c) if all(site[0] <= Lam_nl for site in sc)]
                        if not keep_c:
                            continue
                        h10_lp = h1_c[0][np.ix_(keep_c, keep_c)]
                        h21_lp = h2_c[1][np.ix_(keep_c, keep_c)]
                        mx_lp = max(mx_lp, float(np.linalg.norm(comm(h10_lp, h21_lp), 2)))
        assert abs(mx_lp - (Lam_nl + 2.0) / (Lam_nl + 1.0)) < 1e-11
        obs_vals.append(mx_lp)
    print(f"  Loop-cutoff ||[h1(0),h2(1)]|| obstruction (3-site, Lam_nl=0,1,2): {obs_vals[0]:.4f}, {obs_vals[1]:.4f}, {obs_vals[2]:.4f} (> 1; Thm 1(b.3) requires link cutoff)")

    # Direct V_2^{DSS} sequential check on N=4 loop(0) (13 states) vs link(1) (19 states)
    _, hE_l0, hM_l0, h1_l0, h2_l0 = build_loop_N_terms(4, 0)
    x_d, mu_d, tt_d, s_d = 1.0, 1.0, 0.2, 10
    dt_d = tt_d / s_d
    Uex_l0 = expm(-1j * tt_d * (sum(hE_l0) + mu_d * sum(hM_l0) + x_d * (sum(h1_l0) + sum(h2_l0))))

    def _v1_dss(hE_l, hM_l, h1_l, h2_l, tau):
        U_m = np.eye(hE_l[0].shape[0], dtype=np.complex128)
        for r_i in range(len(hE_l)):
            U_m = U_m @ expm(-1j * tau * (hE_l[r_i] + mu_d * hM_l[r_i]))
            U_m = U_m @ expm(-1j * tau * x_d * h1_l[r_i])
            U_m = U_m @ expm(-1j * tau * x_d * h2_l[r_i])
        return U_m @ expm(-1j * tau * mu_d * hM_l[-1])

    V1_a = _v1_dss(hE_l0, hM_l0, h1_l0, h2_l0, 0.5 * dt_d)
    V1_b = _v1_dss(hE_l0, hM_l0, h1_l0, h2_l0, -0.5 * dt_d)
    err_dss_l0 = float(np.linalg.norm(np.linalg.matrix_power(V1_a @ V1_b.conj().T, s_d) - Uex_l0, 2))
    bnd_dss_l0_a = flint.arb(4) * ((arb_from_frac(1, 5) ** 3) / flint.arb(100)) * rho_DSS23(flint.arb(1), 0, flint.arb(1))
    assert err_dss_l0 <= arb_upper_float(bnd_dss_l0_a)
    _, hE_k1, hM_k1, h1_k1, h2_k1 = build_lsh_terms_chain(4, 1, 0, 0, 2, 2)
    Uex_k1 = expm(-1j * tt_d * (sum(hE_k1) + mu_d * sum(hM_k1) + x_d * (sum(h1_k1) + sum(h2_k1))))
    V1_ka = _v1_dss(hE_k1, hM_k1, h1_k1, h2_k1, 0.5 * dt_d)
    V1_kb = _v1_dss(hE_k1, hM_k1, h1_k1, h2_k1, -0.5 * dt_d)
    err_dss_k1 = float(np.linalg.norm(np.linalg.matrix_power(V1_ka @ V1_kb.conj().T, s_d) - Uex_k1, 2))
    Ae1_k = x_d * (h1_k1[0] + h1_k1[2]); Ae2_k = x_d * (h2_k1[0] + h2_k1[2])
    Ao1_k = x_d * h1_k1[1]; Ao2_k = x_d * h2_k1[1]; H0_k = sum(hE_k1) + mu_d * sum(hM_k1)
    V_sp_k = expm(-0.5j * dt_d * H0_k) @ expm(-0.5j * dt_d * Ae1_k) @ expm(-0.5j * dt_d * Ae2_k) @ expm(-0.5j * dt_d * Ao1_k) @ expm(-1j * dt_d * Ao2_k) @ expm(-0.5j * dt_d * Ao1_k) @ expm(-0.5j * dt_d * Ae2_k) @ expm(-0.5j * dt_d * Ae1_k) @ expm(-0.5j * dt_d * H0_k)
    err_sp_k1 = float(np.linalg.norm(np.linalg.matrix_power(V_sp_k, s_d) - Uex_k1, 2))
    print(f"  N=4 V2_DSS(loop0,d=13): act={err_dss_l0:.4e} <= DSS23={arb_enclosure(bnd_dss_l0_a, 6)[2]} | link1(d=19): V2_DSS={err_dss_k1:.4e}, V2_eo_split={err_sp_k1:.4e}")

    exact_checks = []
    for (N, Lam, x, mg, tt_num, tt_den, s) in [
        (4, 1, 1.0, 0.5, 1, 5, 10),
        (4, 2, 2.0, 0.5, 1, 5, 10),
        (4, 2, 4.0, 0.2, 1, 10, 20),
        (6, 1, 2.0, 0.5, 1, 10, 10),
        (6, 2, 2.0, 0.5, 1, 10, 10),
    ]:
        _, _, HE_d, HM_d, HIe, HIo, _ = build_lsh_sparse(N, Lam)
        mu = 2.0 * mg * math.sqrt(x)
        tt = tt_num / tt_den
        HIe_a = HIe.toarray()
        HIo_a = HIo.toarray()
        U_ex = expm(-1j * (np.diag(HE_d + mu * HM_d) + x * (HIe_a + HIo_a)) * tt)
        V_eo = trotter_eo_2nd_dense(HE_d, HM_d, HIe_a, HIo_a, x, mu, tt / s, s)
        err_act = float(np.linalg.norm(V_eo - U_ex, 2))
        x_a = flint.arb(int(x))
        mu_a = flint.arb(2) * arb_from_frac(round(mg * 10), 10) * x_a.sqrt()
        tt_a = arb_from_frac(tt_num, tt_den)
        bnd_eo_a = (tt_a ** 3 / flint.arb(s * s)) * rho_eo_total(N, x_a, Lam, mu_a)
        bnd_dss_a = flint.arb(N) * (tt_a ** 3 / flint.arb(s * s)) * rho_DSS23(x_a, max(0, Lam - 1), mu_a)
        assert err_act <= arb_upper_float(bnd_eo_a)
        _, _, eo_s = arb_enclosure(bnd_eo_a, 6)
        _, _, dss_s = arb_enclosure(bnd_dss_a, 6)
        ratio_act = float((bnd_eo_a / flint.arb(err_act)).mid())
        ratio_dss = float((bnd_dss_a / bnd_eo_a).mid())
        exact_checks.append((N, Lam, x, mg, err_act, eo_s, dss_s, ratio_act, ratio_dss))
        print(f"  N={N} Lam={Lam} x={x:.0f} m/g={mg}: act={err_act:.4e} <= Thm4={eo_s} ({ratio_act:.1f}x) | DSS23_est(loop={max(0,Lam-1)})={dss_s} ({ratio_dss:.2f}x, distinct trunc./order)")

    # Directly verify Theorem 4(b) exact split V_2^{eo,split} operator error AND t3 commutator sum on N=4, 6
    for (Ns, Lams, xs, mgs, tts_n, tts_d, ss) in [(4, 2, 2.0, 0.5, 1, 5, 10), (6, 2, 2.0, 0.5, 1, 10, 10)]:
        sts = lsh_basis(Ns, Lams)
        _, hEs, hMs, h1s, h2s = build_lsh_terms_chain(Ns, Lams, 0, 0, Ns // 2, Ns // 2)
        HEs = sum(hEs); HMs = sum(hMs)
        mus = 2.0 * mgs * math.sqrt(xs)
        Ae1 = xs * sum(h1s[r] for r in range(0, Ns - 1, 2))
        Ae2 = xs * sum(h2s[r] for r in range(0, Ns - 1, 2))
        Ao1 = xs * sum(h1s[r] for r in range(1, Ns - 1, 2))
        Ao2 = xs * sum(h2s[r] for r in range(1, Ns - 1, 2))
        H0s = HEs + mus * HMs
        dt = (tts_n / tts_d) / ss
        U0 = expm(-1j * 0.5 * dt * H0s)
        Ue1 = expm(-1j * 0.5 * dt * Ae1)
        Ue2 = expm(-1j * 0.5 * dt * Ae2)
        Uo1 = expm(-1j * 0.5 * dt * Ao1)
        Uo2 = expm(-1j * dt * Ao2)
        Vsp = np.linalg.matrix_power(U0 @ Ue1 @ Ue2 @ Uo1 @ Uo2 @ Uo1 @ Ue2 @ Ue1 @ U0, ss)
        Uex = expm(-1j * (H0s + Ae1 + Ae2 + Ao1 + Ao2) * (tts_n / tts_d))
        err_sp = float(np.linalg.norm(Vsp - Uex, 2))
        xa = flint.arb(int(xs))
        mua = flint.arb(2) * arb_from_frac(round(mgs * 10), 10) * xa.sqrt()
        tta = arb_from_frac(tts_n, tts_d)
        bnd_sp_a = (tta ** 3 / flint.arb(ss * ss)) * rho_eo_split_total(Ns, xa, Lams, mua)
        # Also verify exact split x^3 commutator sum <= t3 formula
        Ae1_1 = sum(h1s[r] for r in range(0, Ns - 1, 2))
        Ae2_1 = sum(h2s[r] for r in range(0, Ns - 1, 2))
        Ao1_1 = sum(h1s[r] for r in range(1, Ns - 1, 2))
        Ao2_1 = sum(h2s[r] for r in range(1, Ns - 1, 2))
        t3_exact = (
            np.linalg.norm(comm(Ae1_1, comm(Ae1_1, Ae2_1 + Ao1_1 + Ao2_1)), 2) / 24.0
            + np.linalg.norm(comm(Ae2_1 + Ao1_1 + Ao2_1, comm(Ae2_1 + Ao1_1 + Ao2_1, Ae1_1)), 2) / 12.0
            + np.linalg.norm(comm(Ae2_1, comm(Ae2_1, Ao1_1 + Ao2_1)), 2) / 24.0
            + np.linalg.norm(comm(Ao1_1 + Ao2_1, comm(Ao1_1 + Ao2_1, Ae2_1)), 2) / 12.0
            + np.linalg.norm(comm(Ao1_1, comm(Ao1_1, Ao2_1)), 2) / 24.0
            + np.linalg.norm(comm(Ao2_1, comm(Ao2_1, Ao1_1)), 2) / 12.0
        )
        s2f = math.sqrt(2.0)
        Me = Ns // 2; Mo = Ns // 2 - 1
        t3_only = (
            Me * ((16 + 12 * s2f) / 24 + (48 + 28 * s2f) / 12)
            + Me * ((16 + 8 * s2f) / 24 + (16 + 16 * s2f) / 12)
            + Mo * (4 * s2f / 24 + 4 * s2f / 12)
        )
        assert t3_exact <= t3_only + 1e-12, f"t3_split violation: {t3_exact} > {t3_only}"
        assert err_sp <= arb_upper_float(bnd_sp_a), f"Thm4b violation: {err_sp} > {bnd_sp_a}"
        _, _, sp_s = arb_enclosure(bnd_sp_a, 6)
        print(f"  Split N={Ns} Lam={Lams} x={xs:.0f} m/g={mgs}: act={err_sp:.4e} <= Thm4b={sp_s} | t3_exact={t3_exact:.4f} <= {t3_only:.4f}")

    # Certified comparison table across continuum-ward regimes (N_L_max = Lam_nl + 1 = Lam)
    comp_table = []
    for (x, Lam_nl, mg) in [(1, 3, 1.0), (4, 5, 0.5), (16, 5, 0.2), (16, 5, 2.0), (64, 7, 0.5), (100, 9, 0.5)]:
        Lam = Lam_nl + 1
        x_a = flint.arb(x)
        mu_a = flint.arb(2) * arb_from_frac(round(mg * 10), 10) * x_a.sqrt()
        # Per-site asymptotic comparison (N -> infinity)
        rd = rho_DSS23(x_a, Lam_nl, mu_a)
        # Asymptotic per-site Theorem 4(a) and 4(b) (upper bound on total/N for all even N)
        dE_s = (flint.arb(Lam) + flint.arb(1)) / flint.arb(2) + flint.arb(2) * mu_a
        re_un = (x_a / flint.arb(12)) * (dE_s ** 2) + (flint.arb(Lam) / flint.arb(2) + flint.arb(2) / flint.arb(3) + flint.arb(4) * mu_a / flint.arb(3)) * (x_a ** 2) + flint.arb(2) * (x_a ** 3)
        s2 = flint.arb(2).sqrt()
        re_sp = (x_a / flint.arb(12)) * (dE_s ** 2) + (flint.arb(Lam) / flint.arb(2) + flint.arb(2) / flint.arb(3) + flint.arb(4) * mu_a / flint.arb(3)) * (x_a ** 2) + ((flint.arb(16) + flint.arb(12) * s2) / flint.arb(48) + (flint.arb(48) + flint.arb(28) * s2) / flint.arb(24) + (flint.arb(16) + flint.arb(8) * s2) / flint.arb(48) + (flint.arb(16) + flint.arb(16) * s2) / flint.arb(24) + flint.arb(4) * s2 / flint.arb(48) + flint.arb(4) * s2 / flint.arb(24)) * (x_a ** 3)
        # Double-check re_sp matches rho_eo_split_total(N)/N as N->inf
        lim_sp = rho_eo_split_total(100000, x_a, Lam, mu_a) / flint.arb(100000)
        assert abs(float((re_sp - lim_sp).mid())) < 1e-3 * float(re_sp.mid())
        assert re_un.upper() < re_sp.lower() < rd.lower()
        r_un = float((rd / re_un).mid())
        r_sp = float((rd / re_sp).mid())
        _, _, rd_s = arb_enclosure(rd, 7)
        _, _, run_s = arb_enclosure(re_un, 7)
        _, _, rsp_s = arb_enclosure(re_sp, 7)
        comp_table.append((x, Lam, mg, rd_s, run_s, rsp_s, r_un, r_sp))
        print(f"  x={x:3d} Lam={Lam:2d} m/g={mg}: DSS23_est={rd_s} | Thm4a={run_s} ({r_un:.2f}x est.) | Thm4b={rsp_s} ({r_sp:.2f}x est.)")

    # Certified crossover check: DSS23(x, Lam-1, mu) > Thm4a(x, Lam, mu) > 0 and > Thm4b for all x >= 0.01, Lam >= 1, mu >= 0
    s2 = flint.arb(2).sqrt()
    x_min = arb_from_frac(1, 100)
    b_mu_min = flint.arb(7) * x_min + (s2 - flint.arb(1)) / flint.arb(6) + (s2 - flint.arb(2)) / flint.arb(12)
    b_L_min = arb_from_frac(3, 2) * x_min + (s2 - flint.arb(2)) / flint.arb(48)
    assert b_mu_min.lower() > 0 and b_L_min.lower() > 0
    c_x3_b = (
        (flint.arb(16) + flint.arb(12) * s2) / flint.arb(48)
        + (flint.arb(48) + flint.arb(28) * s2) / flint.arb(24)
        + (flint.arb(16) + flint.arb(8) * s2) / flint.arb(48)
        + (flint.arb(16) + flint.arb(16) * s2) / flint.arb(24)
        + flint.arb(4) * s2 / flint.arb(48)
        + flint.arb(4) * s2 / flint.arb(24)
    )
    for tag, cx3 in (("Thm4a", flint.arb(2)), ("Thm4b", c_x3_b)):
        A_d = flint.arb(47) * s2 / flint.arb(3) - cx3
        B_d = arb_from_frac(3, 2) + arb_from_frac(1, 3)
        C_d = (s2 - flint.arb(1)) / flint.arb(48) + (s2 - flint.arb(2)) / flint.arb(48) + (s2 - flint.arb(4)) / flint.arb(192)
        val_min = A_d * x_min * x_min + B_d * x_min + C_d
        assert val_min.lower() > 0
        _, _, vm_s = arb_enclosure(val_min, 6)
        print(f"  Crossover {tag} (x=0.01, Lam=1, mu=0): (DSS-Thm4)/x = {vm_s} > 0")
    # Also confirm tiny-x exception at Lam=1, mu=0, x=1e-3
    x_tiny = arb_from_frac(1, 1000)
    rd_tiny = rho_DSS23(x_tiny, 0, flint.arb(0))
    re_tiny = (x_tiny / flint.arb(12)) + (flint.arb(1) / flint.arb(2) + flint.arb(2) / flint.arb(3)) * (x_tiny ** 2) + flint.arb(2) * (x_tiny ** 3)
    assert rd_tiny.upper() < re_tiny.lower()
    print(f"  Tiny-x note (Lam=1, mu=0, x=1e-3): DSS23(0)={arb_enclosure(rd_tiny, 5)[2]} < Thm4a={arb_enclosure(re_tiny, 5)[2]}")

    # Joint (Lambda, s) error budget (eps_trunc <= eps/2, eps_trot <= eps/2)
    joint_table = []
    for (N, x, mg, gt, eps_pow) in [
        (10, 4, 0.5, 1.0, 2),
        (10, 4, 0.5, 1.0, 3),
        (60, 100, 1.0, 0.75, 2),
        (128, 16, 0.2, 8.0, 2),
    ]:
        x_a = flint.arb(x)
        mu_a = flint.arb(2) * arb_from_frac(round(mg * 10), 10) * x_a.sqrt()
        tt_a = arb_from_frac(round(gt * 100), 100) / (flint.arb(2) * x_a.sqrt())
        half_eps = (flint.arb(10) ** (-eps_pow)) / flint.arb(2)
        lam = 1
        while arb_duhamel_trunc_bound(N, lam, 0, x_a, tt_a).upper() > half_eps.lower():
            lam += 1
        s_un = int(math.ceil(arb_upper_float(((tt_a ** 3) * rho_eo_total(N, x_a, lam, mu_a) / half_eps).sqrt())))
        s_sp = int(math.ceil(arb_upper_float(((tt_a ** 3) * rho_eo_split_total(N, x_a, lam, mu_a) / half_eps).sqrt())))
        s_dss = int(math.ceil(arb_upper_float(((tt_a ** 3) * flint.arb(N) * rho_DSS23(x_a, max(0, lam - 1), mu_a) / half_eps).sqrt())))
        assert s_un <= s_sp <= s_dss
        ceil_N = N // 2
        extra = ""
        if lam > ceil_N:
            full_eps = flint.arb(10) ** (-eps_pow)
            s_un_c = int(math.ceil(arb_upper_float(((tt_a ** 3) * rho_eo_total(N, x_a, ceil_N, mu_a) / full_eps).sqrt())))
            s_sp_c = int(math.ceil(arb_upper_float(((tt_a ** 3) * rho_eo_split_total(N, x_a, ceil_N, mu_a) / full_eps).sqrt())))
            extra = f" | ceil N/2={ceil_N}: s_un={s_un_c}, s_sp={s_sp_c}"
        joint_table.append((N, x, mg, gt, f"1e-{eps_pow}", lam, s_un, s_sp, s_dss))
        print(f"  Joint(N={N:3d}, x={x:3d}, m/g={mg}, gt={gt:4.2f}, eps=1e-{eps_pow}): rawLam={lam:3d}, s_un={s_un:6d}, s_sp={s_sp:6d}, s_DSS_est={s_dss:6d} (ratio={s_dss/s_un:.2f}x est.){extra}")

    return {"exact_checks": exact_checks, "comp_table": comp_table, "joint_table": joint_table, "loop_link_counts": loop_link_counts}


# ---------------------------------------------------------------------------
# Check 6: arXiv:2602.18080 weak-coupling audit + N=6,8 benchmarks
# ---------------------------------------------------------------------------

def check_2602_and_benchmarks() -> dict:
    print("\n=== CHECK 6: arXiv:2602.18080 AUDIT & N=6,8 SU(2) LSH BENCHMARKS ===")
    # 6a-0. Exact worst-case linear-tilt sum max sum_{r=0}^{N-2} Q_<(r) = N^2/4 -> ((l_i+1)/2)*(N^2/4) = (l_i+1)*N^2/8
    for N_t in (4, 6):
        l0_t = 16
        st_t = lsh_basis(N_t, l0_t + N_t // 2, l0=l0_t)
        q_sums = []
        for s_t in st_t:
            ql = 0
            tot_q = 0
            for r_t in range(N_t - 1):
                ql += s_t[r_t][2] - s_t[r_t][1]
                tot_q += ql
            q_sums.append(tot_q)
        assert max(q_sums) == (N_t * N_t) // 4 and min(q_sums) == -(N_t * N_t) // 4
    print("  Worst-case linear-tilt verified (l_i=16, Q=N, q=0): max |sum Q_<| = N^2/4 (N=4: 4, N=6: 9), tilt = Theta((l_i+1)N^2)")

    def _eval_2602_case(N_c: int, x_c: float, mg_c: float, l0_c: int, tau_c: float, scv_even_empty: bool = False) -> tuple[float, float, float, float, float, float]:
        mu_c = 2.0 * mg_c * math.sqrt(x_c)
        Lam_c = l0_c + N_c // 2
        st_c = lsh_basis(N_c, Lam_c, l0=l0_c)
        idx_c = {s_i: i_s for i_s, s_i in enumerate(st_c)}
        d_c = len(st_c)
        HE_ex = np.zeros(d_c)
        HE_lit = np.zeros(d_c)
        HM_c = np.zeros(d_c)
        HI_ex = np.zeros((d_c, d_c))
        HI_app = np.zeros((d_c, d_c))
        nf_diag = np.zeros(d_c)
        h0_c = 0.5 * l0_c * (0.5 * l0_c + 1.0)
        for i_s, s_i in enumerate(st_c):
            ee = 0.0
            el = 0.0
            for r_s in range(N_c - 1):
                nl, ni, no = s_i[r_s]
                NL = nl + no * (1 - ni)
                ee += 0.5 * NL * (0.5 * NL + 1.0) - h0_c
                if ni == 0 and no == 1:
                    el += 0.5 * l0_c + 0.75
            HE_ex[i_s] = ee
            HE_lit[i_s] = el
            sgn_off = 0 if scv_even_empty else 1
            HM_c[i_s] = sum(mu_c * ((-1) ** (r_s + sgn_off)) * (s_i[r_s][1] + s_i[r_s][2]) for r_s in range(N_c))
            if scv_even_empty:
                nf_diag[i_s] = sum((s_i[r_s][1] + s_i[r_s][2]) if r_s % 2 == 0 else (2 - s_i[r_s][1] - s_i[r_s][2]) for r_s in range(N_c))
            else:
                nf_diag[i_s] = sum((2 - s_i[r_s][1] - s_i[r_s][2]) if r_s % 2 == 0 else (s_i[r_s][1] + s_i[r_s][2]) for r_s in range(N_c))
            for r_s in range(N_c - 1):
                nl1, ni1, no1 = s_i[r_s]
                nl2, ni2, no2 = s_i[r_s + 1]
                NL1_in = nl1 + no1 * (1 - ni1)
                NR2_in = nl2 + ni2 * (1 - no2)
                pref_r = 1.0 / math.sqrt(NR2_in + 1.0)
                for which in ("1", "2"):
                    f2 = [ni1, no1, ni2, no2]
                    if which == "1":
                        if f2[3] != 1:
                            continue
                        fac2 = math.sqrt(nl2 + 1 + ni2)
                        nl2p = nl2 + (1 - ni2)
                        sg2 = -1 if (sum(f2[:3]) % 2) else 1
                        f2[3] = 0
                        if f2[1] != 0:
                            continue
                        fac1 = math.sqrt(nl1 + 2 - ni1)
                        nl1p = nl1 + ni1
                        sg1 = -1 if (sum(f2[:1]) % 2) else 1
                        f2[1] = 1
                    else:
                        if f2[2] != 1:
                            continue
                        fac2 = math.sqrt(nl2 + 2 * (1 - no2))
                        nl2p = nl2 - no2
                        if nl2p < 0:
                            continue
                        sg2 = -1 if (sum(f2[:2]) % 2) else 1
                        f2[2] = 0
                        if f2[0] != 0:
                            continue
                        fac1 = math.sqrt(nl1 + 2 * no1)
                        nl1p = nl1 - (1 - no1)
                        if nl1p < 0:
                            continue
                        sg1 = -1 if (sum(f2[:0]) % 2) else 1
                        f2[0] = 1
                    ni1p, no1p, ni2p, no2p = f2
                    NL1_out = nl1p + no1p * (1 - ni1p)
                    pref_l = 1.0 / math.sqrt(NL1_out + 1.0)
                    nst = list(s_i)
                    nst[r_s] = (nl1p, ni1p, no1p)
                    nst[r_s + 1] = (nl2p, ni2p, no2p)
                    j_s = idx_c.get(tuple(nst))
                    if j_s is not None:
                        v = x_c * pref_l * fac1 * sg1 * sg2 * fac2 * pref_r
                        va = x_c * sg1 * sg2
                        HI_ex[j_s, i_s] += v
                        HI_ex[i_s, j_s] += v
                        HI_app[j_s, i_s] += va
                        HI_app[i_s, j_s] += va
        dE = HE_ex - HE_lit
        dE_std = float((dE - dE.mean()).std())
        hi_err = float(np.linalg.norm(HI_ex - HI_app, 2) / x_c)
        if scv_even_empty:
            scv_c = tuple(((l0_c, 0, 0) if r_s % 2 == 0 else (l0_c, 1, 1)) for r_s in range(N_c))
        else:
            scv_c = tuple(((l0_c, 1, 1) if r_s % 2 == 0 else (l0_c, 0, 0)) for r_s in range(N_c))
        p0_c = np.zeros(d_c, dtype=np.complex128)
        p0_c[idx_c[scv_c]] = 1.0
        p_ex = expm(-1j * (np.diag(HE_ex + HM_c) + HI_ex) * tau_c) @ p0_c
        p_ap = expm(-1j * (np.diag(HE_lit + HM_c) + HI_app) * tau_c) @ p0_c
        p_hi = expm(-1j * (np.diag(HE_ex + HM_c) + HI_app) * tau_c) @ p0_c
        inf_full = 1.0 - abs(complex(np.vdot(p_ex, p_ap)))
        inf_hi = 1.0 - abs(complex(np.vdot(p_ex, p_hi)))
        dnf = abs(float((np.abs(p_ex) ** 2) @ nf_diag) - float((np.abs(p_ap) ** 2) @ nf_diag))
        return hi_err, dE_std, inf_full, inf_hi, dnf, float(1.0 - abs(complex(np.vdot(p_ex, p_ap))) ** 2)

    # 6a. Fixed-x=16, growing-l_i weak-coupling approximation audit (N=6, x=16, m/g=0.5, gt=1.0)
    N = 6
    x = 16.0
    tt = 1.0 / (2.0 * math.sqrt(x))
    audit_2602 = []
    for l0 in (1, 2, 4, 8, 16):
        hi_err, dE_std, inf_full, inf_hi, _, inf_1mF = _eval_2602_case(N, x, 0.5, l0, tt, scv_even_empty=False)
        audit_2602.append((l0, hi_err, dE_std, inf_full, inf_hi))
        print(f"  2602 fixed-x=16 l_i={l0:2d}: ||dH_I||/x={hi_err:.5f}, std(dH_E)={dE_std:.4f}, root_inf_full={inf_full:.5e}, root_inf_HIonly={inf_hi:.5e}")
        if l0 == 16:
            st = lsh_basis(N, l0 + N // 2, l0=l0)
            d = len(st)
            h0 = 0.5 * l0 * (0.5 * l0 + 1.0)
            HE_ex = np.array([sum(0.5 * (s_s[r_s][0] + s_s[r_s][2] * (1 - s_s[r_s][1])) * (0.5 * (s_s[r_s][0] + s_s[r_s][2] * (1 - s_s[r_s][1])) + 1.0) - h0 for r_s in range(N - 1)) for s_s in st])
            HE_m1 = np.array([sum((0.5 * l0 + 0.75) for r_s in range(N) if s_s[r_s][1] == 0 and s_s[r_s][2] == 1) for s_s in st])
            HE_loc = np.array([sum(0.5 * (l0 + s_s[r_s][2] - s_s[r_s][1]) * (0.5 * (l0 + s_s[r_s][2] - s_s[r_s][1]) + 1.0) - h0 for r_s in range(N - 1)) for s_s in st])
            s_m1 = float(((HE_ex - HE_m1) - (HE_ex - HE_m1).mean()).std())
            s_loc = float(((HE_ex - HE_loc) - (HE_ex - HE_loc).mean()).std())
            print(f"  2602 l_i=16 variants: std(r=0..N-1)={s_m1:.4f}, std(incl (1,0))={s_loc:.4f}, 1-F_full={inf_1mF:.5e}")
    # Verify monotonic decrease of HI error and monotonic growth of dE_std for l_i >= 2
    assert all(audit_2602[i][1] > audit_2602[i + 1][1] for i in range(4))
    assert all(audit_2602[i][2] < audit_2602[i + 1][2] for i in range(4))
    assert all(audit_2602[i][4] > audit_2602[i + 1][4] for i in range(4))
    assert audit_2602[4][3] > audit_2602[1][3]

    # 6a-2. arXiv:2602.18080 Fig. 5 regime (N=6, x=100, m/g=1.0, l_i=12, tau <= 0.0285, gt <= 0.57)
    fig5_max_dnf = 0.0
    fig5_inf_end = 0.0
    for step_f in (7, 13, 19):
        tau_f = 0.0015 * step_f
        _, dE_f, inf_f, hi_f, dnf_f, _ = _eval_2602_case(6, 100.0, 1.0, 12, tau_f, scv_even_empty=True)
        fig5_max_dnf = max(fig5_max_dnf, dnf_f)
        if step_f == 19:
            fig5_inf_end = inf_f
        print(f"  2602 Fig.5 (x=100, m/g=1, l_i=12, tau={tau_f:.4f}, gt={20*tau_f:.2f}): root_inf_full={inf_f:.5e}, HIonly={hi_f:.5e}, |dnf|={dnf_f:.4f}")
    assert fig5_max_dnf < 0.02

    # 6a-3. Joint coupling/background scaling x = l_i^2 (p'=0 in arXiv:2009.13969 Eqs. (82)-(84)) at fixed N=6, m/g=0.5, gt=1.0
    for l0_j in (2, 4, 8, 16):
        x_j = float(l0_j * l0_j)
        tau_j = 1.0 / (2.0 * math.sqrt(x_j))
        _, dE_j, inf_j, hi_j, dnf_j, _ = _eval_2602_case(6, x_j, 0.5, l0_j, tau_j, scv_even_empty=False)
        print(f"  2009.13969 joint x=l_i^2 (l_i={l0_j:2d}, x={x_j:5.1f}, gt=1.0): std(dH_E)*tau={dE_j*tau_j:.4f}, root_inf_full={inf_j:.5e}, HIonly={hi_j:.5e}, |dnf|={dnf_j:.4f}")

    # 6b. Exact N=6,8 vacuum mid-link flux vs x (fixed N, m/g=0.5)
    vac_rows = []
    for Nv in (6, 8):
        _, _, HE_d, HM_d, HIe, HIo, NL = build_lsh_sparse(Nv, Nv // 2)
        mid = (Nv - 2) // 2
        e2_mid = 0.5 * NL[mid] * (0.5 * NL[mid] + 1.0)
        for xv in (1, 4, 16, 64, 256):
            muv = 2.0 * 0.5 * math.sqrt(xv)
            H = diags(HE_d + muv * HM_d) + float(xv) * (HIe + HIo)
            _, vec = eigsh(H, k=1, which="SA")
            pv = np.abs(vec[:, 0]) ** 2
            avg = float(pv @ e2_mid)
            vac_rows.append((Nv, xv, avg))
            print(f"  Vac N={Nv} mid={mid} x={xv:3d}: <E^2_mid>={avg:.6f}")

    # 6c. Exact N=8 string-breaking quench (bare length-3 string on SCV, x=4, m/g=0.5)
    st8, idx8, HE8, HM8, HIe8, HIo8, NL8 = build_lsh_sparse(8, 4)
    str8 = ((0, 1, 1), (0, 0, 0), (0, 0, 1), (1, 0, 0), (1, 1, 1), (0, 1, 0), (0, 1, 1), (0, 0, 0))
    p0 = np.zeros(len(st8), dtype=np.complex128)
    p0[idx8[str8]] = 1.0
    H8 = diags(HE8 + 2.0 * HM8) + 4.0 * (HIe8 + HIo8)
    quench_rows = []
    for gt in (0.0, 0.5, 1.0, 2.0, 4.0):
        ttq = gt / 4.0
        psi = p0 if gt == 0.0 else expm_multiply(-1j * H8 * ttq, p0)
        p = np.abs(psi) ** 2
        prof = [float(p @ (0.5 * NL8[r] * (0.5 * NL8[r] + 1.0))) for r in range(7)]
        p_gt1 = max(float(p[NL8[r] > 1].sum()) for r in range(7))
        p_gt2 = max(float(p[NL8[r] > 2].sum()) for r in range(7))
        p_gt3 = max(float(p[NL8[r] > 3].sum()) for r in range(7))
        quench_rows.append((gt, prof, p_gt1, p_gt2, p_gt3))
        print(f"  Quench gt={gt:.1f}: E^2_mid={prof[3]:.5f}, max P(NL>1,2,3)=({p_gt1:.3e},{p_gt2:.3e},{p_gt3:.3e})")
    assert quench_rows[0][1][3] == 0.75
    assert quench_rows[3][1][3] < 0.75  # Flux screening in center by gt=2.0

    return {
        "audit_2602": audit_2602,
        "fig5_inf_end": fig5_inf_end,
        "fig5_max_dnf": fig5_max_dnf,
        "vac_rows": vac_rows,
        "quench_rows": quench_rows,
    }


def main() -> int:
    r1 = check_toy_audit()
    r2 = check_theorem1()
    r3 = check_theorem2()
    r4 = check_theorem3()
    r5 = check_theorem4()
    r6 = check_2602_and_benchmarks()

    summary = {
        "problem": "PC-006251",
        "claim_type": "partial_result",
        "status": "PASS",
        "toy_rows_audited": r1["total_rows"],
        "toy_ed_rows_checked": r1["total_rows"],
        "toy_semi_infinite_labels": r1["semi_inf_labels"],
        "toy_finite_bound_states": r1["finite_bound_states"],
        "toy_exact_semi_bs_fraction": r1["exact_semi_bs_fraction"],
        "toy_exact_finite_bs_fraction": r1["exact_fin_bs_fraction"],
        "toy_max_sep_diff_full": round(r1["max_sep_diff_full"], 7),
        "n10_q10_q0_dim": exact_dim_weyl(5),
        "ks2_max_eig_diff": round(r2["ks2_diff"], 16),
        "ks4_max_eig_diff": round(r2["ks4_diff"], 16),
        "swap_counterex_norm": round(r2["swap_counterex_norm"], 6),
        "thm2_cases_passed": r3["checked_cases"],
        "thm3_cases_passed": r4["checked_cases"],
        "bessel_c_star": round(r4["bessel_c_star"], 6),
        "thm4_exact_cases_passed": len(r5["exact_checks"]),
        "n4_loop0_dim": r5["loop_link_counts"][(4, 0)][0],
        "n4_link1_dim": r5["loop_link_counts"][(4, 0)][1],
        "thm4_est_ratio_vs_dss23_x100": round(r5["comp_table"][-1][6], 4),
        "thm4_split_est_ratio_vs_dss23_x100": round(r5["comp_table"][-1][7], 4),
        "audit_2602_root_inf_full_l16": round(r6["audit_2602"][-1][3], 6),
        "audit_2602_root_inf_HIonly_l16": round(r6["audit_2602"][-1][4], 6),
        "audit_2602_fig5_root_inf_full": round(r6["fig5_inf_end"], 6),
        "audit_2602_fig5_max_abs_dnf": round(r6["fig5_max_dnf"], 6),
    }
    print("\nSUMMARY_JSON " + json.dumps(summary, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
