# PC-006251 Partial Result: Certified Truncation, Lieb–Robinson Volume, and Even–Odd Trotter Bounds for (1+1)D SU(2) LSH Real-Time Evolution

- **Problem:** `PC-006251` — *Continuum real-time string breaking in quantum simulations of 1+1 dimensional SU(2)*
- **Claim type:** `partial_result`
- **Status:** Verified (`sh verify.sh` exits `0`, byte-identical to `check_output.txt`, `SUMMARY_JSON "status": "PASS"`)

## Summary of Contributions

1. **Theorem 1 — Exact LSH physical-sector dimensions & truncation-uniform bond algebra:** Proves closed-form untruncated ($d_{2n} = \frac{1}{n+1}\binom{2n}{n}\binom{2n+1}{n}$) and link-flux-truncated ($N_L(r) \le \Lambda$, Chebyshev/$\mathrm{SU}(2)_\Lambda$) dimensions, exact operator norms $\|\hat h_{I,\Lambda}(r)\|_{\rm op} \le 2x$ (via the corrected partial-transpose hopping lemma requiring $\|\hat M\|_{\rm op}, \|\hat M^{T_c}\|_{\rm op} \le 1$, satisfied by projected $\mathrm{SU}(2)$ link matrices $\hat V_r$ and distinct-link products $\hat V_r\hat V_{r+1}$; equality for all $\Lambda \ge 1$, sharpening the $4\times$ looser entrywise bound $8x$ in Tong et al. 2022), strict $\Delta N_L(r) = \pm 1$, complete split-bond commutators $\|[\hat h^{(1)}_\Lambda, \hat h^{(2)}_\Lambda]\| \le 2$ (including $s_3$ at $p=0$), $\|[\hat h^{(j)}_\Lambda(r), \hat h^{(k)}_\Lambda(r+1)]\| \le \sqrt{2}$ ($j=k$) or $1$ ($j\neq k$, including $L_0=0, (n_l,n_i,n_o)=(0,1,0)$ and Case-2 cancellation), and truncation-uniform mass/electric nested-commutator bounds. Cross-checked against explicit Kogut–Susskind $\mathrm{SU}(2)$ Clebsch–Gordan projection on $N=2$ ($2.220\times 10^{-15}$) and $N=4$ ($9.243\times 10^{-15}$).
2. **Theorem 2 — Exponential-moment / Bessel-tail electric-flux truncation bound:** Proves $\mathbb P_{M,\tilde t}(\hat N_L(r)\ge \Lambda+1) \le \Phi(\Lambda+1-\Lambda_{0,r}, 2x\tilde t) \le \bigl(\frac{ex\tilde t}{\Lambda+1-\Lambda_{0,r}}\bigr)^{2(\Lambda+1-\Lambda_{0,r})}$ uniformly in volume $N$, mass $\mu$, and any $M > \Lambda$, plus a certified Duhamel Hamiltonian-truncation error bound. Reduces the certified $\Lambda_{\min}$ by $2.00\times$–$3.14\times$ over the $4\times$-norm baseline in tested regimes (e.g., $\Lambda_{\min}=50$ vs. $157$ at $N=128, x=16, gt=8.0, \epsilon=10^{-3}$).
3. **Theorem 3 — 1D interaction-picture Lieb–Robinson boundary bound:** Proves a boundary/volume error bound $\le 8x\tilde t\|\hat O_{r_0}\|_{\rm op}I_\ell(8x\tilde t)$ whose prefactor is strictly independent of $\Lambda$ and $m/g$ (with any cutoff dependence entering solely through $\|\hat O_{r_0}\|_{\rm op}$, e.g. $\|\hat h_{E,\Lambda}(r_0)\|_{\rm op} = \Lambda(\Lambda+2)/4$). Using the joint large-order/large-argument Debye asymptotic of $I_\ell(z)$ (DLMF 10.41.3, 10.41.7) and the global Chernoff/concavity bound $I_\ell(z)\le e^{z F(\ell/z)}$, the true continuum buffer threshold is $c_* = 4\alpha_* \in [6.03551824, 6.03551825]$ (where $\beta_*=\operatorname{arsinh}\alpha_*$ solves $\beta_*\tanh\beta_*=1$), with sufficient margin $\ell \ge \lceil \alpha_* z + \beta_*^{-1}\ln(z\|\hat O_{r_0}\|_{\rm op}/\epsilon)\rceil$.
4. **Theorem 4 — Even–odd second-order Suzuki–Trotter bounds & joint $(\Lambda, s)$ error budget:** Proves explicit bounds for both unsplit ($V_2^{\rm eo}$) and SVD-split ($V_2^{\rm eo,split}$) formulas on the link-cutoff Hamiltonian $\hat{\tilde H}_\Lambda$ (within $3.9\times$–$6.5\times$ of exact matrix-exponential errors on $N=4,6$). Because DSS23 (`arXiv:2212.14030`) uses a **distinct truncation** (loop cutoff $n_l\le\Lambda_{\rm nl}$ vs. link cutoff $N_L\le\Lambda$; e.g., at $N=4, Q=4, q=0$, `loop(0)=13` vs. `link(1)=19`) and a **distinct product-formula ordering** (sequential $V_2^{\rm DSS}$ vs. even–odd $V_2^{\rm eo}$ / $V_2^{\rm eo,split}$), comparisons against DSS23's published $\rho^{\rm LSH}$ are explicitly labeled as **indicative cross-truncation, cross-algorithm estimates** (`10.57×` unsplit and `3.29×` SVD-split at $x=100, \Lambda=10, m/g=0.5$; `s_DSS_est=3914` vs. certified `s_un=1202, s_sp=2139` at $N=60, x=100, m/g=1.0, gt=0.75, \epsilon=10^{-2}$). Algebraically, $\rho_\infty^{\rm eo}$ beats all 10 monomials of $\rho^{\rm LSH}(x,\Lambda,\mu)$ and the 7 leading monomials of $\rho^{\rm LSH}(x,\Lambda-1,\mu)$ (pointwise for $x\ge 0.01, \Lambda\ge 1, \mu\ge 0$, and all $x>0$ for $\Lambda\ge 3$).
5. **Audit of `arXiv:2602.18080` weak-coupling approximation:** Shows that while $\hat H_I \to \hat H_I^{(\rm approx)}$ converges as $\mathcal O(1/l_i)$ (root infidelity $1-\sqrt{F}$: $8.247\times 10^{-2}\to 1.522\times 10^{-3}$ for $l_i=1\to 16$ at $N=6, x=16, m/g=0.5, gt=1.0$), dropping the nonlocal shift $q(r)$ (and local $(1,0)$ term $-(l_i/2+1/4)$) in $\hat H_E^{(\rm approx)}$ omits a $\Theta(l_i N)$ confining tilt, causing $\operatorname{std}(\Delta \hat H_E)$ to diverge ($2.8374 \to 26.1059$; variants $28.0892$ and $24.0503$) and full-evolution root infidelity $1-\sqrt{F}$ to reach $0.963085$ ($1-F = 0.998637$) at $l_i=16$.
6. **Forensic audit of exploratory PC-6251 bundle (`audited_data.json.gz`, 8,192 rows):** Identifies the exploratory calculation as a 1D single-particle Fano–Anderson (Friedrichs–Lee) toy chain (zero $\mathrm{SU}(2)$ gauge theory, zero continuum limit, zero hardware), verifies exact bound-state threshold $|g|>2-k^2$ (exact fraction $[0.09961666666, 0.09961666667]$ vs. $817/8192 = 9.9731\%$), exact Strang $1/3$ error ratio (max $0.33860$), unmonitored `separation` error up to $2.832\times 10^{-2}$, and edge population $\le 2.287\times 10^{-23}$ (certified $\Phi(95,61.44) \in [1.58392\times 10^{-20}, 1.58393\times 10^{-20}]$).

## Key Verified Results Table

| Benchmark | Metric | Certified / Verified Value | Comparison |
|---|---|---:|---:|
| $N=4$ KS $\leftrightarrow$ LSH CG | max eig diff ($d=20$) | $9.243\times 10^{-15}$ | exact match |
| Thm. 2 ($\Lambda_{\min}$, $N=128, x=16, gt=8, \epsilon=10^{-3}$) | cutoff $2j_{\max}$ | $50$ | $157$ ($4\times$-norm) |
| Thm. 3 ($gL_{\rm buf}$, $gt=8, ga=0.10, \epsilon=10^{-3}$, $\|\hat O\|=1$) | $\ell_{\min}$ / $gL_{\rm buf}$ ($\ell_{\rm suf}$) | $490$ / $49.000$ ($494$) | $c_* \approx 6.03552$; $\Lambda{=}104$: $497$ ($501$) |
| Thm. 4(a) ($x=100, \Lambda=10, m/g=0.5$) | $\rho_\infty^{\rm eo}$ | $[2.195418\text{e+}6,\, 2.195419\text{e+}6]$ | $10.57\times$ est. vs. DSS23$^\dagger$ |
| Thm. 4(b) ($x=100, \Lambda=10, m/g=0.5$) | $\rho_\infty^{\rm eo,split}$ | $[7.064285\text{e+}6,\, 7.064286\text{e+}6]$ | $3.29\times$ est. vs. DSS23$^\dagger$ |
| Joint budget ($N=60, x=100, m/g=1.0, gt=0.75, \epsilon=10^{-2}$) | $(\Lambda, s_{\rm un}, s_{\rm sp})$ | $(17, 1202, 2139)$ | $s_{\rm DSS,est} = 3914^\dagger$ |
| `2602.18080` audit ($N=6, l_i=16, x=16, gt=1$) | root infid. $1-\sqrt{F}$ (full / $\hat H_I$-only) | $0.963085$ / $0.001522$ | $1-F=0.998637$ |
| Toy bundle (`8,192` rows) | bound-state count | $817 / 8192$ ($9.9731\%$) | $[0.09961666666, 0.09961666667]$ |

$^\dagger$ Cross-truncation, cross-algorithm estimates comparing Theorem 4 bounds (link cutoff $N_L\le\Lambda$, even–odd $V_2^{\rm eo}$ / $V_2^{\rm eo,split}$) against DSS23's published $\rho^{\rm LSH}(x,\Lambda-1,\mu)$ (loop cutoff $n_l\le\Lambda-1$, sequential $V_2^{\rm DSS}$); at $N=4, Q=4, q=0$, `loop(0)` has $13$ states vs. `link(1)` $19$.

## Reproducibility

```sh
sh verify.sh
```

Requires Python 3 with `numpy`, `scipy`, `sympy`, and `python-flint` (Arb). Output is deterministic and byte-identical to `check_output.txt`.

## Files

- `proof.md` — full proofs, audits, verified citations, and open-parts boundary
- `verify.py` / `verify.sh` — self-contained verifier with strictly outward `flint.arb` $\to$ `Decimal` rounding
- `check_output.txt` — exact stdout of `sh verify.sh`
- `audited_data.json.gz` — sanitized 4-task (8,192-row) exploratory proxy dataset (SHA-256 `4ed462dd50330872c87ed7bdca7ed23970e9838ac85a8ca55eb42ae136ca3c8c`)
- `candidate.json` — machine-readable submission record
- `log.md` — concise engineering and verification log

## Remaining Open Parts

This partial result does **not** perform a $ga \to 0$, $gL \to \infty$ continuum extrapolation of real-time string-breaking observables (exact sparse checks are limited to $N \le 10$), does **not** incorporate the quadratic Casimir barrier $\hat H_E$ into the truncation bound to prove sub-linear scaling in $(ga)^{-1}$, and does **not** execute on quantum hardware.

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
