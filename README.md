# PC-006251 Partial Result: Certified Truncation, Lieb–Robinson Volume, and Even–Odd Trotter Bounds for (1+1)D SU(2) LSH Real-Time Evolution

- **Problem:** `PC-006251` — *Continuum real-time string breaking in quantum simulations of 1+1 dimensional SU(2)*
- **Claim type:** `partial_result`
- **Status:** Verified (`sh verify.sh` exits `0`, byte-identical to `check_output.txt`, `SUMMARY_JSON "status": "PASS"`)

## Summary of Contributions

1. **Theorem 1 — Exact LSH physical-sector dimensions & truncation-uniform bond algebra:** Restricts the quaternary-tree flux-path counting of Bañuls et al. (2017, `arXiv:1707.06434`, App. A) simultaneously to $(Q=N, q=0)$ and link-flux cutoff $N_L(r) \le \Lambda$, yielding closed-form truncated (Chebyshev/$\mathrm{SU}(2)_\Lambda$) and untruncated ($d_{2n} = \frac{1}{n+1}\binom{2n}{n}\binom{2n+1}{n}$; matching `arXiv:2009.11802` Table 5 count `19,404` at $N=10, Q=10, q=0$) dimensions with exact sector ceiling $\Lambda = N/2$. Proves exact operator norms $\|\hat h_{I,\Lambda}(r)\|_{\rm op} \le 2x$ (partial-transpose hopping lemma on projected $\mathrm{SU}(2)$ links $\hat V_r$ and distinct-link products $\hat V_r\hat V_{r+1}$, sharpening the $4\times$ looser entrywise norm $8x$ in Tong et al. 2022), strict $\Delta N_L(r) = \pm 1$, complete split-bond commutators (incl. $s_3$ at $p=0$, $L_0=0, (0,1,0)$, and Case-2 cancellation), and truncation-uniform mass/electric nested-commutator bounds (cross-checked against Kogut–Susskind $\mathrm{SU}(2)$ CG projection on $N=2$ to $2.220\times 10^{-15}$ and $N=4$ to $9.243\times 10^{-15}$).
2. **Theorem 2 — Exponential-moment / Bessel-tail electric-flux truncation bound:** Proves $\mathbb P_{M,\tilde t}(\hat N_L(r)\ge \Lambda+1) \le \Phi(\Lambda+1-\Lambda_{0,r}, 2x\tilde t) \le \bigl(\frac{ex\tilde t}{\Lambda+1-\Lambda_{0,r}}\bigr)^{2(\Lambda+1-\Lambda_{0,r})}$ uniformly in $N, \mu, M > \Lambda$, plus a certified Duhamel error bound. Evaluates **our sufficient Duhamel formula** with hopping norm $2x$ vs. $8x$ (e.g., raw `50` vs. `157` at $N=128, x=16, gt=8.0, \epsilon=10^{-3}$; capping at the exact sector ceiling $N/2=64$ gives `50` vs. `64`, $1.28\times$, and at $N=10$ both raw values `8` vs. `17` exceed $N/2=5$).
3. **Theorem 3 — 1D interaction-picture Lieb–Robinson boundary bound:** Specializes the graph/Bessel ODE construction and optimizing root $X_0 \approx 1.50888$ of Wang & Hazzard (2020, `arXiv:1908.03997`, Eqs. (10), (49), (75)) to link-flux-truncated $(1+1)$D $\mathrm{SU}(2)$ LSH, yielding boundary/volume bound $\le 8x\tilde t\|\hat O_{r_0}\|_{\rm op}I_\ell(8x\tilde t)$ with $\Lambda$- and $m/g$-independent prefactor (cutoff dependence enters solely through $\|\hat O_{r_0}\|_{\rm op}$, e.g., upper bound $\|\hat h_{E,\Lambda}(r_0)\|_{\rm op} \le \Lambda(\Lambda+2)/4$). Identifies $c_* = 4\alpha_* \in [6.03551824, 6.03551825]$ ($\alpha_* = X_0$, $\beta_*=\operatorname{arsinh}\alpha_*$) as the **threshold of the Bessel majorant** (not a sharp dynamical speed), with sufficient margin $\ell \ge \lceil \alpha_* z + \beta_*^{-1}\ln(z\|\hat O_{r_0}\|_{\rm op}/\epsilon)\rceil$.
4. **Theorem 4 — Even–odd second-order Suzuki–Trotter bounds & joint $(\Lambda, s)$ error budget:** Proves explicit bounds for both unsplit ($V_2^{\rm eo}$) and SVD-split ($V_2^{\rm eo,split}$) formulas on the link-cutoff Hamiltonian $\hat{\tilde H}_\Lambda$ (within $3.9\times$–$6.5\times$ of exact matrix-exponential errors on $N=4,6$). Because DSS23 (`arXiv:2212.14030`) uses a **distinct truncation** (loop cutoff $n_l\le\Lambda_{\rm nl}$ vs. link cutoff $N_L\le\Lambda$; e.g., `loop(0)=13` vs. `link(1)=19` at $N=4$) and **distinct ordering** (sequential $V_2^{\rm DSS}$ vs. even–odd $V_2^{\rm eo}$ / $V_2^{\rm eo,split}$), comparisons against DSS23's published $\rho^{\rm LSH}$ are explicitly labeled as **indicative cross-truncation, cross-algorithm estimates** (`10.57×` unsplit and `3.29×` SVD-split at $x=100, \Lambda=10, m/g=0.5$; `s_DSS_est=3914` vs. certified `s_un=1202, s_sp=2139` at $N=60, x=100, m/g=1.0, gt=0.75, \epsilon=10^{-2}$; for $N=10$ exact ceiling $N/2=5$ yields $s_{\rm un}=55, s_{\rm sp}=92$ at $\epsilon=10^{-2}$).
5. **Audit of `arXiv:2602.18080` weak-coupling approximation:** Reconciles physical prefactor $g^2 a/2$ in Eq. (26) (correct $(1+1)$D prefactor, consistent with $x=1/(ga)^2$, inherited from `arXiv:2009.13969` App. A) against the internally inconsistent Eqs. (1)–(2) ($\frac{g^2}{2a}$ and $\frac{2a}{g^2}$) and dropped prefactor in Eq. (40). Shows the omitted nonlocal shift $q(r)$ yields a worst-case linear tilt $\frac{(l_i+1)N^2}{8} = \Theta\bigl((l_i+1)N^2\bigr)$ in $(Q=N,q=0)$ ($\Theta(l_i)$ at fixed $N$). At **fixed $x=16$** ($N=6, gt=1.0$), $\hat H_I$-only error shrinks ($\mathcal O(1/l_i)$) while $\operatorname{std}(\Delta\hat H_E)$ grows ($2.8374\to 26.1059$) and $1-\sqrt{F}=0.963085$ ($1-F=0.998637$) at $l_i=16$; by contrast, in Fig. 5's short-time $x=100, l_i=12, \tau\le 0.0285$ ($gt\le 0.57$) regime $|\Delta n_f|\le 0.0090$ (though $1-\sqrt{F}=0.11204$), and under the joint scaling of `arXiv:2009.13969` Eqs. (82)–(84) ($x=l_i^2$ at $p'=0$), $\operatorname{std}(\Delta\hat H_E)\tau$ stays $\mathcal O(1)$ at fixed $N$ (`0.8158` at $l_i=16, x=256$).
6. **Forensic audit of exploratory PC-6251 bundle (`audited_data.json.gz`, 8,192 rows):** Identifies a 1D single-particle Fano–Anderson (Friedrichs–Lee) toy chain (zero $\mathrm{SU}(2)$ gauge theory). Full 8,192-row exact diagonalization distinguishes **`817` semi-infinite labels** ($|g|>2-k^2$, exact `[0.09961666666, 0.09961666667]`) from **`811` finite-chain out-of-band states** ($|g|>2-k^2(L-1)/L$, exact `[0.09887732421, 0.09887732422]`, 6 rows in the gap with $\max|E|\le 2$), reports full maxima ($\max|p-p_{\rm ed}|/\text{terr}=15.63960$ for $\text{terr}>10^{-10}$, $0.37234$ for $\text{terr}>10^{-5}$, $0.33860$ on 24 selected rows; Strang asymptotic $\Delta t\to 0$ ratio $1/3$; unmonitored `separation` error $3.14769\times 10^{-2}$ vs. $2.83174\times 10^{-2}$ on 24 rows; edge pop $\le 3.351\times 10^{-23}$ below $\Phi(95,61.44)\in[1.58392\times 10^{-20}, 1.58393\times 10^{-20}]$; semi-infinite $(E_b,Z_b)$ max error $4.84624\times 10^{-2}$ near threshold, $1.221\times 10^{-14}$ on 565 deeply bound states with $y^{-L}<10^{-10}$).

## Key Verified Results Table

| Benchmark | Metric | Certified / Verified Value | Comparison |
|---|---|---:|---:|
| $N=4$ KS $\leftrightarrow$ LSH CG | max eig diff ($d=20$) | $9.243\times 10^{-15}$ | exact match |
| Thm. 2 (raw formula, $N=128, x=16, gt=8, \epsilon=10^{-3}$) | `2x` vs. `8x` norm | `50` vs. `157` | ceiling $N/2=64$: `50` vs. `64` (`1.28×`) |
| Thm. 3 ($gL_{\rm buf}$, $gt=8, ga=0.10, \epsilon=10^{-3}$, $\|\hat O\|=1$) | $\ell_{\min}$ / $gL_{\rm buf}$ ($\ell_{\rm suf}$) | $490$ / $49.000$ ($494$) | majorant $c_* \approx 6.03552$; cap64: $496$ ($500$) |
| Thm. 4(a) ($x=100, \Lambda=10, m/g=0.5$) | $\rho_\infty^{\rm eo}$ | $[2.195418\text{e+}6,\, 2.195419\text{e+}6]$ | $10.57\times$ est. vs. DSS23$^\dagger$ |
| Thm. 4(b) ($x=100, \Lambda=10, m/g=0.5$) | $\rho_\infty^{\rm eo,split}$ | $[7.064285\text{e+}6,\, 7.064286\text{e+}6]$ | $3.29\times$ est. vs. DSS23$^\dagger$ |
| Joint budget ($N=60, x=100, m/g=1.0, gt=0.75, \epsilon=10^{-2}$) | $(\Lambda, s_{\rm un}, s_{\rm sp})$ | $(17, 1202, 2139)$ | $s_{\rm DSS,est} = 3914^\dagger$ |
| `2602.18080` audit (fixed $x=16, l_i=16, gt=1$) | $1-\sqrt{F}$ (full / $\hat H_I$-only) | $0.963085$ / $0.001522$ | Fig. 5 ($x=100, l_i=12$): $0.11204$, $\|\Delta n_f\|\le 0.0090$ |
| Toy bundle (`8,192` rows, full ED) | semi-inf / finite OOB | $817$ / $811$ | `sep` err $3.148\times 10^{-2}$; edge $\le 3.351\times 10^{-23}$ |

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
