# PC-006251 Work Log

## 1. Duplicate Check
- Checked `OpenRSI-Foundation/physics-commons` (`--state all`) for `PC-006251`, `PC-6251`, `string breaking`, `Schwinger`, `1+1`, `SU(2) LSH`, `Loop-String-Hadron`, `hadronization`, and `6251`. Zero matching problems or solutions found.
- Checked the accepted-submissions registry (`problems`, `solutions`, `revisions`, `reviews`, `activity`) for `6251`, `string breaking`, `loop-string`, `su(2) lsh`, and the four primary arXiv IDs. Zero duplicates found.

## 2. Primary Literature Grounding
- Downloaded and read primary LaTeX sources for `arXiv:2602.18080`, `arXiv:2603.24698`, `arXiv:2610.24091`, `arXiv:2611.00214`, `arXiv:2110.06942`, `arXiv:2212.14030`, and `arXiv:1912.08854`.
- Live HTTP-checked every cited arXiv URL (all HTTP `200`, including `1812.07554`, `1912.06133`, `1912.08854`, `0712.3820`, `2110.06942`, `2212.14030`, `2602.18080`, `2603.24698`, `2610.24091`, `2611.00214`).
- Crossref-verified metadata for all eight published journal DOIs (`10.1103/PhysRevD.11.395`, `10.1103/PhysRevResearch.2.033039`, `10.1103/PhysRevD.101.114502`, `10.1007/s00220-006-1556-1`, `10.1007/s00220-008-0630-2`, `10.1103/PhysRevX.11.011020`, `10.22331/q-2022-09-22-816`, `10.22331/q-2023-12-20-1213`).
- Verified exact proposition naming in `arXiv:1912.08854` (`prefactor.tex`: Proposition "Tight error bound for the second-order Suzuki formula") and exact $\rho^{\rm LSH}$ formula in `arXiv:2212.14030` (`app:commutators_LSH`).

## 3. Forensic Audit of Exploratory Solver & Data
- Audited the exploratory solver and all 4 task outputs (8,192 rows total), copied in sanitized form into `audited_data.json.gz` (SHA-256 `4ed462dd50330872c87ed7bdca7ed23970e9838ac85a8ca55eb42ae136ca3c8c`).
- Confirmed it implements a 1D single-particle Fano–Anderson (Friedrichs–Lee) tight-binding chain rather than $(1+1)$D $\mathrm{SU}(2)$ LSH gauge theory.
- Proved exact bound-state criterion $|g| > 2 - k^2$, energy $E_b$, residue $Z_b$, exact fraction $[0.09961666666, 0.09961666667]$ vs. $817/8192$ ($9.9731\%$), second-order Strang error ratio (max $0.33860$ vs. $1/3$), linear-in-$L$ `max_terr` growth from fixed $\Delta t \approx 1/24$, unmonitored `separation` error up to $2.83174\times 10^{-2}$, and edge population $\le 2.287\times 10^{-23}$ (certified $\Phi(95, 61.44) \in [1.58392\times 10^{-20}, 1.58393\times 10^{-20}]$).

## 4. Analytical Derivations & Self-Audit
- Derived and proved Theorems 1–4 for the true $(1+1)$D $\mathrm{SU}(2)$ LSH Hamiltonian (`Q=N`, `q=0`, `N_L(r) <= Lambda`).
- Self-audit caught and corrected a factor-of-2 error in the `i=2` second-commutator term `c2(2)` of the SVD-split formula (`Theorem 4(b)`), and replaced the adjacent split-bond bound with the elementary triangle-inequality bound $(\sqrt{2}+1)x^2$ (using 1-sparse exact proofs of $\|[h^{(j)}, h^{(j)}]\| \le \sqrt{2}$ and $\|[h^{(j)}, h^{(k)}]\| \le 1$). Added direct matrix-exponential and exact commutator-sum verification for `V_2^{eo,split}` on $N=4,6$.
- Audited the weak-coupling approximation of `arXiv:2602.18080`, demonstrating both $\mathcal O(1/l_i)$ convergence of $\hat H_I^{(\rm approx)}$ and $\Theta(l_i N)$ divergence from omitting $q(r)$ in $\hat H_E^{(\rm approx)}$.
- Cleaned four drafting-note remnants inside `proof.md` and verified the exact $L_0=0$ expression $p_1-p_2 = \sqrt{1-n_o(r+2)/2}$.

## 5. Verification, Tamper Tests, and Sanitization
- Fixed `python-flint 0.9.0` `arb.lower()`/`arb.upper()` exact `man_exp()` conversion to `Decimal` with strict `ROUND_FLOOR`/`ROUND_CEILING` outward rounding and non-degenerate intervals.
- Executed `sh verify.sh > check_output.txt`: exit code `0`, `SUMMARY_JSON "status": "PASS"`, byte-identical on re-run.
- Ran isolated tamper tests (in external scratch space) confirming nonzero exit on corrupted data row, corrupted norm bound, and corrupted Trotter coefficient.
- Scanned all files (including decompressed `audited_data.json.gz`) for private paths, usernames, emails, scheduler job IDs, and trailing whitespace: zero hits.

## 6. Independent Audit Remediation
- Fixed all 6 audit-reject items: replaced `0804.4774` with `0712.3820` (`Nachtergaele2009`); assigned `1812.07554` to `Raychowdhury2020a` and `1912.06133` to `Raychowdhury2020b`; replaced the overstated "every monomial" claim vs. shifted `DSS23(Lambda-1)` with the full 10-monomial table (all 10 win vs. unshifted `DSS23(Lambda)`; 7 leading monomials win vs. `DSS23(Lambda-1)` and pointwise dominance holds for all `x >= 0.01, Lambda >= 1, mu >= 0`, plus tiny-`x` exception certified in `verify.py`); corrected all eq/sec/table locators via exact primary LaTeX labels (`Tong2022`, `DSS23`, `Gupta2026`, `Kaji2026`, `Bauer2026`); fixed the 3 proof typos (Lemma sign flip, `s_3=(p,1,1;p,0,0)`, dropped `+ H.c.` in double-commutator) and clarified `2602.18080` printed typos, variants (`r=0..N-1` `28.0892`, incl. `(1,0)` `24.0503`), and root infidelity `1-sqrt(F)` vs. `1-F=0.998637`; tightened `verify.py` containment check `or` -> `and` and removed inaccurate CG-verification comment. Re-verified `sh verify.sh` byte-identical to `check_output.txt`, tamper tests, whitespace, CRLF, and sanitization.
