# Certified Error Controls for Real-Time (1+1)D SU(2) Loop-String-Hadron Simulation and Forensic Audits

**Problem:** `PC-006251` — *Continuum real-time string breaking in quantum simulations of 1+1 dimensional SU(2)*
**Claim type:** `partial_result` (does **not** perform a dynamical $ga \to 0$, $gL \to \infty$ continuum extrapolation or quantum-hardware execution of string-breaking observables)
**Verification:** `sh verify.sh` (`verify.py` + sanitized `audited_data.json.gz`), byte-identical to `check_output.txt` (`SUMMARY_JSON "status": "PASS"`).

---

## 1. Scope and Model Conventions

We study the Hamiltonian formulation of $(1+1)$D $\mathrm{SU}(2)$ lattice gauge theory with one flavor of fundamental staggered fermions ($N$ even sites $r \in \{0,\dots,N-1\}$, $N-1$ links $r \in \{0,\dots,N-2\}$, lattice spacing $a$, bare coupling $g$, bare mass $m$, open boundary conditions with fixed left-boundary flux $N_R(0) = \ell_0$). In the dimensionless scaling of Gupta et al. (2026, Sec. II.A `eq:H_dimless` and App. A `eq:H_KS`, `eq:H_dimless-app`) and Kaji et al. (2026, Sec. II.A),
$$\hat{\tilde H} = \frac{2}{g^2 a}\,\hat H_{\rm KS} = \hat H_E + \hat H_M + \hat H_I = \sum_{r=0}^{N-2}\hat h'_E(r) + \sum_{r=0}^{N-1}\hat h'_M(r) + \sum_{r=0}^{N-2}\hat h'_I(r),$$
with dimensionless parameters and rescaled time
$$x = \frac{1}{g^2 a^2}, \qquad \mu = \frac{2m}{g^2 a} = \frac{2m\sqrt{x}}{g}, \qquad \tilde t = \frac{g^2 a}{2}\,t = \frac{gt}{2\sqrt{x}}.$$
In the gauge-invariant loop-string-hadron (LSH) basis $\bigotimes_{r=0}^{N-1}\lvert n_l(r), n_i(r), n_o(r)\rangle$ ($n_l \in \mathbb{Z}_{\ge 0}$, $n_i, n_o \in \{0,1\}$; Raychowdhury & Stryker 2020a,b; Kaji et al. 2026, Sec. II.A; Gupta et al. 2026, Sec. II.A & App. B), the link-end flux numbers are
$$\hat N_L(r) = \hat n_l(r) + \hat n_o(r)\bigl(1 - \hat n_i(r)\bigr), \qquad \hat N_R(r+1) = \hat n_l(r+1) + \hat n_i(r+1)\bigl(1 - \hat n_o(r+1)\bigr),$$
subject to the Abelian Gauss's laws (AGLs) $N_L(r) = N_R(r+1)$ for $r=0,\dots,N-2$, where $N_L(r) = 2j_r$ equals twice the $\mathrm{SU}(2)$ Casimir irrep label on link $r$. Using the AGL, the three Hamiltonian parts read
$$\hat h'_E(r) = \frac{\hat N_L(r)}{2}\!\left(\frac{\hat N_L(r)}{2}+1\right), \qquad \hat h'_M(r) = \mu(-1)^{r+1}\bigl(\hat n_i(r)+\hat n_o(r)\bigr),$$
$$\hat h'_I(r) = x\bigl(\hat h^{(1)}(r) + \hat h^{(2)}(r)\bigr),$$
where $\hat h^{(1)}(r)$ comes from $\hat{\mathcal S}_o^{++}(r)\hat{\mathcal S}_i^{+-}(r+1) + \mathrm{H.c.}$ (with link prefactors $(\hat N_L(r)+1)^{-1/2}$ and $(\hat N_R(r+1)+1)^{-1/2}$) and $\hat h^{(2)}(r)$ comes from $\hat{\mathcal S}_o^{+-}(r)\hat{\mathcal S}_i^{--}(r+1) + \mathrm{H.c.}$ (Gupta et al. 2026, `eq:HI_LSH`, App. B `eq:Spm-defs`–`eq:Spm-defs-cont`). The two global $\mathrm{U}(1)$ charges $\hat N_I = \sum_r \hat n_i(r)$ and $\hat N_O = \sum_r \hat n_o(r)$ (equivalently $\hat Q = \hat N_I + \hat N_O$ and $\hat q = \hat N_O - \hat N_I = \hat N_L(N-1) - \ell_0$) are conserved. With zero boundary flux $\ell_0 = 0$ and the strong-coupling-vacuum (SCV) sector $Q = N, q = 0$, we have $N_I = N_O = N/2$ and $\hat N_L(r) = \sum_{s=0}^r (\hat n_o(s) - \hat n_i(s))$.

We define **link-flux truncation** at integer cutoff $\Lambda \ge 1$ ($j_{\max} = \Lambda/2$) by the diagonal projector
$$\Pi_\Lambda = \prod_{r=0}^{N-2} \mathbb{1}_{\hat N_L(r) \le \Lambda}, \qquad \hat{\tilde H}_\Lambda = \Pi_\Lambda \hat{\tilde H} \Pi_\Lambda,$$
and write $\hat h_{I,\Lambda}(r) = \Pi_\Lambda \hat h'_I(r) \Pi_\Lambda$, $\hat h_{E,\Lambda}(r) = \Pi_\Lambda \hat h'_E(r) \Pi_\Lambda$, and $\hat H_{0,\Lambda} = \Pi_\Lambda(\hat H_E + \hat H_M)\Pi_\Lambda$. Note that the alternative loop-number cutoff $n_l(r) \le \Lambda_{\rm nl}$ used in Davoudi, Shaw & Stryker (2023) admits $N_L(r) \le \Lambda_{\rm nl} + 1$; for apples-to-apples comparisons below we always set $\Lambda = \Lambda_{\rm nl} + 1$.

**Open-problem distinction:** The primary literature establishes real-time simulations on small trapped-ion lattices ($N=4$, $j=1$ sector; Kaji et al. 2026), noisy superconducting hardware ($N=60$ weak-coupling approximation; Ilčić et al. 2026), classical MPS/TDVP tensor-network studies ($N=128$, $x=16$, $j_{\max}=5/2$, fixed spacing; Gupta et al. 2026, Sec. IV), polylogarithmic truncation scaling at fixed physical lattice spacing with entrywise link-norm bounds (Tong et al. 2022, Secs. 2–4 & App. A–B), and sequential split-bond second-order Trotter bounds $\rho^{\rm LSH}$ (Davoudi, Shaw & Stryker 2023, Sec. "Simulation costs and error bounds" & App. "Loop-string-hadron commutator bounds"). The IQuS white paper (Bauer et al. 2026, Sec. V, "Continuum extrapolation") emphasizes that controlled errors across cutoff, volume, time step, and lattice spacing remain essential before continuum string-breaking predictions can be matched to QCD. This package resolves the explicit analytical error-control pillar for $(\Lambda, N, \tilde t)$ and audits both `arXiv:2602.18080` and the exploratory PC-6251 job output.

---

## 2. Theorem 1 — Exact Physical-Sector Dimensions and Truncation-Uniform Bond Algebra

**Theorem 1.** Let $N = 2n \ge 2$ be even, $\ell_0 = 0$, $Q = N$, $q = 0$, and $\Lambda \in \mathbb{Z}_{\ge 1} \cup \{\infty\}$.

**(a) Exact Hilbert-space dimensions.** The untruncated physical-sector dimension is
$$d_{2n} = \binom{2n}{n}^2 - \binom{2n}{n-1}\binom{2n}{n+1} = \frac{1}{n+1}\binom{2n}{n}\binom{2n+1}{n},$$
and under link-flux truncation $N_L(r) \le \Lambda$ ($j_{\max} = \Lambda/2$) it is
$$d_{2n,\Lambda} = \frac{2}{\Lambda+2}\sum_{k=1}^{\Lambda+1}\sin^2\!\theta_k \sum_{j=0}^{n}\binom{2n}{2j}\binom{2n-2j}{n-j}(2\cos\theta_k)^{2j}, \qquad \theta_k = \frac{\pi k}{\Lambda+2}.$$

**(b) Exact single-bond norms and flux-jump algebra.** On both the untruncated physical Hilbert space $\mathcal H_{\rm phys}$ and every truncated subspace $\operatorname{Im}(\Pi_\Lambda)$ ($\Lambda \ge 1$, any $\ell_0 \ge 0$, any $(N_I, N_O)$):
1. $\hat h'_I(r)$ changes $\hat N_L(r)$ strictly by $\Delta N_L(r) \in \{-1, +1\}$ (zero $\Delta N_L = 0$ component), so $\hat h_{I,\Lambda}(r) = \hat A_r + \hat A_r^\dagger$ with $\hat A_r$ raising $\hat N_L(r)$ by $+1$.
2. $\|\hat h_{I,\Lambda}(r)\|_{\rm op} \le 2x$ (equality achieved for all $\Lambda \ge 1$), $\|\hat A_r - \hat A_r^\dagger\|_{\rm op} = \|\hat h_{I,\Lambda}(r)\|_{\rm op} \le 2x$, and $\|\hat A_r\|_{\rm op} \le 2x$, $\lVert [\hat A_r, \hat A_r^\dagger]\rVert_{\rm op} \le 4x^2$.
3. The split LSH hopping terms satisfy $\|\hat h^{(1)}_\Lambda(r)\|_{\rm op}, \|\hat h^{(2)}_\Lambda(r)\|_{\rm op} \le \sqrt{2}$, $\|[\hat h^{(1)}_\Lambda(r), \hat h^{(2)}_\Lambda(r)]\|_{\rm op} \le 2$, $\|[\hat h^{(j)}_\Lambda(r), \hat h^{(j)}_\Lambda(r+1)]\|_{\rm op} \le \sqrt{2}$, and $\|[\hat h^{(j)}_\Lambda(r), \hat h^{(k)}_\Lambda(r+1)]\|_{\rm op} \le 1$ ($j \neq k$), hence $\|[\hat h^{(j)}_\Lambda(r), \hat h_{I,\Lambda}(r\pm 1)]\|_{\rm op} \le (\sqrt{2}+1)x$.

**(c) Truncation-uniform interaction and mass commutators.** For all $\Lambda \in \mathbb{Z}_{\ge 1} \cup \{\infty\}$ and $r$:
$$\|[\hat h_{I,\Lambda}(r), \hat h_{I,\Lambda}(r+1)]\|_{\rm op} \le 2x^2,$$
$$\|[\hat H_M, \hat h_{I,\Lambda}(r)]\|_{\rm op} \le 4\mu x, \qquad \|[\hat H_M, [\hat H_M, \hat h_{I,\Lambda}(r)]]\|_{\rm op} \le 8\mu^2 x,$$
$$\|[\hat h_{I,\Lambda}(r), [\hat h_{I,\Lambda}(r), \hat H_M]]\|_{\rm op} \le 8\mu x^2, \qquad \|[\hat h_{I,\Lambda}(r+1), [\hat h_{I,\Lambda}(r), \hat H_M]]\|_{\rm op} \le 4\mu x^2.$$
Moreover, on the **untruncated** physical space ($\Lambda = \infty$), $\|[\hat h'_I(r), [\hat h'_I(r), \hat h'_I(r+1)]]\|_{\rm op} \le 2x^3$ and $\|[\hat h'_I(r-1)+\hat h'_I(r+1), [\hat h'_I(r-1)+\hat h'_I(r+1), \hat h'_I(r)]]\|_{\rm op} \le 8x^3$.

**(d) Electric-field commutators.** For all finite $\Lambda \ge 1$ and $r$:
$$\|[\hat h_{E,\Lambda}(r), \hat h_{I,\Lambda}(r)]\|_{\rm op} \le (\Lambda+1)x, \qquad \|[\hat h_{E,\Lambda}(r), [\hat h_{E,\Lambda}(r), \hat h_{I,\Lambda}(r)]]\|_{\rm op} \le \frac{(\Lambda+1)^2}{2}x,$$
$$\|[\hat h_{E,\Lambda}(r), [\hat H_M, \hat h_{I,\Lambda}(r)]]\|_{\rm op} \le 2(\Lambda+1)\mu x,$$
$$\|[\hat h_{I,\Lambda}(r), [\hat h_{I,\Lambda}(r), \hat h_{E,\Lambda}(r)]]\|_{\rm op} \le (4\Lambda+6)x^2, \qquad \|[\hat h_{I,\Lambda}(r+1), [\hat h_{E,\Lambda}(r), \hat h_{I,\Lambda}(r)]]\|_{\rm op} \le (\Lambda+1)x^2.$$

### Proof

**(a)** In the sector $Q = 2n, q = 0$ with $\ell_0 = 0$, the site occupation variables $(n_i(r), n_o(r)) \in \{0,1\}^2$ uniquely fix $n_l(r) = N_L(r-1) - n_i(r)(1-n_o(r))$. Writing $a_r = n_o(r)$ and $b_r = 1 - n_i(r)$, the charge constraints become $\sum_r a_r = \sum_r b_r = n$, and the positivity conditions $n_l(r) \ge 0$, $N_L(r) \ge 0$ reduce precisely to the running-sum condition $S_r \coloneq \sum_{s=0}^r (a_s + b_s - 1) \ge 0$ (since $S_{r-1}=0$ forces $a_r+b_r \ge 1$, i.e., $(n_i(r),n_o(r)) \neq (1,0)$, which is exactly $n_l(r) \ge 0$). Adding $S_r \le \Lambda$ encodes link-flux truncation.

Each site contributes a factor in the generating function weighted by $z^{n_i+n_o}$: $(n_i,n_o)=(0,0)$ gives $\Delta S = 0$ and weight $1$; $(1,1)$ gives $\Delta S = 0$ and weight $z^2$; $(0,1)$ gives $\Delta S = +1$ and weight $z$; $(1,0)$ gives $\Delta S = -1$ and weight $z$. Thus the $(\Lambda+1)\times(\Lambda+1)$ transfer matrix $T(z)$ on $S \in \{0,\dots,\Lambda\}$ is symmetric tridiagonal with diagonal $1 + z^2$ and off-diagonal $z$. Its normalized eigenvectors are $v^{(k)}_S = \sqrt{\frac{2}{\Lambda+2}}\sin\bigl((S+1)\theta_k\bigr)$ with eigenvalues $1 + 2z\cos\theta_k + z^2$, $\theta_k = \frac{\pi k}{\Lambda+2}$ ($k=1,\dots,\Lambda+1$). Therefore
$$d_{2n,\Lambda} = [z^{2n}]\bigl(T(z)^{2n}\bigr)_{0,0} = \frac{2}{\Lambda+2}\sum_{k=1}^{\Lambda+1}\sin^2\!\theta_k\,[z^{2n}](1+2z\cos\theta_k+z^2)^{2n}.$$
Expanding $(1+z^2+2z\cos\theta_k)^{2n} = \sum_{m=0}^{2n}\binom{2n}{m}(2\cos\theta_k)^m z^m (1+z^2)^{2n-m}$, only even $m=2j$ contribute to $z^{2n}$, giving $\binom{2n}{2j}\binom{2n-2j}{n-j}(2\cos\theta_k)^{2j}$. Letting $\Lambda\to\infty$ converts the Riemann sum into the $\mathrm{SU}(2)$ Weyl integral
$$d_{2n} = \frac{2}{\pi}\int_0^\pi \sin^2\!\theta\,[z^{2n}](1+ze^{i\theta})^{2n}(1+ze^{-i\theta})^{2n}\,d\theta = \frac{1}{\pi}\int_0^\pi (1-\cos 2\theta)\sum_{k=0}^{2n}\binom{2n}{k}^2 e^{i(2k-2n)\theta}\,d\theta,$$
yielding $\binom{2n}{n}^2 - \binom{2n}{n-1}\binom{2n}{n+1} = \frac{1}{n+1}\binom{2n}{n}\binom{2n+1}{n}$.

**(b.1)–(b.2) & (c) (Cauchy–Schwarz lemma for operator-valued $2\times 2$ hopping).**
In the equivalent Kogut–Susskind representation (Gupta et al. 2026, App. A `eq:H_KS`), $\hat h'_I(r) = x\bigl(\hat\psi^\dagger(r)\hat U(r)\hat\psi(r+1)+\mathrm{H.c.}\bigr)$. Because $\hat U(r)$ transforms in the $j=1/2$ representation of $\mathrm{SU}(2)$, tensoring with link spin $j_r$ yields only $j_r \pm 1/2$, so $\Delta N_L(r) = \pm 1$ strictly (never $0$). Truncating link $r$ to $j_r \le \Lambda/2$ replaces $\hat U(r)$ by $\hat V_r = P_\Lambda^{(r)}\hat U(r)P_\Lambda^{(r)}$ on $\mathbb C^2\otimes\mathcal H_{\mathrm{link},r}$ with $\|\hat V_r\|_{\rm op} \le \|\hat U(r)\|_{\rm op} = 1$.

*Lemma (Two-site hopping norm).* Let $\hat M = (\hat M_{ab})_{a,b=1}^2$ be any $2\times 2$ matrix of operators on a Hilbert space $\mathcal H_L$ with $\|\hat M\|_{\rm op} \le 1$ on $\mathbb C^2\otimes\mathcal H_L$, and let $\hat\psi_\alpha, \hat\psi_\beta$ be two distinct two-component fermionic sites. Then for any phase $|\zeta|=1$,
$$\bigl\|\hat\psi_\alpha^\dagger \hat M \hat\psi_\beta\bigr\|_{\rm op} \le \sqrt{2}, \qquad \bigl\|\hat\psi_\alpha^\dagger \hat M \hat\psi_\beta + \zeta\,\hat\psi_\beta^\dagger \hat M^\dagger \hat\psi_\alpha\bigr\|_{\rm op} \le 2.$$
*Proof of Lemma.* The hopping term $\hat B = \hat\psi_\alpha^\dagger\hat M\hat\psi_\beta$ maps $(n_\alpha, n_\beta) \to (n_\alpha+1, n_\beta-1)$ and preserves $n_\alpha+n_\beta \in \{0,\dots,4\}$.
- For $n_\alpha+n_\beta \in \{0,4\}$, $\hat B = 0$.
- For $n_\alpha+n_\beta = 1$, $\hat B$ maps $\mathbb C^2\otimes\mathcal H_L \to \mathbb C^2\otimes\mathcal H_L$ as $\hat M$, so $\|\hat B\| \le \|\hat M\| \le 1$; $\hat B + \zeta\hat B^\dagger$ is $\begin{pmatrix}0&\hat M\\\zeta\hat M^\dagger&0\end{pmatrix}$ with norm $\|\hat M\| \le 1$.
- For $n_\alpha+n_\beta = 3$, particle-hole conjugation gives the same bounds $1$ and $1$.
- For $n_\alpha+n_\beta = 2$, write a unit vector in $(1,1)$ as $\lvert\chi\rangle = \sum_{a,b}\hat\psi_{\alpha a}^\dagger\hat\psi_{\beta b}^\dagger\lvert 0\rangle\otimes\lvert\chi_{ab}\rangle$ ($\sum_{a,b}\|\chi_{ab}\|^2 = 1$). On $(2,0)$, the unique singlet state $\hat\psi_{\alpha 1}^\dagger\hat\psi_{\alpha 2}^\dagger\lvert 0\rangle\otimes\lvert\xi\rangle$ has overlap
$$\bigl\langle\xi\big|\hat B\big|\chi\bigr\rangle = \sum_{b=1}^2\bigl(\langle\xi|\hat M_{2b}|\chi_{1b}\rangle - \langle\xi|\hat M_{1b}|\chi_{2b}\rangle\bigr) = \Big\langle \begin{pmatrix}0\\\xi\end{pmatrix}\Big|\hat M\Big|\begin{pmatrix}\chi_{11}\\\chi_{12}\end{pmatrix}\Big\rangle - \Big\langle \begin{pmatrix}\xi\\0\end{pmatrix}\Big|\hat M\Big|\begin{pmatrix}\chi_{21}\\\chi_{22}\end{pmatrix}\Big\rangle$$
in $\mathbb C^2\otimes\mathcal H_L$. Letting $\vec\chi_1 = (\chi_{11},\chi_{12})^T$ and $\vec\chi_2 = (\chi_{21},\chi_{22})^T$, Cauchy–Schwarz gives $|\langle\xi|\hat B|\chi\rangle| \le \|\hat M\|\,\|\xi\|\bigl(\|\vec\chi_2\| + \|\vec\chi_1\|\bigr) \le \sqrt{2}\,\|\hat M\|\,\|\xi\|\sqrt{\|\vec\chi_1\|^2+\|\vec\chi_2\|^2} = \sqrt{2}\,\|\hat M\|\,\|\xi\|$. Hence $\|\hat B|_{(1,1)\to(2,0)}\| \le \sqrt{2}$, and identically $\|\hat B^\dagger|_{(1,1)\to(0,2)}\| \le \sqrt{2}$. On $(2,0)\oplus(0,2)$, the image of $\hat B + \zeta\hat B^\dagger$ lies in $(1,1)$ and has norm $\le \sqrt{\|\hat B\|^2 + \|\hat B^\dagger\|^2} \le \sqrt{2+2} = 2$ (and taking adjoint gives $\le 2$ on $(1,1)\to(2,0)\oplus(0,2)$). This also proves $\|\hat B\|_{\rm op} \le \sqrt{2}$ on the full space because $(0,2)\to(1,1)\to(2,0)$ are orthogonal transitions. $\square$

Applying the Lemma to $\hat M = \hat V_r$ ($\|\hat V_r\| \le 1$) yields $\|\hat h_{I,\Lambda}(r)\|_{\rm op} \le 2x$ (equality is achieved in the $N=2$ sector, where the $3\times 3$ matrix has eigenvalues $\{-2x, 0, +2x\}$). Writing $\hat h_{I,\Lambda}(r) = \hat A_r + \hat A_r^\dagger$ with $\hat A_r$ strictly raising $\hat N_L(r)$ by $+1$, the unitary phase rotation $U_{\pi/2}^{(r)} = e^{i\frac{\pi}{2}\hat N_L(r)}$ gives $U_{\pi/2}^{(r)}\hat h_{I,\Lambda}(r)U_{\pi/2}^{(r)\dagger} = i(\hat A_r - \hat A_r^\dagger)$, hence $\|\hat A_r - \hat A_r^\dagger\|_{\rm op} = \|\hat h_{I,\Lambda}(r)\|_{\rm op} \le 2x$. For any state $v = \sum_k v_k$ decomposed into $\hat N_L(r)=k$ eigenspaces, $\hat A_r v_k \perp \hat A_r^\dagger v_k$ implies $\|\hat A_r v_k\|^2 \le \|\hat h_{I,\Lambda}(r)v_k\|^2 \le 4x^2\|v_k\|^2$; summing over mutually orthogonal target spaces $k+1$ gives $\|\hat A_r\|_{\rm op} \le 2x$. Since $0 \le \hat A_r^\dagger\hat A_r, \hat A_r\hat A_r^\dagger \le 4x^2 I$, their difference satisfies $\|[\hat A_r, \hat A_r^\dagger]\|_{\rm op} \le 4x^2$.

**(b.3)** Every split term $\hat h^{(j)}(r)$ ($j=1,2$) maps a single transition per $(n_i, n_o)$ sector with amplitude $\mathcal D(p, n, n') = \sqrt{(p+1+n)/(p+1+n')} \le \sqrt{2}$ (Davoudi, Shaw & Stryker 2023, App. "Loop-string-hadron commutator bounds"), giving $\|\hat h^{(j)}_\Lambda(r)\|_{\rm op} \le \sqrt{2}$. On fixed $(N_R(r)=p, N_L(r+1), N_I, N_O)$, the commutator $[\hat h^{(1)}_\Lambda(r), \hat h^{(2)}_\Lambda(r)]$ vanishes unless $N_I = N_O = 1$ (and then $N_L(r+1)=p$). On the four states $s_0=(p,0,0;p,1,1)$, $s_1=(p-1,1,0;p-1,0,1)$ (present for $p\ge 1$), $s_2=(p,0,1;p,1,0)$ (present for $p+1\le\Lambda$), and $s_3=(p,1,1;p,0,0)$ (present for $p\ge 1$), the transition magnitudes are $a = d = \sqrt{(p+2)/(p+1)}$ ($s_0\leftrightarrow s_2$ and $s_2\leftrightarrow s_3$) and $b = c = \sqrt{p/(p+1)}$ ($s_1\leftrightarrow s_3$ and $s_0\leftrightarrow s_1$). With Jordan–Wigner signs ($s_0\to s_2$: $-a$, $s_1\to s_3$: $+b$, $s_0\to s_1$: $+c$, $s_2\to s_3$: $-d$), $[\hat h^{(1)}_\Lambda(r), \hat h^{(2)}_\Lambda(r)]$ is anti-diagonal with nonzero entry magnitude $|ad - bc| = 2/(p+1) \le 2$ (for $p\ge 1$ and $p+1\le\Lambda$), $ad = 2$ (for $p=0$), or $bc = p/(p+1) < 1$ (for $p=\Lambda$); $ac - bd = 0$ identically. Thus $\|[\hat h^{(1)}_\Lambda(r), \hat h^{(2)}_\Lambda(r)]\|_{\rm op} \le 2$ for all $\Lambda \ge 1$.

For adjacent bonds $(r, r+1)$ on three sites with $L_0 = N_L(r)$:
- In $[\hat h^{(1)}_\Lambda(r), \hat h^{(1)}_\Lambda(r+1)]$, the operator shifts $n_o(r+2)\to n_o(r)$ (or reverse), leaving site $r+1$ unchanged, so it has at most one nonzero entry per row/column. Its two paths correspond to the mutually exclusive values $n_o(r+1) \in \{0,1\}$:
  - $n_o(r+1)=0$: $m_0 m_1 = \sqrt{\frac{L_0+1+n_i(r+1)}{L_0+1}}\sqrt{\frac{L_0+1+n_i(r+2)-n_i(r+1)}{L_0+1+n_i(r)}} \le \sqrt{\frac{L_0+2}{L_0+1}} \le \sqrt{2}$ (both for $n_i(r+1)=0$ and $n_i(r+1)=1$).
  - $n_o(r+1)=1$: $m_0 m_1 = \sqrt{\frac{L_0+1+n_i(r+1)}{L_0+1+n_i(r)}}\sqrt{\frac{L_0+2-n_i(r+1)+n_i(r+2)}{L_0+2}} \le \sqrt{\frac{L_0+2}{L_0+1}} \le \sqrt{2}$ (and $\sqrt{3/2}$ for $n_i(r+1)=0$).
  (And if truncation removes an endpoint state, the entry is $0$.) By $i\leftrightarrow o$ symmetry, $\|[\hat h^{(2)}_\Lambda(r), \hat h^{(2)}_\Lambda(r+1)]\|_{\rm op} \le \sqrt{2}$.
- In $[\hat h^{(1)}_\Lambda(r), \hat h^{(2)}_\Lambda(r+1)]$, the channel $(n_o(r+1)=1, n_i(r+1)=1)$ cancels identically ($p_1 = p_2$ for all $L_0, n_i(r), n_o(r+2)$). The remaining channel $(n_o(r)=0, n_o(r+1)=1, n_i(r+1)=0, n_i(r+2)=1)$ (and its adjoint) is 1-sparse per row/column with both intermediates inside $\Pi_\Lambda$ whenever the endpoints are, and has magnitude
$$p_1 - p_2 = \frac{\sqrt{(L_0+2)(L_0+2-n_o(r+2))}}{L_0+1} - \frac{\sqrt{(L_0+2-n_i(r))(L_0+2-n_o(r+2))}}{L_0+2}.$$
For $L_0 = 0$, $n_l(r) = L_0 - n_i(r) \ge 0$ forces $n_i(r)=0$, giving $p_1 = \sqrt{2(2-n_o(r+2))}$, $p_2 = \frac{1}{2}\sqrt{2(2-n_o(r+2))}$, and $p_1 - p_2 = \sqrt{1 - n_o(r+2)/2} \in \{1/\sqrt{2},\, 1\}$. For $L_0 \ge 1$, $0 < p_1 - p_2 \le \frac{L_0+2}{L_0+1} - \sqrt{\frac{L_0+1}{L_0+2}} < 1$ (since $t \mapsto t - t^{-1/2}$ is strictly increasing for $t>0$ and at $t = 3/2$ equals $3/2 - \sqrt{2/3} \approx 0.6835 < 1$). Thus $\|[\hat h^{(1)}_\Lambda(r), \hat h^{(2)}_\Lambda(r+1)]\|_{\rm op} \le 1$ (and symmetrically for $1\leftrightarrow 2$). By triangle inequality, $\|[\hat h^{(j)}_\Lambda(r), \hat h_{I,\Lambda}(r\pm 1)]\|_{\rm op} \le (\sqrt{2}+1)x$.

**(c)** Because $\hat V_r$ and $\hat V_{r+1}$ live on distinct links, their matrix entries mutually commute. Therefore
$$[\hat h_{I,\Lambda}(r), \hat h_{I,\Lambda}(r+1)] = x^2\bigl(\hat\psi^\dagger(r)\hat V_r\hat V_{r+1}\hat\psi(r+2) - \hat\psi^\dagger(r+2)\hat V_{r+1}^\dagger\hat V_r^\dagger\hat\psi(r)\bigr).$$
Since $\|\hat V_r\hat V_{r+1}\|_{\rm op} \le \|\hat V_r\|\,\|\hat V_{r+1}\| \le 1$, the Lemma (with $\zeta=-1$) gives $\|[\hat h_{I,\Lambda}(r), \hat h_{I,\Lambda}(r+1)]\|_{\rm op} \le 2x^2$.

Write $\hat h_{I,\Lambda}(r) = \hat B_{r,+} + \hat B_{r,-}$, where $\hat B_{r,+}$ hops a fermion from the odd site to the even site of bond $r$ (changing $\hat H_M$ by $+2\mu$) and $\hat B_{r,-} = \hat B_{r,+}^\dagger$. By the Lemma, $\|\hat B_{r,+}\|_{\rm op} \le \sqrt{2}\,x$, so $\|[B_{r,+}, B_{r,-}]\|_{\rm op} \le 2x^2$. Moreover, with $U_{\pi/4} = e^{i\frac{\pi}{4}\sum_s(-1)^{s+1}\hat Q_s}$, we have
$$[\hat H_M, \hat h_{I,\Lambda}(r)] = 2\mu(\hat B_{r,+} - \hat B_{r,-}) = -2i\mu\,U_{\pi/4}\hat h_{I,\Lambda}(r)U_{\pi/4}^\dagger.$$
Hence:
- $\|[\hat H_M, \hat h_{I,\Lambda}(r)]\|_{\rm op} = 2\mu\|\hat h_{I,\Lambda}(r)\|_{\rm op} \le 4\mu x$;
- $\|[\hat H_M, [\hat H_M, \hat h_{I,\Lambda}(r)]]\|_{\rm op} = 4\mu^2\|\hat h_{I,\Lambda}(r)\|_{\rm op} \le 8\mu^2 x$;
- $[\hat h_{I,\Lambda}(r), [\hat h_{I,\Lambda}(r), \hat H_M]] = 4\mu[\hat B_{r,+}, \hat B_{r,-}]$, with norm $\le 8\mu x^2$;
- Because $\hat B_{r,+}$ and $\hat B_{r+1,+}$ both annihilate (if $r$ is odd) or both create (if $r$ is even) on site $r+1$ and commute with the opposing link projector, $[\hat B_{r+1,+}, \hat B_{r,+}] = [\hat B_{r+1,-}, \hat B_{r,-}] = 0$ even after truncation. Thus $[\hat h_{I,\Lambda}(r+1), [\hat h_{I,\Lambda}(r), \hat H_M]] = \pm 2\mu\bigl(\hat\psi^\dagger(r)\hat V_r\hat V_{r+1}\hat\psi(r+2) + \mathrm{H.c.}\bigr)$, whose norm is $\le 4\mu x^2$ by the Lemma (with $\zeta=+1$).

When $\Lambda = \infty$, the links $(0,1,2)$ form a tree with mutually commuting unitary matrices $\hat U_0, \hat U_1, \hat U_2 \in \mathrm{SU}(2)$, which gauge away simultaneously into $I_2$, reducing the system to two independent copies of a spinless free-fermion chain $\hat A_r = c_r^\dagger c_{r+1} + c_{r+1}^\dagger c_r$. Direct algebra gives $[\hat A_0, [\hat A_0, \hat A_1]] = \hat A_1$ (Fock norm $1$, two colors $\Rightarrow 2x^3$) and $[\hat A_0 + \hat A_2, [\hat A_0 + \hat A_2, \hat A_1]] = 2(c_1^\dagger c_2 + c_2^\dagger c_1 - c_0^\dagger c_3 - c_3^\dagger c_0)$, whose single-particle eigenvalues are $\{-2,-2,+2,+2\}$ (max Fock eigenvalue $4$ per color, two colors $\Rightarrow 8x^3$).

**(d)** Set $\hat D_r \coloneq \frac{\hat N_L(r)+1}{2}$, which is diagonal with $\frac{1}{2} \le \hat D_r \le \frac{\Lambda+1}{2}$ on $\operatorname{Im}(\Pi_\Lambda)$ and satisfies $\hat h_{E,\Lambda}(r) = \hat D_r^2 - \frac{1}{4}$. Because $\hat A_r$ raises $\hat D_r$ by $+\frac{1}{2}$, setting $\tilde h_r \coloneq 2[\hat D_r, \hat h_{I,\Lambda}(r)] = \hat A_r - \hat A_r^\dagger = -i U_{\pi/2}^{(r)}\hat h_{I,\Lambda}(r)U_{\pi/2}^{(r)\dagger}$ (so $\|\tilde h_r\|_{\rm op} = \|\hat h_{I,\Lambda}(r)\|_{\rm op} \le 2x$) and $2[\hat D_r, \tilde h_r] = \hat h_{I,\Lambda}(r)$, we obtain:
1. $[\hat h_{E,\Lambda}(r), \hat h_{I,\Lambda}(r)] = \frac{1}{2}(\hat D_r\tilde h_r + \tilde h_r\hat D_r)$, so norm $\le \|\hat D_r\|\,\|\tilde h_r\| \le (\Lambda+1)x$.
2. $[\hat h_{E,\Lambda}(r), [\hat h_{E,\Lambda}(r), \hat h_{I,\Lambda}(r)]] = \frac{1}{4}(\hat D_r^2\hat h_{I,\Lambda}(r) + 2\hat D_r\hat h_{I,\Lambda}(r)\hat D_r + \hat h_{I,\Lambda}(r)\hat D_r^2)$, so norm $\le \|\hat D_r\|^2\|\hat h_{I,\Lambda}(r)\| \le \frac{(\Lambda+1)^2}{2}x$.
3. Replacing $\hat h_{I,\Lambda}(r)$ by $[\hat H_M, \hat h_{I,\Lambda}(r)]$ (which also changes $\hat N_L(r)$ by $\pm 1$ and has norm $\le 4\mu x$) gives $\|[\hat h_{E,\Lambda}(r), [\hat H_M, \hat h_{I,\Lambda}(r)]]\|_{\rm op} \le 2(\Lambda+1)\mu x$.
4. Using $[\hat h_{I,\Lambda}(r), \hat D_r] = -\frac{1}{2}\tilde h_r$ and $[\hat h_{I,\Lambda}(r), \tilde h_r] = -2[\hat A_r, \hat A_r^\dagger]$,
$$[\hat h_{I,\Lambda}(r), [\hat h_{I,\Lambda}(r), \hat h_{E,\Lambda}(r)]] = \hat D_r[\hat A_r, \hat A_r^\dagger] + [\hat A_r, \hat A_r^\dagger]\hat D_r + \frac{1}{2}\tilde h_r^2,$$
whose norm is $\le 2\|\hat D_r\|\cdot 4x^2 + \frac{1}{2}(2x)^2 = (4\Lambda+6)x^2$.
5. Because $\hat h_{I,\Lambda}(r+1)$ commutes with both $\hat D_r$ and $U_{\pi/2}^{(r)}$, $[\hat h_{I,\Lambda}(r+1), [\hat h_{E,\Lambda}(r), \hat h_{I,\Lambda}(r)]] = \frac{1}{2}(\hat D_r[\hat h_{I,\Lambda}(r+1), \tilde h_r] + [\hat h_{I,\Lambda}(r+1), \tilde h_r]\hat D_r)$, whose norm is $\le \|\hat D_r\|\,\|[\hat h_{I,\Lambda}(r+1), \hat h_{I,\Lambda}(r)]\| \le (\Lambda+1)x^2$. $\blacksquare$

*Numerical verification (`verify.py`, Check 2):* Exact dimensions verified for $N \in \{2,4,6,8,10\}$ and $\Lambda \in \{1,\dots,5\}$; exact Kogut–Susskind $\leftrightarrow$ LSH spectral equivalence verified to $2.220\times 10^{-15}$ ($N=2$) and $9.243\times 10^{-15}$ ($N=4$, explicit 20-state Clebsch–Gordan singlet projection); every bond and commutator norm bound verified exhaustively across all sectors for $\Lambda \le 5$ (2-site), $\Lambda \le 3$ (3-site), and $\Lambda \le 2$ (4-site).

---

## 3. Theorem 2 — Exponential-Moment Electric-Flux Truncation Bound

**Theorem 2.** Let $\lvert\psi_0\rangle \in \mathcal H_{\rm phys}$ be a unit vector with $N_L(r) \le \Lambda_{0,r}$ on every link $r \in \{0,\dots,N-2\}$, and set $\Lambda_0 = \max_r \Lambda_{0,r}$. Let $\Lambda \ge \Lambda_0$ and $\tilde t \ge 0$, and write $\rho(s) \coloneq 2xs$ (in physical units, $\rho(\tilde t) = gt/(ga)$). Define for $d > 0$ and $\rho \ge 0$:
$$\Phi(d, \rho) \coloneq \begin{cases} \left(\dfrac{\rho}{d + \sqrt{d^2 - \rho^2}}\right)^{2d} e^{2\sqrt{d^2 - \rho^2}}, & 0 \le \rho < d,\\ 1, & \rho \ge d. \end{cases}$$
Then:
1. **(State leakage, uniform in volume $N$, mass $\mu$, and any cutoff $M > \Lambda$):** For every finite $M > \Lambda$ (and in the $M \to \infty$ strong limit), with $\lvert\psi_M(\tilde t)\rangle = e^{-i\hat{\tilde H}_M \tilde t}\lvert\psi_0\rangle$,
$$\mathbb P_{M,\tilde t}\bigl(\hat N_L(r) \ge \Lambda + 1\bigr) \le \Phi(\Lambda + 1 - \Lambda_{0,r},\, 2x\tilde t) \le \left(\frac{e x \tilde t}{\Lambda + 1 - \Lambda_{0,r}}\right)^{2(\Lambda + 1 - \Lambda_{0,r})}$$
(the second inequality holding for $\Lambda + 1 - \Lambda_{0,r} > 2x\tilde t$).
2. **(Unitary Hamiltonian-truncation error):** For every finite $M > \Lambda \ge \Lambda_0 + 1$, letting $d_r = \Lambda - \Lambda_{0,r} \ge 1$,
$$\bigl\|\bigl(e^{-i\hat{\tilde H}_M \tilde t} - e^{-i\hat{\tilde H}_\Lambda \tilde t}\bigr)\lvert\psi_0\rangle\bigr\| \le 2x \sum_{r=0}^{N-2}\int_0^{\tilde t} \sqrt{\Phi(d_r,\, 2xs)}\,ds \le 2x\tilde t \sum_{r=0}^{N-2}\frac{1}{d_r+1}\left(\frac{e x \tilde t}{d_r}\right)^{d_r}$$
(with the second inequality holding whenever $d_r > 2x\tilde t$ for all $r$). Moreover, $\rho \mapsto \Phi(d,\rho)$ is strictly increasing on $[0, d)$, so any upper Riemann sum yields a certified tighter enclosure.

### Proof

Fix a link $r$ and any finite cutoff $M \ge \Lambda$ (so all operators below are bounded on the finite-dimensional space $\operatorname{Im}(\Pi_M)$). Because $\hat H_E$, $\hat H_M$, and every $\hat h'_I(s)$ with $s \neq r$ commute with $\hat N_L(r)$ (and $\Pi_M$ commutes with $\hat N_L(r)$), for any $\theta > 0$ we have $[\hat{\tilde H}_M, e^{\theta\hat N_L(r)}] = [\hat h_{I,M}(r), e^{\theta\hat N_L(r)}]$. Setting $f_\theta(s) \coloneq \langle\psi_M(s)|e^{\theta\hat N_L(r)}|\psi_M(s)\rangle$ and using $\hat h_{I,M}(r) = \hat A_{r,M} + \hat A_{r,M}^\dagger$ ($\Delta N_L(r) = \pm 1$),
$$\frac{df_\theta}{ds} = i\langle\psi_M(s)|[\hat h_{I,M}(r), e^{\theta\hat N_L(r)}]|\psi_M(s)\rangle = 2\sinh(\theta/2)\,\langle e^{\theta\hat N_L(r)/2}\psi_M(s)|(-i)(\hat A_{r,M} - \hat A_{r,M}^\dagger)|e^{\theta\hat N_L(r)/2}\psi_M(s)\rangle.$$
By Theorem 1(b.2), $\|-i(\hat A_{r,M} - \hat A_{r,M}^\dagger)\|_{\rm op} = \|\hat h_{I,M}(r)\|_{\rm op} \le 2x$, so $\frac{df_\theta}{ds} \le 4x\sinh(\theta/2)\,f_\theta(s)$. Grönwall's inequality with $f_\theta(0) \le e^{\theta\Lambda_{0,r}}$ yields
$$f_\theta(\tilde t) \le e^{\theta\Lambda_{0,r} + 4x\tilde t\sinh(\theta/2)}.$$
Writing $\theta = 2\eta > 0$ and applying Markov's inequality gives, for any integer $d \ge 1$,
$$\mathbb P_{M,\tilde t}\bigl(\hat N_L(r) \ge \Lambda_{0,r}+d\bigr) \le \inf_{\eta > 0} e^{-2\eta d + 2\rho(\tilde t)\sinh\eta}.$$
For $0 < \rho < d$, the unique minimizer satisfies $\cosh\eta^* = d/\rho$, $\sinh\eta^* = \sqrt{d^2/\rho^2 - 1}$, $e^{-\eta^*} = \rho/(d+\sqrt{d^2-\rho^2})$, giving $\Phi(d,\rho)$. Setting $u = \sqrt{1 - \rho^2/d^2} \in (0,1)$, the function $u \mapsto e^u/(1+u)$ has derivative $ue^u/(1+u)^2 \ge 0$ on $[0,1]$, hence $e^u/(1+u) \le e/2$, so $\Phi(d,\rho) = \bigl(\frac{\rho}{d}\frac{e^u}{1+u}\bigr)^{2d} \le \bigl(\frac{e\rho}{2d}\bigr)^{2d} = \bigl(\frac{ex\tilde t}{d}\bigr)^{2d}$. By the envelope theorem, $\frac{\partial}{\partial\rho}\ln\Phi(d,\rho) = 2\sinh\eta^*(\rho) > 0$ on $(0,d)$, proving strict monotonicity. For $\rho \ge d$ the trivial bound $1$ applies.

For part (2), Duhamel's formula on $\operatorname{Im}(\Pi_M)$ gives
$$\bigl(e^{-i\hat{\tilde H}_M\tilde t} - e^{-i\hat{\tilde H}_\Lambda\tilde t}\bigr)\lvert\psi_0\rangle = -i\int_0^{\tilde t} e^{-i\hat{\tilde H}_M(\tilde t-s)}(\hat{\tilde H}_M - \hat{\tilde H}_\Lambda)e^{-i\hat{\tilde H}_\Lambda s}\lvert\psi_0\rangle\,ds.$$
Since $\lvert\phi(s)\rangle \coloneq e^{-i\hat{\tilde H}_\Lambda s}\lvert\psi_0\rangle \in \operatorname{Im}(\Pi_\Lambda)$ and $\hat H_E, \hat H_M$ preserve $\operatorname{Im}(\Pi_\Lambda)$, we have $(\hat{\tilde H}_M - \hat{\tilde H}_\Lambda)\lvert\phi(s)\rangle = \sum_{r=0}^{N-2}\Pi_{N_L(r)=\Lambda+1}\hat A_{r,M}\Pi_{N_L(r)=\Lambda}\lvert\phi(s)\rangle$. By Theorem 1(b.2), $\|\Pi_{N_L(r)=\Lambda+1}\hat A_{r,M}\Pi_{N_L(r)=\Lambda}\|_{\rm op} \le \|\hat h_{I,M}(r)\|_{\rm op} \le 2x$. Applying part (1) to $\hat{\tilde H}_\Lambda$ (which obeys the same Grönwall inequality since $\Pi_\Lambda$ commutes with $\hat N_L(r)$) yields $\|\Pi_{N_L(r)=\Lambda}\lvert\phi(s)\rangle\| \le \sqrt{\Phi(\Lambda-\Lambda_{0,r}, 2xs)}$. Integrating over $s \in [0,\tilde t]$ gives the first bound, and $\int_0^{\tilde t}(exs/d)^d\,ds = \frac{\tilde t}{d+1}(ex\tilde t/d)^d$ gives the second. $\blacksquare$

**Comparison to Tong et al. (2022):** In `arXiv:2110.06942` (App. A `sec:motivating_examples`, `eq:U_SU(2)_properties`, and App. B `sec:common_structures`, giving $\chi = 16|\lambda_B| + 8|g_{GM}|$), bounding the four link matrix entries $\lVert U^{ll'}\rVert \le 1$ separately yields an interaction norm bound $4\times$ larger ($8x$ instead of $2x$), leading to a $2.0\times$–$3.14\times$ larger certified $\Lambda_{\min}$ at finite $(N, x, gt, \epsilon)$ (e.g., at $N=128, x=16, gt=8.0, \epsilon=10^{-3}$: $\Lambda_{\min} = 50$ vs. $157$, a $3.14\times$ reduction; verified in `check_output.txt`), and asymptotically a $4\times$ smaller leading coefficient in $x\tilde t$. Furthermore, $\Phi(d,\rho)$ matches the exact 1D tight-binding Bessel tail $|J_d(2x\tilde t)|^2 \sim \frac{1}{2\pi d}(ex\tilde t/d)^{2d}$ in both base $e$ and exponent $2d$.

**Honest caveat (continuum limit):** Because $x\tilde t = gt/(2ga)$, Theorem 2 (like Tong et al. 2022) ignores the quadratic Casimir barrier $\hat H_E = \sum_r \frac{1}{4}\hat N_L(r)(\hat N_L(r)+2)$ and therefore requires $\Lambda \propto (ga)^{-1}$ as $ga \to 0$ at fixed $gt$, which is much larger than the empirical $j_{\max}=5/2$ ($\Lambda=5$) sufficiency observed at $ga=0.25, gt=8$ in Gupta et al. (2026, App. H) (and in our $N=8$ quench below).

---

## 4. Theorem 3 — 1D Interaction-Picture Lieb–Robinson Boundary Bound

**Theorem 3.** Fix any finite cutoff $\Lambda \ge 1$ (the bound below is **independent of $\Lambda$ and $\mu = 2m\sqrt{x}/g$**). Let $\Omega = [a, b] \subseteq \{0,\dots,N-1\}$ be a contiguous sub-lattice, let $\hat H_\Omega$ retain all $\hat h'_E(r)$ and $\hat h'_M(r)$ and only those hopping terms $\hat h_{I,\Lambda}(r)$ with $r, r+1 \in \Omega$, and let $\hat O_{r_0}$ be any bounded operator supported strictly on link $r_0 \in \Omega$ (commuting with all $\hat h_{I,\Lambda}(s)$ for $s \neq r_0$ and with $\hat H_0 = \hat H_E + \hat H_M$, e.g., a link-flux projector or $\hat h_{E,\Lambda}(r_0)$). Let $\ell_L = r_0 - (a-1)$ (if $a > 0$) and $\ell_R = b - r_0$ (if $b < N-1$) be the bond distances from $r_0$ to the boundary links dropped in $\hat H_\Omega$, with $\ell = \min(\ell_L, \ell_R)$. Writing $\tau_{\tilde t}^H(\hat O) = e^{i\hat H\tilde t}\hat O e^{-i\hat H\tilde t}$, we have
$$\bigl\|\tau_{\tilde t}^{\hat{\tilde H}_\Lambda}(\hat O_{r_0}) - \tau_{\tilde t}^{\hat H_\Omega}(\hat O_{r_0})\bigr\|_{\rm op} \le 4x\,\|\hat O_{r_0}\|_{\rm op}\int_0^{\tilde t}\bigl(I_{\ell_L}(8xs) + I_{\ell_R}(8xs)\bigr)\,ds \le 8x\tilde t\,\|\hat O_{r_0}\|_{\rm op}\,I_\ell(8x\tilde t),$$
where $I_\ell$ is the modified Bessel function of the first kind (omitting the left or right term if $a=0$ or $b=N-1$, respectively).

### Proof

Pass to the interaction picture generated by $\hat H_0 = \hat H_{E,\Lambda} + \hat H_{M,\Lambda}$, setting $\hat h_r(s) \coloneq e^{i\hat H_0 s}\hat h_{I,\Lambda}(r)e^{-i\hat H_0 s}$ and $\hat H_I(s) = \sum_r \hat h_r(s)$. Because $\hat H_0$ is a sum of mutually commuting 1-local site and link terms (in the Kogut–Susskind basis), $\hat h_r(s)$ retains support $b_r = \{\text{site }r, \text{link }r, \text{site }r+1\}$ and obeys $\|\hat h_r(s)\|_{\rm op} = \|\hat h_{I,\Lambda}(r)\|_{\rm op} \le 2x$ for all $s$ (Theorem 1(b.2)), completely independent of $\mu$ and $\Lambda$. Moreover, $e^{i\hat H_0 t}\hat O_{r_0}e^{-i\hat H_0 t} = \hat O_{r_0}$.

Let $U(t,s)$ and $U_\Omega(t,s)$ denote the time-ordered interaction-picture propagators for $\hat H_I$ and $\hat H_{I,\Omega}$, and set $\tau_{t,s}^{I,\Omega}(\hat O) = U_\Omega(t,s)^\dagger \hat O U_\Omega(t,s)$. By Duhamel's identity,
$$\tau_{\tilde t}^I(\hat O_{r_0}) - \tau_{\tilde t}^{I,\Omega}(\hat O_{r_0}) = i\int_0^{\tilde t} U(s,0)^\dagger\Bigl[\sum_{r \in \partial\Omega}\hat h_r(s),\,\tau_{\tilde t, s}^{I,\Omega}(\hat O_{r_0})\Bigr]U(s,0)\,ds,$$
where $\partial\Omega \subseteq \{a-1, b\}$. For any $t_1 \in [0,\tilde t]$ and $u \in [0, t_1]$, set $\beta_{t_1, u}(\hat B) \coloneq U_\Omega(t_1, t_1 - u)\hat B U_\Omega(t_1, t_1 - u)^\dagger$. Since $\partial_u U_\Omega(t_1, t_1 - u) = -i U_\Omega(t_1, t_1 - u)\hat H_{I,\Omega}(t_1 - u)$, we have $\partial_u \beta_{t_1, u}(\hat B) = -i\,\beta_{t_1, u}\bigl([\hat H_{I,\Omega}(t_1 - u), \hat B]\bigr)$ with $\beta_{t_1, 0}(\hat B) = \hat B$. Define
$$\Phi(r, u) \coloneq \sup_{u \le t_1 \le \tilde t}\;\sup_{\|\hat B\|=1,\,\operatorname{supp}(\hat B)\subseteq b_r} \bigl\|\bigl[\beta_{t_1,u}(\hat B),\,\hat O_{r_0}\bigr]\bigr\|_{\rm op}.$$
For any bond $r$ and target $u_0 \in [0, t_1]$, pick $\hat B_r(u) = W_r(u)\hat B_r^{(0)}W_r(u)^\dagger$ where $\partial_u W_r = +i\hat h_r(t_1 - u)W_r$ (if $r\in\Omega$; $W_r = I$ if $r\in\partial\Omega$) and $\hat B_r^{(0)} = W_r(u_0)^\dagger \hat B W_r(u_0)$ so that $\hat B_r(u_0) = \hat B$ and $\|\hat B_r(u)\| = 1$, $\operatorname{supp}(\hat B_r(u)) \subseteq b_r$ for all $u$. Then the $r'=r$ term cancels identically, leaving
$$\partial_u\bigl[\beta_{t_1,u}(\hat B_r(u)),\,\hat O_{r_0}\bigr] = -i\sum_{\substack{r'\in\{r-1,r+1\}\\ r'\text{ in }\Omega}}\bigl[\beta_{t_1,u}([\hat h_{r'}(t_1-u),\,\hat B_r(u)]),\,\hat O_{r_0}\bigr].$$
By the Jacobi identity, $[[\hat P, \hat Q], \hat R] = [[\hat P, \hat R], \hat Q] + [\hat P, [\hat Q, \hat R]]$, the term $[\hat P, [\hat Q, \hat R]]$ with Hermitian $\hat K(u) = -\sum_{r'} \beta_{t_1,u}(\hat h_{r'}(t_1-u))$ generates a norm-preserving unitary conjugation (Nachtergaele & Sims 2006, Sec. 2). Integrating out this conjugation and using $\|\hat h_{r'}(t_1-u)\|_{\rm op} \le 2x$ yields
$$\Phi(r, u_0) \le \Phi(r, 0) + 4x\sum_{r'\in\{r-1,r+1\}\cap\Omega}\int_0^{u_0}\Phi(r', v)\,dv.$$
Note $\Phi(r, 0) \le 2\|\hat O_{r_0}\|_{\rm op}\,\delta_{r,r_0}$ because $\hat O_{r_0}$ lives strictly on link $r_0$. Extending the sum to all $r' \in \{r-1, r+1\} \subset \mathbb Z$ only enlarges the nonnegative kernel, so $\Phi(r, u)$ is dominated pointwise by the solution $\Psi(r, u)$ of $\partial_u \Psi(r, u) = 4x(\Psi(r-1,u)+\Psi(r+1,u))$, $\Psi(r,0) = 2\|\hat O_{r_0}\|_{\rm op}\delta_{r,r_0}$, which is exactly $\Psi(r, u) = 2\|\hat O_{r_0}\|_{\rm op}\,I_{|r-r_0|}(8xu)$. Finally, by unitarity, $\bigl\|[\hat h_r(s), \tau_{\tilde t,s}^{I,\Omega}(\hat O_{r_0})]\bigr\| = \bigl\|[\beta_{\tilde t, \tilde t-s}(\hat h_r(s)), \hat O_{r_0}]\bigr\| \le 2x\,\Phi(r, \tilde t - s) \le 4x\|\hat O_{r_0}\|_{\rm op}\,I_{|r-r_0|}(8x(\tilde t - s))$. Substituting $u = \tilde t - s$ into the Duhamel integral and using monotonicity of $I_\ell$ completes the proof. $\blacksquare$

*Continuum scaling:* Because $8x\tilde t = 4gt/(ga)$, the asymptotic Bessel transition occurs at $\ell \sim 2e\,gt/(ga)$, i.e., a **fixed physical buffer length** $gL_{\rm buf} = \ell\,ga \approx 2e\,gt \approx 5.437\,gt$ independent of $ga \to 0$, $m/g$, and $\Lambda$ (certified in `check_output.txt`: at $gt=8.0, ga=0.10, \epsilon=10^{-3}$, $\ell_{\min}=490$, $gL_{\rm buf}/gt = 6.125$). Note that for the unbounded observable $\hat h'_E(r_0)$, one applies Theorem 3 to a capped/projected local observable (e.g., $\Pi_{N_L(r_0)=k}$ or $\hat h_{E,\Lambda}(r_0)$) combined with Theorem 2.

---

## 5. Theorem 4 — Even–Odd Second-Order Suzuki–Trotter Bounds and Joint Error Budget

Let $N \ge 2$ be even, $\Lambda \ge 1$, $M_e = N/2$ even bonds ($r \in \{0,2,\dots,N-2\}$), $M_o = N/2 - 1$ odd bonds ($r \in \{1,3,\dots,N-3\}$), $\hat H_{0,\Lambda} = \hat H_{E,\Lambda} + \hat H_{M,\Lambda}$, $\hat H_{Ie} = \sum_{r\text{ even}}\hat h_{I,\Lambda}(r)$, and $\hat H_{Io} = \sum_{r\text{ odd}}\hat h_{I,\Lambda}(r)$. Define the symmetric even–odd product formula
$$V_2^{\rm eo}(\delta\tilde t) \coloneq e^{-i\frac{\delta\tilde t}{2}\hat H_{0,\Lambda}}\,e^{-i\frac{\delta\tilde t}{2}\hat H_{Ie}}\,e^{-i\delta\tilde t\hat H_{Io}}\,e^{-i\frac{\delta\tilde t}{2}\hat H_{Ie}}\,e^{-i\frac{\delta\tilde t}{2}\hat H_{0,\Lambda}},$$
and the SVD-split variant $V_2^{\rm eo,split}(\delta\tilde t)$ obtained by ordering the five mutually-commuting layers $\bigl(\hat H_{0,\Lambda},\, \hat A_{e1},\, \hat A_{e2},\, \hat A_{o1},\, \hat A_{o2}\bigr)$ where $\hat A_{ej} = x\sum_{r\text{ even}}\hat h^{(j)}_\Lambda(r)$ and $\hat A_{oj} = x\sum_{r\text{ odd}}\hat h^{(j)}_\Lambda(r)$ (so each sub-exponential matches the exact diagonalized SVD gate of Davoudi, Shaw & Stryker 2023 and Kaji et al. 2026, Sec. II.A `eq:uhu`, `eq:uhu2`, `eq: svd-unitary 1`, `eq: svd-unitary 2`).

**Theorem 4.** For all even $N \ge 2$, $\Lambda \ge 1$, $x > 0$, $\mu \ge 0$, $\tilde t \ge 0$, and $s \in \mathbb Z_{\ge 1}$:

**(a) Unsplit even–odd formula:** $\bigl\|V_2^{\rm eo}(\tilde t/s)^s - e^{-i\hat{\tilde H}_\Lambda \tilde t}\bigr\|_{\rm op} \le \dfrac{\tilde t^3}{s^2}\,\rho_N^{\rm eo}(x, \Lambda, \mu)$, where
$$\rho_N^{\rm eo}(x,\Lambda,\mu) = \frac{N-1}{12}x\!\left(\frac{\Lambda+1}{2}+2\mu\right)^{\!2} + \frac{x^2}{12}\Bigl[(N-1)(4\Lambda+6+8\mu) + 2(N-2)(\Lambda+1+4\mu)\Bigr] + C_N^{\rm un}\,x^3,$$
with $C_2^{\rm un} = 0$ and, for $N \ge 4$,
$$C_N^{\rm un} = \frac{32(N/2-1)}{24} + \frac{16 + 32(N/2-2)}{12} = 2N - \frac{16}{3} < 2(N-1).$$

**(b) SVD-split even–odd formula:** $\bigl\|V_2^{\rm eo,split}(\tilde t/s)^s - e^{-i\hat{\tilde H}_\Lambda \tilde t}\bigr\|_{\rm op} \le \dfrac{\tilde t^3}{s^2}\,\rho_N^{\rm eo,split}(x, \Lambda, \mu)$, which has the exact same $\mathcal O(x)$ and $\mathcal O(x^2)$ terms as $\rho_N^{\rm eo}$ and replaces $C_N^{\rm un}$ by
$$C_2^{\rm sp} = \frac{\sqrt{2}}{2}, \qquad C_N^{\rm sp} = M_e\!\left(\frac{16+12\sqrt{2}}{24}+\frac{48+28\sqrt{2}}{12}+\frac{16+8\sqrt{2}}{24}+\frac{16+16\sqrt{2}}{12}\right) + M_o\!\left(\frac{4\sqrt{2}}{24}+\frac{4\sqrt{2}}{12}\right) \quad (N\ge 4).$$

**(c) Joint certified error budget:** For any target total error $\epsilon > 0$ and initial state $\lvert\psi_0\rangle \in \operatorname{Im}(\Pi_{\Lambda_0})$, choosing $\Lambda \ge \Lambda_0 + 1$ so the Duhamel bound of Theorem 2(2) is $\le \epsilon/2$ and $s = \bigl\lceil\sqrt{2\tilde t^3\rho_N^{\rm eo}(x,\Lambda,\mu)/\epsilon}\bigr\rceil$ (or $\rho_N^{\rm eo,split}$) guarantees
$$\bigl\|V_2^{\rm eo}(\tilde t/s)^s\lvert\psi_0\rangle - e^{-i\hat{\tilde H}_M\tilde t}\lvert\psi_0\rangle\bigr\| \le \epsilon \qquad (\forall\, M > \Lambda).$$

### Proof

Apply the second-order commutator error bound of Childs et al. (2021, *Phys. Rev. X* 11, 011020, Proposition "Tight error bound for the second-order Suzuki formula", `prefactor.tex`): for $H = \sum_{\gamma=1}^\Gamma H_\gamma$,
$$\bigl\|\mathscr S_2(\delta\tilde t) - e^{-i\delta\tilde t H}\bigr\|_{\rm op} \le \frac{\delta\tilde t^3}{12}\sum_{\gamma_1=1}^\Gamma\Bigl\|\Bigl[\sum_{\gamma_3>\gamma_1}H_{\gamma_3},\Bigl[\sum_{\gamma_2>\gamma_1}H_{\gamma_2},H_{\gamma_1}\Bigr]\Bigr]\Bigr\| + \frac{\delta\tilde t^3}{24}\sum_{\gamma_1=1}^\Gamma\Bigl\|\Bigl[H_{\gamma_1},\Bigl[H_{\gamma_1},\sum_{\gamma_2>\gamma_1}H_{\gamma_2}\Bigr]\Bigr]\Bigr\|,$$
together with subadditivity over $s$ steps ($\|\mathscr S_2(\tilde t/s)^s - e^{-i\tilde t H}\| \le s\cdot (\tilde t/s)^3(\cdots) = (\tilde t^3/s^2)(\cdots)$).

For both formulas, $\sum_{\gamma_2>1} H_{\gamma_2} = \hat H_{I,\Lambda} = \sum_{r=0}^{N-2}\hat h_{I,\Lambda}(r)$, so the $\gamma_1 = 1$ terms are identical:
- **$\frac{1}{24}\|[\hat H_0, [\hat H_0, \hat H_I]]\|$:** For each bond $r$, only $\hat h_{E,\Lambda}(r)+\hat h_M(r)+\hat h_M(r+1)$ acts nontrivially. Theorem 1(c,d) gives $\|[\hat H_0, [\hat H_0, \hat h_{I,\Lambda}(r)]]\| \le \bigl(\frac{(\Lambda+1)^2}{2} + 4(\Lambda+1)\mu + 8\mu^2\bigr)x = 2x\bigl(\frac{\Lambda+1}{2}+2\mu\bigr)^2$. Summing over $N-1$ bonds and dividing by $24$ yields the first term.
- **$\frac{1}{12}\|[\hat H_I, [\hat H_I, \hat H_0]]\|$:** Write $[\hat H_I, \hat H_0] = \sum_{r=0}^{N-2}[\hat h_{I,\Lambda}(r), \hat h_{E,\Lambda}(r) + \hat H_M]$. Commuting with $\hat h_{I,\Lambda}(s)$ vanishes for $|s-r|\ge 2$. The $s=r$ diagonal terms sum to $(N-1)(4\Lambda+6+8\mu)x^2$ by Theorem 1(c,d); the $s=r\pm 1$ neighbor terms ($\sum_r\deg(r) = 2(N-2)$ ordered pairs) sum to $2(N-2)(\Lambda+1+4\mu)x^2$ by Theorem 1(c,d). Dividing by $12$ yields the second term.
- **Unsplit $\gamma_1 = 2$ ($H_{Ie}$ vs. $H_{Io}$):** For $N=2$, $H_{Io}=0$, so $C_2^{\rm un}=0$. For $N\ge 4$, using Theorem 1(b.2,c) ($\|\hat h_{I,\Lambda}\| \le 2x$, $\|[\hat h_{I,\Lambda}(r), \hat h_{I,\Lambda}(r\pm 1)]\| \le 2x^2$):
  - Each of the $M_o = N/2-1$ odd bonds $r$ has two even neighbors $r\pm 1$; each commutator $[\hat h_{I,\Lambda}(r\pm 1), \hat h_{I,\Lambda}(r)]$ touches only the two even bonds $r-1, r+1$ (since $r\pm 3$ are disjoint from $\{r-1,r,r+1\}$ and $\{r,r+1,r+2\}$), giving at most $2\times 2\times(2\cdot 2x\cdot 2x^2) = 32x^3$ per odd bond in $\|[\hat H_{Ie}, [\hat H_{Ie}, \hat H_{Io}]]\|$.
  - Each of the $M_e - 2 = N/2 - 2$ interior even bonds contributes $\le 32x^3$, and each of the $2$ boundary even bonds ($r=0, N-2$) has only one odd neighbor and contributes $\le 8x^3$ in $\|[\hat H_{Io}, [\hat H_{Io}, \hat H_{Ie}]]\|$.
- **SVD-split $\gamma_1 = 2, 3, 4$ ($\hat A_{e1}, \hat A_{e2}, \hat A_{o1}, \hat A_{o2}$):** Write $\hat A_o = \hat A_{o1}+\hat A_{o2} = \sum_{r\text{ odd}}\hat h_{I,\Lambda}(r)$ (with $\|\hat h_{I,\Lambda}(r)\| \le 2x$!). Using Theorem 1(b.2,b.3) ($\|\hat h^{(j)}_\Lambda\| \le \sqrt{2}x$, $\|[\hat h^{(1)}_\Lambda(r), \hat h^{(2)}_\Lambda(r)]\| \le 2x^2$, $\|[\hat h^{(j)}_\Lambda(r), \hat h_{I,\Lambda}(r\pm 1)]\| \le (\sqrt{2}+1)x^2$):
  - $\gamma_1=2$ ($\hat A_{e1}$ vs. $\hat A_{e2}+\hat A_o$): For each even bond $r$, the $\frac{1}{24}$ sum has 1 on-bond term ($2\sqrt{2}\cdot 2 = 4\sqrt{2}$) and 4 neighbor-hit terms ($2\sqrt{2}(\sqrt{2}+1) = 4+2\sqrt{2}$ each), totaling $(16+12\sqrt{2})x^3$. The $\frac{1}{12}$ sum has: on-bond term hit by $\{\hat h^{(2)}(r), \hat h_I(r\pm 1)\}$ (norm $\le \sqrt{2}+4$, giving $2(\sqrt{2}+4)\cdot 2 = 16+4\sqrt{2}$), plus two neighbor terms each hit by $\{\hat h^{(2)}(r), \hat h^{(2)}(r\pm 2), \hat h_I(r-1), \hat h_I(r+1)\}$ (norm $\le 2\sqrt{2}+4$, giving $2(2\sqrt{2}+4)(\sqrt{2}+1) = 16+12\sqrt{2}$ each), totaling $(48+28\sqrt{2})x^3$.
  - $\gamma_1=3$ ($\hat A_{e2}$ vs. $\hat A_o$): Per even bond $r$, the $\frac{1}{24}$ sum has 4 neighbor hits of $4+2\sqrt{2}$, totaling $(16+8\sqrt{2})x^3$; the $\frac{1}{12}$ sum has 2 neighbor terms each hit by $\{\hat h_I(r-1), \hat h_I(r+1)\}$ (norm $\le 4$), giving $2\cdot 2\cdot 4(\sqrt{2}+1) = (16+16\sqrt{2})x^3$.
  - $\gamma_1=4$ ($\hat A_{o1}$ vs. $\hat A_{o2}$): Per odd bond $r$, only the on-bond pair overlaps, giving $4\sqrt{2}\,x^3$ in both sums.
  (At $N=2$, only the on-bond pair exists, giving $C_2^{\rm sp} = 4\sqrt{2}(\frac{1}{24}+\frac{1}{12}) = \sqrt{2}/2$.)

Part (c) follows immediately from the triangle inequality combining Theorem 2(2) and part (a) or (b). $\blacksquare$

**Certified comparison to Davoudi, Shaw & Stryker (2023):** Expanding the shifted apples-to-apples baseline $\rho^{\rm LSH}(x,\Lambda-1,\mu)$ (Davoudi, Shaw & Stryker 2023, Sec. "Loop-string-hadron formulation" & App. `app:commutators_LSH`, with $\Lambda = \Lambda_{\rm nl}+1$) against the asymptotic per-site prefactor $\rho^{\rm eo}_\infty(x,\Lambda,\mu)$ of Theorem 4(a) (and unshifted $\rho^{\rm LSH}(x,\Lambda,\mu)$ for reference):

| Monomial | DSS23 ($\Lambda-1$) | DSS23 ($\Lambda$) | Theorem 4(a) | Gain vs. ($\Lambda-1$) | Gain vs. ($\Lambda$) |
|---|---:|---:|---:|---:|---:|
| $x^3$ | $\frac{47\sqrt{2}}{3} \approx 22.156$ | $22.156$ | $2$ (untrunc.: $\frac{1}{2}$) | $11.08\times$ | $11.08\times$ |
| $\mu x^2$ | $\frac{25}{3} \approx 8.333$ | $8.333$ | $\frac{4}{3} \approx 1.333$ | $6.25\times$ | $6.25\times$ |
| $\Lambda x^2$ | $2$ | $2$ | $\frac{1}{2}$ | $4.00\times$ | $4.00\times$ |
| $x^2$ | $1$ | $3$ | $\frac{2}{3} \approx 0.667$ | $1.50\times$ | $4.50\times$ |
| $\mu^2 x$ | $\frac{5}{6\sqrt{2}} \approx 0.589$ | $0.589$ | $\frac{1}{3} \approx 0.333$ | $1.77\times$ | $1.77\times$ |
| $\Lambda\mu x$ | $\frac{1}{3\sqrt{2}} \approx 0.236$ | $0.236$ | $\frac{1}{6} \approx 0.167$ | $1.41\times$ | $1.41\times$ |
| $\Lambda^2 x$ | $\frac{1}{24\sqrt{2}} \approx 0.0295$ | $0.0295$ | $\frac{1}{48} \approx 0.0208$ | $1.41\times$ | $1.41\times$ |
| $\mu x$ | $\frac{1}{6\sqrt{2}} \approx 0.118$ | $0.354$ | $\frac{1}{6} \approx 0.167$ | $0.707\times$ | $2.12\times$ |
| $\Lambda x$ | $\frac{1}{24\sqrt{2}} \approx 0.0295$ | $0.0884$ | $\frac{1}{24} \approx 0.0417$ | $0.707\times$ | $2.12\times$ |
| $x$ | $\frac{1}{96\sqrt{2}} \approx 0.00737$ | $0.0663$ | $\frac{1}{48} \approx 0.0208$ | $0.354\times$ | $3.18\times$ |

Against the unshifted $\rho^{\rm LSH}(x,\Lambda,\mu)$, Theorem 4(a) strictly beats **all 10** monomials ($1.41\times$–$11.08\times$). Against the shifted apples-to-apples $\rho^{\rm LSH}(x,\Lambda-1,\mu)$, Theorem 4(a) strictly beats all **7 leading monomials** ($x^3, \mu x^2, \Lambda x^2, x^2, \mu^2 x, \Lambda\mu x, \Lambda^2 x$), while 3 subleading linear-in-$x$ monomials ($\mu x, \Lambda x, x$) are larger in Theorem 4(a). Writing $(\rho^{\rm LSH}(x,\Lambda-1,\mu) - \rho^{\rm eo}_\infty(x,\Lambda,\mu))/x = Ax^2 + Bx + C$, for all $x \ge 0.01$ and $\Lambda \ge 1$ the $\mu$- and $\Lambda$-linear coefficients are strictly positive, so the minimum over $(\Lambda \ge 1, \mu \ge 0)$ occurs at $(\Lambda=1, \mu=0)$, where `verify.py` certifies strict positivity for both Theorem 4(a) (`[0.00330686, 0.00330687] > 0`) and Theorem 4(b) (`[0.00281997, 0.00281998] > 0`); moreover for $\Lambda \ge 3$ it holds for all $x > 0$. Only at tiny $x < 0.009$ with $\Lambda \in \{1,2\}$ can shifted DSS23($\Lambda-1$) be smaller (e.g., $\Lambda=1, \mu=0, x=10^{-3}$: `[6.9313e-5, 6.9314e-5]` vs. `[8.4501e-5, 8.4503e-5]`, verified in `check_output.txt`). In the physical/continuum regime ($x \ge 1$), at $x=100, \Lambda=10, m/g=0.5$, Theorem 4(a) is **$10.57\times$ tighter** and the SVD-split Theorem 4(b) is **$3.29\times$ tighter** than DSS23. On exact matrix exponentials ($N=4,6$, $\Lambda=1,2$), Theorem 4(a) is within $3.9\times$–$6.5\times$ of the true spectral-norm error (and DSS23 is $11.12\times$–$21.82\times$ looser than Theorem 4(a)).

---

## 6. Audit of the Weak-Coupling Approximation in `arXiv:2602.18080`

In Ilčić et al. (2026, `arXiv:2602.18080`, "Approximations for weak coupling regime" & "Building the Quantum Circuit"), an incoming background flux $l_i \gg 1$ is introduced, and the AGL relation
$$n_l(r) = l_i - n_i(r)\bigl(1 - n_o(r)\bigr) + q(r), \qquad q(r) \coloneq \sum_{r'=0}^{r-1}\bigl(n_o(r') - n_i(r')\bigr),$$
is approximated by dropping $q(r)$ and setting the square-root ratios $\sqrt{n_l/(n_l+1)} \to 1$, $\sqrt{(n_l+1)/(n_l+2)} \to 1$, yielding $\hat H_I^{(\rm approx)}$ and $\hat H_E^{(\rm approx)} = \frac{g^2 a}{2}\bigl[N h_E^0 + \sum_{\{r'\}}(\frac{l_i}{2}+\frac{3}{4})\bigr]$ (where $\{r'\}$ denotes sites with $(n_i, n_o) = (0,1)$; note the preprint prints the prefactor `g^2 a/2` — a typo for the physical `g^2/(2a)` or dimensionless `1` — and omits the local $(1,0)$ term $-(\frac{l_i}{2}+\frac{1}{4})$ as well as $q(r)$; it also prints $(-1)^j$ for $(-1)^r$ in $\hat H_M^{(\rm approx)}$).

**Exact algebraic diagnosis:** Writing $Q_<(r) = \sum_{r'=0}^r (n_o(r') - n_i(r'))$, the exact dimensionless electric energy satisfies
$$\hat h'_E(r) = \frac{l_i}{2}\!\left(\frac{l_i}{2}+1\right) + \left(\frac{l_i}{2}+\frac{1}{2}\right)Q_<(r) + \frac{Q_<(r)^2}{4}.$$
Summing over $r=0,\dots,N-2$ produces a **nonlocal confining tilt** $\bigl(\frac{l_i}{2}+\frac{1}{2}\bigr)\sum_{s=0}^{N-2}(N-1-s)(n_o(s)-n_i(s))$ of magnitude $\Theta(l_i N)$. Therefore, while approximating $\hat H_I \to \hat H_I^{(\rm approx)}$ **converges** as $\mathcal O(1/l_i)$ (on $N=6, x=16, m/g=0.5, gt=1.0$: $\|\Delta \hat H_I\|/x$ drops from $1.71011$ at $l_i=1$ to $0.18571$ at $l_i=16$, and the $\hat H_I$-only **root (amplitude) infidelity** $1 - \sqrt{F} = 1 - |\langle\psi_{\rm ex}|\psi_{\rm app}\rangle|$ drops from $8.247\times 10^{-2}$ to $1.522\times 10^{-3}$), dropping $q(r)$ in $\hat H_E^{(\rm approx)}$ introduces an error that **diverges linearly in $l_i$**: using the literal printed $(0,1)$-only sum over $r=0,\dots,N-2$, $\operatorname{std}(\hat H_E - \hat H_E^{(\rm lit)})$ grows from $2.8374$ ($l_i=1$) to $26.1059$ ($l_i=16$), driving the full-evolution root infidelity $1-\sqrt{F}$ to $0.963085$ (standard infidelity $1-F = 0.998637$) at $l_i=16$ (`check_output.txt`, Check 6). Both alternative readings at $l_i=16$ show the same linear divergence: summing over $r=0,\dots,N-1$ gives $\operatorname{std}=28.0892$, and retaining the local $(1,0)$ term $-(l_i/2+1/4)$ (dropping only $q(r)$) gives $\operatorname{std}=24.0503$. (We also note two minor notation typos in the preprint source: the upper limit $r=N-1$ instead of $N-2$ in Eq. `HILSH`, and $L$ in place of $N$ in the Jordan–Wigner equation `ladders`.)

---

## 7. Complete Forensic Audit of the Exploratory PC-6251 Dataset (`audited_data.json.gz`)

The supplied exploratory dataset comprises 4 tasks $\times$ 2,048 rows $= 8,192$ rows (sanitized SHA-256: `4ed462dd50330872c87ed7bdca7ed23970e9838ac85a8ca55eb42ae136ca3c8c`). Inspecting the original solver shows it simulates **not** $(1+1)$D $\mathrm{SU}(2)$ gauge theory, but the **1D single-particle Fano–Anderson (Friedrichs–Lee) tight-binding chain**
$$H_{\rm toy} = g\lvert 0\rangle\langle 0\rvert - k\bigl(\lvert 0\rangle\langle 1\rvert + \lvert 1\rangle\langle 0\rvert\bigr) - \sum_{j=1}^{L-2}\bigl(\lvert j\rangle\langle j+1\rvert + \lvert j+1\rangle\langle j\rvert\bigr),$$
initialized at $\lvert 0\rangle$ with $L = 96 + 32t \in \{96,128,160,192\}$, $g \sim U[-2,2]$, $k \sim U[0.08,0.73]$, $T = 0.32L$, and second-order Strang splitting ($n = \lfloor 12T\rfloor$ and $2n$, fixed step $\Delta t \approx 1/24$).

**Exact analytical properties of the toy model (verified in Check 1):**
1. **Bound-state threshold and residue:** The self-energy of the semi-infinite chain is $\Sigma(z) = k^2(z - \operatorname{sgn}(z)\sqrt{z^2-4})/2$ for $|z|>2$. A discrete eigenstate splits outside the continuum band $[-2,2]$ if and only if $|g| > 2 - k^2$, with exact energy $E_b = \operatorname{sgn}(g)(y + y^{-1})$, $y = \bigl(|g|+\sqrt{g^2-4(1-k^2)}\bigr)/2 > 1$, residue $Z_b = |\langle b|0\rangle|^2 = (y^2-1)/(y^2-1+k^2)$, and persistent asymptotic survival $P(\infty) = Z_b^2 > 0$. Over the sampled box, the exact bound-state fraction is
$$\frac{1}{2\cdot 0.65}\int_{0.08}^{0.73} k^2\,dk = \frac{0.73^3 - 0.08^3}{3.9} \in [0.09961666666,\, 0.09961666667],$$
matching the observed $817/8192 = 9.9731\%$ (`task 0..3`: $201, 214, 200, 202$). Exact finite-$L$ eigenvalues and residues match $(E_b, Z_b)$ to $4.552\times 10^{-15}$.
2. **Step-doubling and unmonitored error:** Across 24 exact-diagonalization checks spanning all 4 tasks, $\max|p_{\rm sol}-p_{\rm ed}|/\text{time\_error} = 0.33860$ (matching the theoretical $1/3$ ratio of a second-order Strang scheme). Because $\Delta t \approx 1/24$ is held fixed as $T = 0.32L$ grows, `max_terr` grows linearly with $L$ ($1.412\times 10^{-3}, 1.626\times 10^{-3}, 1.836\times 10^{-3}, 2.062\times 10^{-3}$). Moreover, the solver reports no `time_error` for `separation`, whose observed error reaches $2.832\times 10^{-2}$ ($>13\times$ larger than `max_terr` on `probability`).
3. **Edge reflections:** Since the bulk hopping is $1$ ($v_{\max}=2$), at $T=0.32L$ the wavefront reaches $\approx 0.64L < L-1$. Observed boundary population is $\le 2.287\times 10^{-23}$, strictly below our certified tail bound $\Phi(95, 61.44) \in [1.58392\times 10^{-20}, 1.58393\times 10^{-20}]$. Norm error stays $\le 5.000\times 10^{-13}$, and `reference` is identically $0$.

**Conclusion of audit:** The exploratory job dataset contains **zero** $\mathrm{SU}(2)$ gauge-theory physics, electric-flux truncation, continuum limit, or hardware execution, and must not be cited as evidence for `PC-006251`.

---

## 8. Verified Literature Citations

Every arXiv URL returned HTTP `200`, and every journal DOI below was metadata-verified via the Crossref REST API:

1. **Kogut & Susskind (1975)**, *Hamiltonian formulation of Wilson's lattice gauge theories*, Phys. Rev. D **11**, 395–408, `doi:10.1103/PhysRevD.11.395`.
2. **Raychowdhury & Stryker (2020a)**, *Solving Gauss's law on digital quantum computers with loop-string-hadron digitization*, Phys. Rev. Research **2**, 033039, `doi:10.1103/PhysRevResearch.2.033039` ([arXiv:1812.07554](https://arxiv.org/abs/1812.07554)).
3. **Raychowdhury & Stryker (2020b)**, *Loop, string, and hadron dynamics in SU(2) Hamiltonian lattice gauge theories*, Phys. Rev. D **101**, 114502, `doi:10.1103/PhysRevD.101.114502` ([arXiv:1912.06133](https://arxiv.org/abs/1912.06133)).
4. **Nachtergaele & Sims (2006)**, *Lieb-Robinson Bounds and the Exponential Clustering Theorem*, Commun. Math. Phys. **265**, 119–130, `doi:10.1007/s00220-006-1556-1` (Sec. 2).
5. **Nachtergaele, Raz, Schlein & Sims (2008/2009)**, *Lieb-Robinson Bounds for Harmonic and Anharmonic Lattice Systems*, Commun. Math. Phys. **286**, 1073–1098, `doi:10.1007/s00220-008-0630-2` ([arXiv:0712.3820](https://arxiv.org/abs/0712.3820)).
6. **Childs, Su, Tran, Wiebe & Zhu (2021)**, *Theory of Trotter Error with Commutator Scaling*, Phys. Rev. X **11**, 011020, `doi:10.1103/PhysRevX.11.011020` ([arXiv:1912.08854](https://arxiv.org/abs/1912.08854), Proposition "Tight error bound for the second-order Suzuki formula", `prefactor.tex`).
7. **Tong, Albert, McClean, Preskill & Su (2022)**, *Provably accurate simulation of gauge theories and bosonic systems*, Quantum **6**, 816, `doi:10.22331/q-2022-09-22-816` ([arXiv:2110.06942](https://arxiv.org/abs/2110.06942), App. A `sec:motivating_examples` `eq:U_SU(2)_properties`, App. B `sec:common_structures`, `thm:long_time_bound2`, `thm:truncate_ham`, `lem:lieb_robinson_on_site`).
8. **Davoudi, Shaw & Stryker (2023)**, *General quantum algorithms for Hamiltonian simulation with applications to a non-Abelian lattice gauge theory*, Quantum **7**, 1213, `doi:10.22331/q-2023-12-20-1213` ([arXiv:2212.14030](https://arxiv.org/abs/2212.14030), Sec. "Loop-string-hadron formulation" & App. "Loop-string-hadron commutator bounds" `app:commutators_LSH`).
9. **Ilčić, Majumdar, Mathew, Ali, Earnest-Noble & Raychowdhury (2026)**, *Observation of Robust and Coherent Non-Abelian Hadron Dynamics on Noisy Quantum Processors*, [arXiv:2602.18080](https://arxiv.org/abs/2602.18080) (Secs. "LSH Hamiltonian", "Approximations for weak coupling regime", "Algorithm for QPU", "Building the Quantum Circuit").
10. **Gupta, Mathew, Kadam, Stryker, Bapat, Mueller, Davoudi & Raychowdhury (2026)**, *String-breaking statics and dynamics in a (1+1)D SU(2) lattice gauge theory*, [arXiv:2603.24698](https://arxiv.org/abs/2603.24698) (`eq:H_dimless`, `eq:HE_LSH`–`eq:HI_LSH`, App. A `eq:H_KS` & `eq:H_dimless-app`, App. B `eq:Spm-defs`–`eq:Spm-defs-cont`; Secs. III–IV; Apps. C, H).
11. **Kaji, Stryker, Iiyama, Nagano, Rinaldi, Bauer & Terashi (2026)**, *Trapped-ion quantum simulation of (1+1)D SU(2) lattice gauge theory via loop-string-hadron formulation*, [arXiv:2610.24091](https://arxiv.org/abs/2610.24091) (Sec. II.A, `eq:mass-term-LSH`, `eq:electric-term-LSH`, `eq:uhu`–`eq:uhu2`, `eq: svd-unitary 1`–`2`).
12. **Bauer et al. (2026)**, *Quantum Simulation of Hadronization: From String Breaking to Event Generation*, [arXiv:2611.00214](https://arxiv.org/abs/2611.00214) (Sec. V `sec:challenges`, "Continuum extrapolation" & Table I `tab:resources`; Sec. VI `sec:program`, Table II `tab:milestones`).

---

## 9. Remaining Open Parts

This `partial_result` does **not** resolve:
1. A continuum-limit ($ga \to 0$) and thermodynamic-limit ($gL \to \infty$) extrapolation of real-time string-breaking flux profiles and separated-hadron probabilities at fixed physical $m/g$ and fixed physical initial string extent $g\ell$ (our exact sparse benchmarks reach $N \le 10$ only, which at $gL \ge 16$ cannot access $ga \ll 1$).
2. A truncation bound incorporating the quadratic Casimir barrier $\hat H_E = \sum_r j_r(j_r+1)$ to prove sub-linear scaling (e.g., $\mathcal O(\sqrt{\ln(1/ga)})$) in the continuum limit $ga \to 0$.
3. Fault-tolerant or error-mitigated quantum-hardware execution of the breaking string through the breakup time and beyond.
