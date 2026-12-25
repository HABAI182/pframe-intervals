You are an expert computational mathematician and rigorous interval-certification engineer working in `D:\AutoMath\pframe_intervals`.
Use 100% pure English in all code, comments, files, and output.

## Mission: Exact Rational/Algebraic Rounding + Rigorous Interval-Arithmetic Proof of ENTIRE OPEN INTERVALS of the 2019 BGMPV $p$-Frame Energy Conjecture Table

In `source_chanO/` you have Channel O's breakthrough discovery (`REPORT.md`, `README.txt`, and `pframe_intervals/` containing `sdp.py`, `verify.py`, `fdual.py`, `joint_E7_7_14_2_J2_0_2r5.npz`, `joint_R3_8_18_0_J2_0_2.npz`, etc.):
- Using the exact decomposition for $p \in (a, a+2)$ with $q = p - a$, $r = a + 2 - p$:
  $$|t|^p = \frac{r}{2} |t|^a + \frac{q}{2} |t|^{a+2} + q r \, G_p(t),$$
  Channel O found numerically that:
  1. **$\mathbb{R}^7$, $E_7 + E_7^*$ (91 lines), ENTIRE interval $4 < p < 6$ (`a = 4`)**: a SINGLE 3-point kernel linear in $p$ stays strictly positive on ALL of $4 \le p \le 6$ (including BOTH singular endpoints $p \to 4^+$ and $p \to 6^-$!) with huge margin (`min slack/h = 2.4e-4`, `min block eig = 1.3e-4`)!
  2. **$\mathbb{R}^3$, icosahedron + dodecahedron (16 lines), ENTIRE interval $6 < p < 8$ (`a = 6`)**: a SINGLE 3-point kernel linear in $p$ stays strictly positive on ALL of $6 \le p \le 8$ (both endpoints included!) with `min slack/h = 9.8e-5`, `min block eig = 1.1e-5`!

## Your Concrete Goals (Strict Mathematical Rigor — ZERO Floating-Point Claims!)

Prioritize **Target 1 ($E_7 + E_7^*$ on ALL $p \in (4, 6)$)** FIRST (Channel O explicitly recommended certifying $E_7$ first because its inner products are simpler and its margins are 2.5x larger!), and then **Target 2 ($\mathbb{R}^3$ icosahedron + dodecahedron on ALL $p \in (6, 8)$)**!

### Phase 1: Inspect & Verify Channel O's Uniform Formulation & Saved Kernels
1. Read `source_chanO/REPORT.md`, `source_chanO/README.txt`, `source_chanO/pframe_intervals/verify.py`, and `source_chanO/pframe_intervals/sdp.py`.
2. Independently verify the EXACT analytic identity $|t|^p = \frac{r}{2}|t|^a + \frac{q}{2}|t|^{a+2} + q r G_p(t)$, the exact 2-point certificate $K_{0,p}$ (check exact positivity of its Gegenbauer coefficients on $p \in (4, 6)$ for $m = 7$ and $p \in (6, 8)$ for $m = 3$!), and the exact analytic formulas for $w_1(p)$ and $E^*(p)$!
3. Check a CRITICAL subtlety for exact certification across ALL real $p \in (4, 6)$:
   - Notice that $E^*(p) = \frac{A(p)B(p) - C(p)^2}{A(p) + B(p) - 2 C(p)}$ is a **TRANSCENDENTAL** function of $p$ (involving $2^{-p}, 3^{-p}, 3^{-p/2}$)!
   - How can a kernel $K_p$ satisfy **EXACT** equality on the 29 contact triples for EVERY real $p \in (4, 6)$?
   - Because for any fixed $p$, the forced equality & zero-gradient constraints at the finitely many contact triples form a **LINEAR system** $M \cdot \theta(p) = b(p)$ whose coefficient matrix $M$ is **CONSTANT (independent of $p$, purely rational/algebraic over $\mathbb{Q}(\sqrt{3})$!)**, while the RHS $b(p)$ is an explicit smooth/elementary function of $p$ (linear combination of $2^{-p}, 3^{-p}, 3^{-p/2}$ and $E^*(p)$)!
   - THEREFORE, if we fix ONE exact rational right-inverse $M^+$ of $M$, then ANY baseline kernel $\theta_0(p) = (1 - \tau) \theta_{\mathrm{left}} + \tau \theta_{\mathrm{right}}$ ($\tau = (p-4)/2 \in [0, 1]$) projected via $\theta(p) = \theta_0(p) + M^+ (b(p) - M \theta_0(p))$ satisfies ALL forced contact equalities and zero-gradient conditions **IDENTICALLY FOR EVERY REAL $p \in (4, 6)$**!!
   - Check whether the exact projected family $\theta(p)$:
     (a) keeps EVERY block $A_k(p) + \frac{1}{qr} K_{0,p,k} \succeq 0$ strictly positive definite on the complement of the exact nullspace for ALL $p \in [4, 6]$ (certifiable by 1D interval arithmetic in $p$ over a small number of subintervals of $[4, 6]$!);
     (b) keeps the 4-variable slack $F(p; u, v, w) / (qr) \ge 0$ globally on $[4, 6] \times [0, 1]^3$ (certifiable by 4D interval branch-and-bound in $(p, u, v, w)$ + exact local Taylor/Hessian certificates around the 29 contact triples uniformly in $p \in [4, 6]$!).

### Phase 2: Build & Run Complete Rigorous Interval-Arithmetic Proof for ALL $p \in (4, 6)$ ($E_7 + E_7^*$ in $\mathbb{R}^7$)!
1. Construct the exact rational/algebraic $\theta_{\mathrm{left}}$, $\theta_{\mathrm{right}}$, and exact right-inverse $M^+$ (so there is ZERO floating-point ambiguity in the definition of the continuous family $K_p$ for all $p \in (4, 6)$!).
2. Write an **independent, rigorous interval-arithmetic verifier** `src/verify_e7_interval_4_6.py` (using `mpmath.iv` with outward rounding — NO floating-point shortcuts!) that proves WITH 100% MATHEMATICAL RIGOR:
   - Exact PSD of every block across ALL $p \in (4, 6)$ (checking the Schur-complement / scaled block positivity over a finite cover of $p \in [4, 6]$, including exact endpoint behavior at $p \to 4^+$ and $p \to 6^-$!).
   - Rigorous global nonnegativity of the reduced slack $\tilde{F}(p; u, v, w) \ge 0$ for ALL $(p, u, v, w) \in [4, 6] \times [0, 1]^3$ (both sign sectors), including uniform local quadratic/Hessian certificates around ALL 29 contact triples on ALL of $[4, 6]$!
   - Run **adversarial negative controls** (perturbing $E^*(p) + 10^{-12}$, perturbing a block eigenvalue negative, etc.) and confirm the verifier rejects ALL damaged certificates!
3. Save results to `workspace/e7_4_6_verified.json` and `workspace/e7_4_6_cert.json`!

### Phase 3 (If Phase 2 Succeeds with Time Remaining!): Repeat for $\mathbb{R}^3$, Icosahedron + Dodecahedron on ALL $p \in (6, 8)$!
- Same exact construction + rigorous interval-arithmetic proof for ALL $p \in (6, 8)$ (`src/verify_r3_interval_6_8.py`, `workspace/r3_6_8_verified.json`)!

### Deliverable
Write a crisp, thorough report `workspace/interval_cert_report.md` summarizing exact algebraic formulas, subinterval counts, 4D B&B box counts, runtime, negative controls, and Lean 4 formalization blueprint!
