You are an expert computational mathematician and rigorous interval-certification engineer working in `D:\AutoMath\pframe_intervals`.
Use 100% pure English in all code, comments, files, and output.

## Mission (Step 2): Complete the Third Entire Open Row of the 2019 BGMPV $p$-Frame Energy Conjecture Table — `E₆ + E₆*` in $\mathbb{R}^6$ for ALL Real $p \in (4, 6)$!

In Step 1, you ALREADY completed and verified end-to-end (with `157 / 157` damaged negative controls rejected and `6 / 6` undamaged positive controls accepted, including padded `mpmath.iv` `exp`/`log` and exact Rust outward-rounded 4D B&B!):
- **Theorem A ($\mathbb{R}^7$, $E_7 + E_7^*$, ALL $p \in (4, 6)$)**: 18 $p$-cells, min block eig `4.40e-5`, `3,821,060` boxes, 0 unresolved, 254 s, `77/77` negative controls rejected.
- **Theorem B ($\mathbb{R}^3$, icosahedron + dodecahedron, ALL $p \in (6, 8)$)**: 16 $p$-cells, min block eig `3.14e-6`, `6,059,248` boxes, 0 unresolved, 378 s, `80/80` negative controls rejected.

Now **Channel R** (`D:\AutoMath\pframe_energy\workspace\duet_chanR_audit\`) JUST PROVED numerically against a stronger violation search that **`E₆ + E₆*` in $\mathbb{R}^6$ has NO phase transition near $p = 4^+$** and is covered across the ENTIRE closed interval $[4, 6]$ by two linear-in-$p$ kernels:
- `[4, 4.5]`: `min slack/h = 1.5e-5`, `min block eig = 1.9e-6`
- `[4.5, 6]`: `min slack/h = 9.6e-5`, `min block eig = 1.5e-5`
(All Channel R refitted solutions and scripts are archived in `D:\AutoMath\pframe_energy\workspace\duet_chanR_audit\pframe_audit.tar.bin`, plus `REPORT.md`, `TRANSFER.md`, `UNIQUENESS.md`!)

## Concrete Objectives

### Part 0 (MANDATORY FIRST — Apply ALL Channel V Hostile Referee Hardening Patches!):
Read `workspace/duet_chanV_audit/REPORT.md` and `workspace/duet_chanV_audit/duet_chanV_summary.md` FIRST!
Our independent hostile referee (Channel V) audited `src/bb/main.rs` and `src/verify_core.py` (`PASS_WITH_REPAIR`) and supplied exact surgical hardening patches that make the interval engine 100% bulletproof:
1. **Rust `src/bb/main.rs`**:
   - Ensure `trunc` / `T3::mul` / `axpy` NEVER silently drop `rem` (carry derivative remainders cleanly OR assert `t.rem == 0.` at entry to contact Hessian routines), assert tensor sizes in `axpy`, fix `dn0`/`up0` subnormal underflow-to-0 (`f64::MIN_POSITIVE` padding), assert finiteness everywhere, refuse main runs when `DAMAGE` env var is set!
2. **Python `src/verify_core.py` / `src/pfcore.py`**:
   - Forbid `python -O`, verify `lam_lower` odd last degree, bound the `theta(p)` solve error rigorously over the ENTIRE cell via `|Y * residual| / (1 - kappa)` (replacing 15-point sampling!), include the exact integral remainder bound for `G_p(t)` (`<= 2.2e-26` at degree 12), handle one-sided Hessian boxes on zero-coordinate classes for E7's `|u|^3, |u|^5` terms, assert closed cube lies in contact box shrunk by centre error, use exact `m(p)` at boundary contacts, and avoid `H/(qr)` division via `w1 - 8/11 = r*d` (E7) and `w1 - 5/14 = q*r*d` (R^3)!
3. Recompile `src/bb/main.rs` and RE-RUN `verify_e7_interval_4_6.py` + `verify_r3_interval_6_8.py` + negative controls under the hardened engine so ALL THREE theorems (A, B, AND C) are certified by the exact same 100%-hardened verifier!

### Part 1 (Theorem C — Close ALL of $p \in (4, 6)$ for `E₆ + E₆*` in $\mathbb{R}^6$!):
1. Unpack Channel R's `pframe_audit.tar.bin` into `source_chanR/` and inspect the refitted `E₆ + E₆*` kernels on `[4, 4.5]` and `[4.5, 6]` (and exact formulas: `A = (1 + 20*2^(-p))/36`, `B = (1 + 16*4^(-p) + 10*2^(-p))/27`, `C = (4/9)*(3/8)^(p/2)`).
2. Adapt your ALREADY-AUDITED Step 1 engine (`src/pfcore.py`, `src/pfcert.py`, `src/verify_core.py`, `src/bb/main.rs` — keeping the padded `mpmath.iv` `exp`/`log`, exact 1-ulp irrational boundary shift handling, exact Bernstein form in $p$, exact nullspace elimination $H(p)$ & rigorous projected family $\theta(p)$) to build:
   - `src/verify_e6_interval_4_6.py`
   - `workspace/e6_baseline.json`, `workspace/e6_cells.json`, `workspace/e6_4_6_cert.json`, `workspace/e6_4_6_verified.json`
3. Run `src/verify_e6_interval_4_6.py` end-to-end across ALL $p$-cells covering ALL of $[4, 6]$ (splitting finely near $p = 4$ if needed, e.g. width `1/16` or `1/32` on `[4, 4.5]` and `1/8` on `[4.5, 6]`, with separate baselines on `[4, 4.5]` and `[4.5, 6]` just like your piecewise E7 cell `[95/16, 6]`!):
   - Certify strictly positive reduced block eigenvalues on EVERY cell across ALL of `[4, 6]` (via Bernstein form + interval $LDL^T$ in padded `mpmath.iv`, exact truncated geometric series for $1/q$ and $1/r$)!
   - Certify global nonnegativity of $F_p / (qr) \ge 0$ on EVERY cell and BOTH sign sectors via your Rust outward-rounded 4D B&B engine + uniform local Hessian contact certificates!
   - Certify $0 < w_1(p) < 1$ across all of $(4, 6)$!
4. Run **hostile adversarial negative controls** on `verify_e6_interval_4_6.py` (every cell + block/energy/contact perturbations) and confirm **100% of damaged certificates are rejected** + **100% of undamaged controls accepted**! Save to `workspace/e6_negative_controls.json`.
5. Update `workspace/interval_cert_report.md` with **Theorem C ($m = 6$, $E_6 + E_6^*$, ALL real $p \in (4, 6)$)** alongside Theorems A & B — closing ALL THREE OPEN ROWS of the 2019 BGMPV conjecture table!
   - Also keep note of exact background citation for our upcoming unified paper: Daniel Riley, *"A Sufficient Condition for Minimizing the Energy of Configurations on $S^1$ with an Application to the $p$-Frame Potentials"*, arXiv:2612.29816 (Dec 2026).
