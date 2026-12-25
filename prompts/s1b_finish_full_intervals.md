You are an expert computational mathematician working in `D:\AutoMath\pframe_intervals`.
Use 100% pure English in all code, comments, files, and output.

## Resume Mission (Step 1b): Finish Rigorous Full-Interval Verification for BOTH `E₇ + E₇*` ($4 < p < 6$) AND `R³` Icosahedron + Dodecahedron ($6 < p < 8$)

In Step 1, you ALREADY wrote `src/pfcore.py`, `src/pfcert.py`, `src/exact_checks.py`, `src/build_cells.py`, `src/verify_core.py`, `src/verify_e7_interval_4_6.py`, `src/verify_r3_interval_6_8.py`, `workspace/e7_baseline.json`, `workspace/r3_baseline.json`, `workspace/e7_cells.json`, `workspace/r3_cells.json`, AND `workspace/e7_4_6_bb_result.json` (`verified: True`, 18 cells, 3,821,046 boxes in 26.8s!!).

Now complete the final verification, negative controls, and reporting:
1. Run `src/verify_e7_interval_4_6.py` end-to-end (exact PSD of all blocks uniformly across ALL $p \in [4, 6]$ + global 4D interval B&B + uniform local contact Hessian certificates + exact algebraic contact equalities) and save full verified summary to `workspace/e7_4_6_verified.json`.
2. Run `src/verify_r3_interval_6_8.py` end-to-end (same complete rigorous interval-arithmetic proof uniformly across ALL $p \in [6, 8]$ for icosahedron + dodecahedron in $\mathbb{R}^3$!) and save full verified summary to `workspace/r3_6_8_verified.json`.
3. Run **hostile adversarial negative controls** on BOTH verifiers (e.g., shifting $E^*(p)$ upward by $+10^{-10}$, corrupting a block entry so an eigenvalue goes negative, dropping a contact point, corrupting an endpoint slope) and verify **100% of damaged certificates are rejected**! Record exact control results in `workspace/negative_controls.json`.
4. Write a crisp, brutally honest, self-contained technical report `workspace/interval_cert_report.md` summarizing:
   - Exact mathematical statement proved for ALL real $p \in (4, 6)$ ($E_7 + E_7^*$ in $\mathbb{R}^7$) and ALL real $p \in (6, 8)$ (icosahedron + dodecahedron in $\mathbb{R}^3$),
   - Exact definition of the projected continuous family $\theta(p)$, exact $p$-subinterval covers, exact block positivity margins, exact 4D B&B box counts and runtimes,
   - Any remaining caveats / exact assumptions (zero handwaving!),
   - All negative control outcomes, and readiness for Lean 4 formalization.
