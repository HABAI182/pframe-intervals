# Outward-Rounded Interval Certificates for the p-Frame Energy on Full Open Intervals

Computer-assisted outward-rounded interval-arithmetic verifiers (`mpmath.iv` 80-bit + Rust `f64` explicit outward rounding) certifying sharp three-point positive definite kernels for three two-orbit minimizers of the $p$-frame energy across their entire open exponent intervals:

1. **$E_7 + E_7^*$ in $\mathbb{R}^7$ ($63 + 28$ lines), all real $p \in (4, 6)$**: 18 $p$-cells, `3,520,458` boxes (`0` unresolved), certified reduced-block eigenvalue lower bound `4.205e-05`, `279/279` damaged negative controls rejected (`3/3` undamaged accepted).
2. **Icosahedron + Dodecahedron in $\mathbb{R}^3$ ($6 + 10$ lines), all real $p \in (6, 8)$**: 16 $p$-cells, `5,682,510` boxes (`0` unresolved), certified reduced-block eigenvalue lower bound `3.146e-06`, `256/256` damaged negative controls rejected (`3/3` undamaged accepted).
3. **$E_6 + E_6^*$ in $\mathbb{R}^6$ ($36 + 27$ lines), all real $p \in (4, 6)$**: 20 $p$-cells (two pieces split at $p = 9/2$), `26,968,930` boxes (`0` unresolved), certified reduced-block eigenvalue lower bound `1.032e-06`, `412/412` damaged negative controls rejected (`20/20` undamaged accepted).

Total: **`36,171,898` branch-and-bound boxes (`0` unresolved)** and **`947/947` damaged certificates rejected (`26/26` undamaged accepted)**.

This repository is a companion to:

- **Preprint & Lean 4 formalizations (`E_7 + E_7*`, `E_6 + E_6*` at `p = 5`)**: [HABAI182/pframe-energy](https://github.com/HABAI182/pframe-energy)
- **Lean 4 formalization (icosahedron + dodecahedron at `p = 7`)**: [HABAI182/pframe-r3-p7](https://github.com/HABAI182/pframe-r3-p7)

## Reproducing the Verifications

```bash
cd src/bb
rustc --edition 2021 -C opt-level=3 -C target-cpu=native -o bb.exe main.rs
rustc --edition 2021 -C opt-level=2 --test -o bb_test.exe main.rs && ./bb_test.exe
cd ../..

python src/verify_e7_interval_4_6.py
python src/verify_r3_interval_6_8.py
python src/verify_e6_interval_4_6.py
python src/negative_controls.py E7 R3 E6
python src/block_margins.py E7
python src/block_margins.py R3
python src/block_margins.py E6
```

Verified outputs and frozen baseline inputs reside in `workspace/` (`*_baseline.json`, `*_cells.json`, `*_cert.json`, `*_verified.json`, `*_block_margins.json`, `negative_controls.json`, `e6_negative_controls.json`).

## Source SHA-256 Digests

```
773cece9bfdaa713627b635482279a9ab07e1d333ca9c10887cdeae70ab53ba1  src/pfcore.py
4a066990f96d78588310a32993ed62293a9bad62bd16f255b0fdd071401a95f3  src/pfcert.py
48f569713b1093fe9cab27e9746615910912e7a8062b37ff76d2657aa13aa655  src/exact_checks.py
b5228c5a04c1e3299e95b0e771039ee4271528b877fa55f005b5b1366dbc4b6  src/make_baseline.py
a4fa3f7f43099613fb51af1e602ff4a12e5199c2e36534df692f350661474ce4  src/build_cells.py
60a514e778be56d1f5475b2079c71b3c2e286c9aff70026b8b3189fa85fd5d34  src/export_bb.py
c3f10a13ac9dd81350bb2cc085edf25d743caad3e1c20acc055689ea433ab567  src/verify_core.py
97c0dec500f3c7d82f37327dd695e9932e3d500201da38d88c66c3dc717dcc21  src/bb/main.rs
feff0671e091e8bc808b824ff3d3287d52ef7fa41e3a18fd58e4a01f0911d2f0  src/bb/bb.exe
```

## Author & License

Bailian He, Zhejiang University (`hebailian@zju.edu.cn`, ORCID [0009-0001-2804-6161](https://orcid.org/0009-0001-2804-6161)).
Released under the MIT License (`LICENSE`).
