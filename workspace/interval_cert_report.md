# Interval certificates for the p-frame energy on three whole open intervals

Status: the three verifiers ran end to end with one and the same hardened source tree (SHA-256 list in section 10) and returned `VERIFIED`. This is a **computer-assisted proof by outward-rounded interval arithmetic plus the hand arguments written out in section 3**. It is not a Lean proof, it has not been refereed by a person, and the engine has not been reimplemented by a second party.

## 1. What is proved

For a Borel probability measure mu on the sphere S^(m-1) put I_p(mu) = double integral of |x.y|^p. In all cases

    E(p) = (AB-C^2)/(A+B-2C),   w_1(p) = (B-C)/(A+B-2C),   0 < w_1(p) < 1,

and equality holds for the measure with total mass w_1(p) spread uniformly on the first set of lines and 1-w_1(p) on the second.

**Theorem A (m = 7, E7 + E7*, 63 + 28 lines).** For every real p with 4 < p < 6 and every mu on S^6, I_p(mu) >= E(p) with

    A = (1+32*2^(-p))/63,  B = (1+27*3^(-p))/28,  C = (3/7)*3^(-p/2).          w_1 in [0.72727, 0.75900]

**Theorem B (m = 3, icosahedron + dodecahedron, 6 + 10 lines).** For every real p with 6 < p < 8 and every mu on S^2, I_p(mu) >= E(p) with

    A = (1+5*5^(-p/2))/6,  B = (1+6*3^(-p)+3*(sqrt5/3)^p)/10,  C = (((5+2sqrt5)/15)^(p/2)+((5-2sqrt5)/15)^(p/2))/2.          w_1 in [0.35653, 0.35714]

**Theorem C (m = 6, E6 + E6*, 36 + 27 lines).** For every real p with 4 < p < 6 and every mu on S^5, I_p(mu) >= E(p) with

    A = (1+20*2^(-p))/36,  B = (1+16*4^(-p)+10*2^(-p))/27,  C = (4/9)*(3/8)^(p/2).          w_1 in [0.59999, 0.63386]

In particular there is no transition of the optimiser near p = 4 in R^6.

**Not proved here**
- **The 2019 table is not closed.** These are three complete rows. According to the audit of Channel V, Table 1 of arXiv:1908.00885 has ten rows that are not proved there; with A, B and C, seven stay open: R^3 with 11 points, R^4 with 11 and 24, R^5 with 16 and 41, R^6 with 22, R^8 with 36. The paper calls them conjectured optimisers of a table; it states no numbered conjecture for the table. (I could not open the paper in this session: web access was denied. Check both statements against the PDF.)
- Uniqueness of the minimiser is not certified here. On the sphere it is false (the mass of a line can be split between x and -x). For uniqueness of lines up to O(m), see the hand proofs in `source_chanR/.../UNIQUENESS.md`, which need a strict certificate; strictness of every block is certified here, strictness of F away from the contacts follows from the positive leaf bounds, but the combination was not written up or checked.
- The weights depend on p. The rational weights 8/11, 5/14, 3/5 are the design weights and are optimal only at the right ends (for R^3 at both ends).
- The end points p = 4, 6, 8.
- Priority or novelty. No literature search was possible in this session.

## 2. The certificate

Let a = 4 (A, C) or a = 6 (B), p = a+1+y, q = p-a = 1+y, r = a+2-p = 1-y, and

    |t|^p = (r/2)|t|^a + (q/2)|t|^(a+2) + q r G_p(t).

**Kernel.** For a pole z with u = x.z, v = y.z, t = x.y, the kernel is sum_k b_k(u)^T [q r A_k(p) + diag(kappa_n(p) gam_{n,k})] b_k(v) R_k(u,v,t). R_k is the reproducing kernel of degree-k harmonics on S^(m-2); the diagonal part is the exact two-point certificate, kappa_n = (r c_n(a) + q c_n(a+2))/6 with c_n(e) the Gegenbauer coefficients of |t|^e.

**Basis (correction of the previous report).** b_k contains the polynomials (1-u^2)^(k/2) C_(n-k)(u), n even, n <= N, and in cases A and C also the non-polynomial functions |u|^3, |u|^5 (and |u|^7 on [4,9/2] in case C) for even k, and u|u|^3, u|u|^5 (and u|u|^7) for odd k. The earlier entry "polynomial degree 14" for E7 was incomplete. F is therefore only C^2 across a zero coordinate. The engine works in the variables |u|, |v|, |w| >= 0 with a sign sector, so every tensor is a polynomial there and every contact box at a zero coordinate is one-sided, [0,r].

**Null vectors.** The moment vectors of the optimal measure must be annihilated by every block. With pivot rows J of the moment matrix V and H = V_I V_J^(-1), a block is [I;-H^T] X [I,-H], so it is positive semidefinite exactly when its reduced block X = A_II + diag(...) is.

**The projected family theta(p).** The forced equations are F = 0 and vanishing (tangential) gradient at every contact triple: M(p) theta = b(p), theta(p) = theta_0(p) + N [M(p) N]^(-1) (b(p) - M(p) theta_0(p)). theta_0 (polynomials in y, dyadic coefficients) and N (dyadic) are frozen in `*_baseline.json` and need not be trusted.

**Pieces.** Case C uses two different kernel bases: K=10, degree 22, three extra functions on [4,9/2], and K=7, degree 16, two extra functions on [9/2,6]. theta_0 comes from the refitted kernels of Channel R. Case A uses a second theta_0 on [95/16,6]. The proof is for each fixed p, so the pieces need not fit together.

**What is special in case C.** In block 10 the pairs (moment vector over E6, moment vector over E6*) have rank 5, but the weighted moment vectors have rank 4 for every weight. The reduction uses the weighted rank; "for every weight" is proved exactly (section 3, step 4).

## 3. Proof steps, and what checks each one

1. **Reduction.** If F_p(x,y,z) = avg|.|^p - E(p) - sum over 3 poles of K_p >= 0 for all unit triples and every block is PSD, integrate against mu^3: I_p(mu) - E(p) >= 0. *(hand)*
2. **Two-point part.** The addition formula for P_n, n <= a+2, is a polynomial identity. *(exact rationals on a grid exceeding the degree in every variable)*
3. **E(p) and w_1(p).** For an arbitrary symmetric P and M = (r/2)Ma+(q/2)Mb+q r P, the weights used satisfy both stationarity equations and equal the closed formulas of section 1. *(symbolic identity, sympy)* The code uses the cancelled form w_1 = w_0 + r d (A, C) or w_0 + q r d (B); nothing is divided by q r. The interval of w_1 over every closed cell lies in (0,1).
4. **Null vectors for all poles and all weights.** With r_k selected columns, the exact rank over Q(sqrt3), Q(sqrt6) or Q(sqrt5, sqrt((5+2sqrt5)/15)) of all weighted moment vectors is <= r_k at r_k+2 different rational weights. Every (r_k+1)-minor is a polynomial of degree <= r_k+1 in the weight, so all of them vanish identically. The pivot minor is nonzero on every cell by the solve certificate. Every pole of an orbit gives the same set of vectors up to sign *(exact finite check)*.
5. **Two omitted equations.** One value equation per orbit is dependent: for z in the support the weighted sum of F over (x,y) is 0, and each omitted class is seen from exactly one orbit, with multiplicities (480,432), (10,6), (180,160). *(hand + exact count)*
6. **theta(p) exists and is enclosed on the whole closed cell.** With a fixed matrix Y and an explicit polynomial yhat: kappa = |I - Y M N| < 1 on the cell, and |y - yhat| <= |Y residual|/(1-kappa), the residual being enclosed over the whole cell with all Taylor remainders. No sampling in p.
7. **Remainder in p.** The part of degree > 12 of G_p and its t-derivatives is bounded twice: by the explicit double series, and by G_p(t) = -L^2 * integral of t^(l0 a + l1(a+2) + l2 p) over the simplex. The larger of the two bounds is used, so one correct derivation suffices.
8. **Positive definiteness for all p in each closed cell.** Bernstein form in p, interval LDL^T of every coefficient matrix. Terms c/q, c/r at the ends: (i) truncated geometric series expanded at the right end of the cell, last degree odd, 1 - q T = ((h-q)/h)^(D+1) checked as an exact identity, one-sided and never exported to the engine; or (ii) the Schur form P = v R_LL + c > 0, S = R_HH - v R_HL P^(-1) R_LH > 0 with v = q or r, which is smooth up to the end and needs no truncation. Either is a proof. *(mpmath.iv, 80 bits)*
9. **F_p/(q r) >= 0.** Bernstein form of degree 12 in p gives 13 three-variable problems per cell and sign sector. Regions with Gram determinant < 0 are discarded. Elsewhere a second-order Taylor bound is used, optionally after subtracting (nonnegative multiplier) x (Gram determinant). *(Rust, f64 with explicit outward rounding)*
10. **Near contacts.** Value and gradient of F (of F - multiplier x det at boundary contacts) vanish at the exact contact by steps 5 and 6. Then either the Hessian is positive definite on the box, or (new) F = z^T Q(z) z with Q positive definite on the box. At (1,1,1) all three partial derivatives are negative on the box.

**The new local certificate (step 10).** Put y = x - (exact contact) and y = R z with an invertible float matrix R. By Taylor's formula every monomial of degree >= 3 can be booked on any entry of Q that it contains. A term K z_a^2 z_b on a direction a with small curvature eps goes to the off-diagonal entry as K z_a/2. Then positivity needs about (K z_a)^2/4 < (curvature of b) x eps, i.e. a radius of order sqrt(eps), where the Hessian test needs a radius of order eps. Without it at least five of the eight cells of [4,9/2] stayed unresolved at depth 20 next to the contacts (1,v,v).

**Coverage.** A sorted point u >= v >= w >= 0 lies in a closed dyadic cube with sorted indices, so skipping cubes with unsorted indices loses nothing. A cube is discarded as infeasible only if the upper bound of det is < 0 on the closed cube, and given to a contact only if the closed cube lies in the certified box shrunk by 4.5e-16, which exceeds the distance of the float centre from the exact contact. The list of contacts is not an assumption: a missing contact leaves unresolved boxes (tested for every contact).

## 4. Results

| | A: E7+E7*, R^7, 4<p<6 | B: icosa+dodeca, R^3, 6<p<8 | C: E6+E6*, R^6, 4<p<6 |
|---|---|---|---|
| p-cells | 18 | 16 | 20 |
| kernel basis (blocks 0..K, degree) | 7, 14 | 8, 18 | 10, 22; 7, 16 |
| exponents e of the extra functions (odd e: even k; even e: odd k) | [3, 4, 5, 6] | none | [3, 4, 5, 6, 7, 8]; [3, 4, 5, 6] |
| free parameters | 242 | 274 | 729; 299 |
| contact classes / forced equations | 20 / 42 | 24 / 62 | 21 / 46 |
| **certified lower bound of all reduced block eigenvalues** | **4.21e-05** | **3.15e-06** | **1.03e-06** |
| smallest LDL^T pivot | 5.05e-05 | 7.50e-06 | 1.64e-06 |
| blocks certified by the Schur form at an end cell | 7 | 13 | 12 |
| largest kappa in the solve for theta(p) (< 1 needed) | 0.581 | 0.0103 | 0.247 |
| largest kappa for the null vectors | 0.017 | 0.00026 | 0.0085 |
| largest radius of the theta(p) enclosure | 1.6e-15 | 2.5e-19 | 1.2e-16 |
| largest contact residual, whole cell | 7.6e-14 | 1.6e-16 | 9.6e-15 |
| certified range of w_1(p) | [0.72727, 0.75900] | [0.35653, 0.35714] | [0.59999, 0.63386] |
| three-variable problems | 468 | 416 | 520 |
| **branch-and-bound boxes** | **3,520,458** | **5,682,510** | **26,968,930** |
| unresolved boxes | 0 | 0 | 0 |
| deepest level (side 2^-level) | 13 | 14 | 20 |
| smallest leaf bound of F/(q r) | 7.5e-13 | 1.2e-13 | 2.0e-16 |
| smallest contact box half-width | 1.3e-03 | 1.1e-04 | 6.8e-05 |
| smallest boundary multiplier | 1.30e-03 | 2.76e-04 | 6.91e-05 |
| local certificates by quadratic form / all | 6,457 / 6,786 | 4,779 / 4,992 | 7,462 / 7,800 |
| cross-check points, largest width | 72, 3.5e-12 | 64, 1.5e-13 | 80, 2.0e-11 |
| wall time (s): total / cells / branch and bound | 522 / 453 / 55 | 729 / 602 / 124 | 639 / 511 / 118 |

Total: 36,171,898 boxes, none unresolved. Smallest certified eigenvalue bound per piece in case C: E6A 1.03e-06; E6B 9.57e-06.
Cells of case C: [4,65/16], [65/16,33/8], [33/8,67/16], [67/16,17/4], [17/4,69/16], [69/16,35/8], [35/8,71/16], [71/16,9/2], [9/2,37/8], [37/8,19/4], [19/4,39/8], [39/8,5], [5,41/8], [41/8,21/4], [21/4,43/8], [43/8,11/2], [11/2,45/8], [45/8,23/4], [23/4,47/8], [47/8,6].

The numbers for A and B replace those of the previous report (3,821,060 and 6,059,248 boxes; 4.40e-5 and 3.14e-6): the new local certificate gives larger contact boxes, and the eigenvalue bounds come from a search on a grid of trial shifts, so small changes in either direction carry no meaning.

At p = a and p = a+2 the eigenvalue bound refers to the open side (the reduced block itself diverges there). Tiny leaf bounds are not the margin of the certificate: a leaf is accepted as soon as its bound, with all rounding already subtracted, is positive, and F vanishes at the contacts.

Machine: 32 logical processors, Python 3.14.6, mpmath 1.3.0, numpy 2.5.4, sympy 1.14.0, rustc 1.98.1.

## 5. Response to the audit of Channel V (R1 - R14)

| item | state before | now |
|---|---|---|
| R1 underflow to an exact 0 in dn0/up0 | real defect (size 5e-324) | tested before scaling; unit test |
| R2 mul/axpy drop rem | the contact and table code never passed rem > 0 | asserted; unit tests |
| R3 axpy with a larger tensor | never triggered | asserted; unit test |
| R4 Hessian from a truncated tensor | already asserted in the two Hessian routines and at the call | asserted at the entry of the contact routine too; the audit's counterexample is a unit test |
| R5 finiteness, DAMAGE, python -O | missing | all inputs and tensors asserted finite; the engine and all scripts refuse DAMAGE/PROBE in the environment; damage only through `--control`, which never writes "verified": true; python -O refused |
| R6 widened export | already done (nextafter) | unchanged |
| critical check: remainder in p | present in code not shown to the audit | kept, and the audit's integral bound added; larger of the two used; both checked against 60-digit values in 288 comparisons (`scratch/lemma_check.py`) |
| R7 Taylor arithmetic | already as required | unchanged |
| R8 solve error | already the bound of R8; the 15-point sampling was an extra test | certificate recorded and required per cell; the extra test now covers every p by Bernstein subdivision, no sampling |
| R9 Bernstein form | already as required | conversion matrix checked exactly |
| R10 odd last degree | not needed here: the series is expanded at the right end, so all terms are nonnegative and every truncation is a lower bound; the audit assumed expansion at the centre | degree changed from 48 to 47 (and 12 to 13) and asserted odd; exact identity asserted |
| R11 one-sided series | used for positivity only | unchanged, documented |
| R12 basis, one-sided boxes | boxes were already one-sided; the report was wrong | basis printed; positivity of nonzero coordinates in contact boxes asserted |
| R13 (i)-(iv) coverage | (iii), (iv) as required; shrinking in (ii) was by rounding factors only | explicit shrinking and assertions; coverage argument written out above. For (i) the engine skips cubes by index; this is justified by the coverage argument and not by the stronger condition of the audit |
| R14 hidden division | the cancelled formulas were already used | closed formulas proved symbolically |
| overclaim | - | section 1 |

**Additional defects found while hardening**
1. In the local certificate the tensor was scaled by a factor s and G by up(s), so the two parts belonged to boxes that differ by one relative ulp. Now the same number is used. None of the verdicts depended on it.
2. The table of powers in the engine had fixed length 64. The larger tensors of case C made the engine stop with an index error (a crash, not a wrong result). Fixed.
3. The first run of the new control suite failed: two mistakes in the harness (not in the verifier) crashed the undamaged controls and three damaged ones. Crashes are never counted as rejections; the harness was corrected and the whole suite run again.
4. The selection of null vectors used pairs of orbit moments. That is wrong for block 10 of case C (section 2); the exact check was replaced by the stronger statement of step 4.

## 6. Negative controls

Full lists with reasons: `workspace/negative_controls.json` (A, B) and `workspace/e6_negative_controls.json` (C).

**947 of 947 damaged certificates were rejected, and 26 of 26 undamaged certificates were accepted by the same calls.** Damage of the Taylor models is now applied on every cell of all three cases; engine damage on every cell of case C.

| damage | A | B | C |
|---|---|---|---|
| E(p) + 1e-10, 1e-12 (energy identity) | 36/36 | 32/32 | 40/40 |
| E(p)/(qr) + 1e-10, 1e-12 (contact equalities) | 36/36 | 32/32 | 40/40 |
| slope in p of E(p)/(qr) | 54/54 | 48/48 | 60/60 |
| one block entry lowered / all blocks shifted | 36/36 | 32/32 | 40/40 |
| one kernel entry or its slope + 1e-9 | 36/36 | 32/32 | 40/40 |
| orbit weights moved by 1e-10 | 18/18 | 16/16 | 20/20 |
| one forced equation left out of the projection | 18/18 | 16/16 | 20/20 |
| engine data: energy, slope, block entries | 15/15 | 15/15 | 100/100 |
| each contact triple removed from the engine list (every piece) | 20/20 | 24/24 | 42/42 |
| baseline slope lowered before the projection | 2/2 | 2/2 | 2/2 |
| genuinely defective kernel | 1/1 | 0/0 | 1/1 |
| refusals: DAMAGE set, unknown option, python -O, truncated / inf / nan input | 7/7 | 7/7 | 7/7 |
| **all damaged certificates rejected** | **279/279** | **256/256** | **412/412** |
| undamaged certificates accepted | 3/3 | 3/3 | 20/20 |

The most informative control of case C is a kernel that is really wrong: the original E6 kernel of Channel O passed its own sampling but goes negative near p = 4.69 according to Channel R. Pushed through the pipeline on [37/8,19/4]: positive definite=True (smallest eigenvalue about 3.45e-05), contact equalities=True, engine: 2132 unresolved boxes.

What the controls do and do not show:
- Shifts of E by 1e-10 or 1e-12 are caught by the equality tests and by the contact-value gate of the engine, not by the branch and bound itself.
- A small change of theta_0 before the projection is not damage: the projection restores all equalities and the result is another valid certificate (listed under `informational`).
- Controls show that the verifier can say no. They do not prove the verifier correct.

## 7. Assumptions and remaining caveats

- **Trusted:** the hand arguments in section 3; the verifier source; Python integers and fractions; mpmath interval +, -, *, /, integer power and sqrt; that log and exp errors are below the 2^-66 relative padding (backed by tests, not a proved bound); numpy for moving objects and for nonnegative error sums inflated by 1+1e-9; IEEE 754 doubles, correct decimal parsing, rustc; sympy for one family of rational identities.
- **Not trusted:** SDP output, fitted baselines, N, cells, pivots, multipliers, rotations. A bad choice makes the verification fail; it cannot make it wrongly succeed.
- The code was written and audited by the same family of assistants, including Channels R and V. An independent reimplementation of steps 6 to 10 is still the most valuable next check.
- The new local certificate was written in this session. It has unit tests, among them 4,000 random polynomials with sampling for false acceptance, but it was not seen by Channel V.

## 8. Readiness for Lean 4

Not ready to import. Steps 1, 3, 5 are elementary; step 4 is finite exact linear algebra; step 8 is feasible with rational LDL^T witnesses; steps 9 and 10 (36,171,898 boxes) are the bottleneck and would need far coarser certificates or a verified checker. E7 remains the best first target.

## 9. Note for the unified paper

Background citation as supplied for the paper: Daniel Riley, "A Sufficient Condition for Minimizing the Energy of Configurations on S^1 with an Application to the p-Frame Potentials", arXiv:2612.29816 (Dec 2026). **I could not check it: web access was denied in this session.** Verify title, author and number before use. Channel R also recommends reading Josiah Park, arXiv:2609.32973, before any claim of priority; it was not read either.

Suggested wording: "We prove three of the conjectured optimisers in Table 1 of [BGMPV] on their whole range of p."

## 10. How to reproduce

    cd src/bb && rustc --edition 2021 -C opt-level=3 -C target-cpu=native -o bb.exe main.rs
    rustc --edition 2021 -C opt-level=2 --test -o bb_test.exe main.rs && ./bb_test.exe && cd ../..
    python src/verify_e7_interval_4_6.py
    python src/verify_r3_interval_6_8.py
    python src/verify_e6_interval_4_6.py
    python src/negative_controls.py E7 R3 E6
    python src/block_margins.py E7        (also R3, E6)
    python src/make_report.py

Outputs in `workspace/`: `*_verified.json` (results, hashes), `*_cert.json` (frozen input), `*_block_margins.json`, `negative_controls.json`, `e6_negative_controls.json`. SHA-256 of the source tree used by all three runs:

    773cece9bfdaa713627b635482279a9ab07e1d333ca9c10887cdeae70ab53ba1  pfcore.py
    4a066990f96d78588310a32993ed62293a9bad62bd16f255b0fdd071401a95f3  pfcert.py
    48f569713b1093fe9cab27e9746615910912e7a8062b37ff76d2657aa13aa655  exact_checks.py
    b5228c5a04c1e3299e958b0e771039ee4271528b877fa55f005b5b1366dbc4b6  make_baseline.py
    a4fa3f7f43099613fb51af1e602ff4a12e5199c2e36534df692f350661474ce4  build_cells.py
    60a514e778be56d1f5475b2079c71b3c2e286c9aff70026b8b3189fa85fd5d34  export_bb.py
    c3f10a13ac9dd81350bb2cc085edf25d743caad3e1c20acc055689ea433ab567  verify_core.py
    97c0dec500f3c7d82f37327dd695e9932e3d500201da38d88c66c3dc717dcc21  main.rs
    feff0671e091e8bc808b824ff3d3287d52ef7fa41e3a18fd58e4a01f0911d2f0  bb.exe
