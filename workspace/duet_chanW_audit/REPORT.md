# Channel W: hostile referee report on Theorems A, B, C and the uniqueness bridge

Written by Claude, the same assistant as Channels O, R and V. This is not an outside referee report, and nothing here is in Lean.

## Verdicts

| Audit | Theorem A (E7+E7*, 4<p<6) | Theorem B (icosa+dodeca, 6<p<8) | Theorem C (E6+E6*, 4<p<6) |
|---|---|---|---|
| 1. Hardened verifier soundness | PASS_WITH_MINOR_CAVEAT | PASS_WITH_MINOR_CAVEAT | PASS_WITH_MINOR_CAVEAT |
| 2. Quadratic-form local certificate, code | PASS | PASS | PASS |
| 2. Quadratic-form local certificate, written proof (step 10) | PASS_WITH_REPAIR | PASS_WITH_REPAIR | PASS_WITH_REPAIR |
| 3. (S1)+(S2) -> UNIQUENESS.md | PASS_WITH_REPAIR | PASS_WITH_REPAIR | PASS_WITH_REPAIR |

No code change is needed. I found no input on which the verifier accepts something false. The repairs are text, and the replacement text is in BRIDGE.md.

## What was run here and what was not

- The hashes of main.rs and of the seven Python files listed in section 10 of the report equal the hashes I computed on the bundle.
- The bundle has no `*_baseline.json`, `chano.py`, `report_template.md`, `e6_defective_baseline.json` or `*_verified.json`. I rebuilt the baselines from the kernels of Channel R. Dimensions agree (242, 274, 729/299 parameters; 42, 62, 46 equations). My runs therefore test the code on equivalent data, not on the frozen certificates.
- Compiled main.rs; its 12 unit tests pass.
- Stage 2 (positivity, solve, equalities): R^3 cells 0 to 9 of 16, E7 cell [39/8,5], E6 cells [67/16,17/4] and [5,41/8], one from each E6 kernel piece. All pass. In R^3 the largest kappa is 0.01029 (report: 0.0103). Damage controls on the ten R^3 cells: 130 of 130 rejected.
- Branch and bound: one R^3 cell, [51/8,13/2], 382,518 boxes, none unresolved.
- NOT rerun, at the author's request: the other cells and the full sweeps. The figures 36,171,898 boxes, 0 unresolved, and 947/947 are taken from the author's report. The final result files were not in the bundle, so I did not inspect them.
- So for E7 and E6 no branch-and-bound box was run here. Those sweeps rest on the author's run and on the code audit.

## Audit 1. Verifier

### 1a. Quadratic-form certificate: hand proof of the code
- **Shift.** The tensor is re-expanded at the exact contact, x = c + e + y, with e an interval containing the true offset. For G the quadratic coefficient becomes G''/2 + 3 (G'''/6) e, as coded.
- **One-sided boxes.** At a coordinate 0 the domain is [0,1], at 1 it is [-1,0], in units of the radius. G''' is enclosed only on the matching side.
- **Change of variables.** y = R z, z = R^(-1) y by cofactors. The routine refuses unless the interval determinant is beyond 1/2 in modulus, so R is invertible.
- **Booking.** z_a^3 goes to Q_aa with weight z_a. z_0 z_1 z_2 goes to Q_12 with K z_0/2. z_a^2 z_b goes to Q_ab with K z_a/2 or to Q_aa with K z_b. Each choice reproduces the monomial exactly in z^T Q z. Terms of degree >= 4 always contain some y_a^2 and are added to Q_aa in absolute value; the factor 1.001 covers (1+err)^(k-2).
- **Conclusion.** If every symmetric matrix in the enclosure is positive definite, z^T Q(z) z > 0 for every z != 0. No sign sector is lost, since Q is enclosed over the full range of z.
- **rem = 0** is asserted in `local`, `quad`, `dhigh` and `d2high`, with `assert!`, which stays active in release builds.
- **Boundary multiplier.** M = (lam + l.x + q(x) - c det) det is expanded exactly. lam is widened by |l.e| + |q(e)|, and `mvalid` proves the first factor >= 0 wherever 0 <= det.

### 1b. Fuzzing
| Test | Cases | Result |
|---|---|---|
| `quad`, each case bisected to its acceptance limit, then attacked by descent | 60,000 | 0 false acceptances |
| Eight damaged copies of `quad` through the same test | 6,000 each | seven caught, one not |
| `pd3` at its limit | 193,435 accepted | 0 false; 821 suspects cleared in exact fractions |
| `qmin` against the true minimum | 60,000 | never above it |
| Halving with truncation, 14 levels | 12,000 points | 0 outside |
| G tables against 60-digit values | 42,000 values, 5 cells | 0 outside |
| mpmath.iv + - * / powers, sqrt, log, exp, float export | 20,000 each | 0 outside after padding |

The damaged copy that was not caught drops the G''' x offset term. That effect is at most about 1e-7 in my cases and below 1e-10 in real use, so this term rests on the hand proof. The copy that ignores the contact offset was caught only once in 6,000. Raw mpmath.iv exp missed the true value 3 times in 20,000. The 2^-66 padding is therefore needed, and it removed all misses.

### 1c. Bad kernels through the engine
I perturbed the R^3 kernel so that all forced equalities still hold while the curvature falls at one contact (15 kernels, one cell). The engine accepted the 10 whose true minimum of F/(qr h) is positive (1.6e-5 or more) and rejected the 5 whose true minimum is negative, the closest being -5.0e-6.

### 1d. Clean-room evaluator
Own code in 50 digits, angular Gegenbauer form, no import from the verifier.

| Case, p | max abs(F/qr) at contacts | max tangential gradient | smallest boundary multiplier | dF/du at (1,1,1) |
|---|---|---|---|---|
| R^3, 6.8875 (24 classes) | 3.1e-17 | 3.0e-17 | 4.15e-4 | -0.0124 |
| E7, 4.964 (20 classes) | 2.5e-17 | 1.0e-17 | 5.40e-3 | -2.40 |
| E6, 4.229 (21 classes) | 2.9e-17 | 1.3e-17 | 1.08e-2 | -2.16 |
| E6, 5.0375 (21 classes) | 4.9e-18 | 8.3e-18 | 9.01e-5 | -1.20 |

The 40 cross-check points of ten R^3 cells agree with it. Adversarial descent on the kernels used here (about 1.4 million evaluations) found no negative value; smallest F/(qr h): 8.4e-5 (R^3, ten cells), 2.6e-4 (E7, one cell), 7.4e-5 (E6, two cells). Here h is roughly the squared distance to the contact set. This last part is floating point.

(dF/du was taken at p = 6.946, 4.946, 4.223 and 5.071.)

### 1e. Channel V repairs
| Item | In the code? |
|---|---|
| R1 dn0/up0 test the number before scaling | yes |
| R2, R3 mul/axpy refuse rem > 0 and larger shapes | yes |
| R4 no derivative is read from a truncated tensor | yes, five assertions |
| R5 finite input, DAMAGE/PROBE and python -O refused | yes |
| R6 outward export | yes |
| R7 Taylor arithmetic with remainders | yes |
| R8 abs(Y res)/(1-kappa) over the whole cell | yes, weighted norm, kappa < 0.9 |
| R9 exact Bernstein matrix | yes, checked as a polynomial identity |
| R10 odd last degree (47 and 13) and exact identity | yes |
| R11 series one-sided, never exported | yes |
| R12 one-sided boxes, nonzero coordinates stay positive | yes, asserted |
| R13 closed cubes, boxes shrunk by 4.5e-16 | yes |
| R14 cancelled weight formulas | yes, proved symbolically |
| G_p remainder, larger of two bounds | yes; I rederived the integral bound, including the factor (D+1)!/(D+3)! |

Schur form at the ends: with v = q or r, X > 0 iff P = v R_LL + diag(c) > 0 and S = R_HH - v R_HL P^(-1) R_LH > 0. The code computes exactly this on the closed cell.

## Audit 2. Uniqueness bridge

### 2a. The one gap found
The engine treats 13 Bernstein components F_j separately. Step 10 of the report, and the comment above `quad`, use that value and gradient vanish at the contact. That is known for F_p, not for each F_j: the Taylor models enclose theta(p) by an approximate polynomial plus an error, so single components may miss zero by the size of that error. The conclusion is still right, because all tests are linear in the Taylor data: add the 13 expansions with the Bernstein weights and the constant and linear parts cancel. This needs the same contact boxes for all j, and the code does use the smallest of the 13 radii. BRIDGE.md has the full proof (Lemma W).

### 2b. Edge cases for (S1)
| Case | Can a second zero hide there? |
|---|---|
| Leaf with positive bound | No, strict |
| Leaf with det < 0 on the closed cube | No feasible triple |
| Float centre not equal to the exact contact | No, the expansion is at the exact contact, the offset is an interval |
| Hessian or quadratic-form box | No, strict for y != 0, different tests for different j may be mixed |
| det = 0 near a boundary contact | No, there F = P + 0 and P > 0 |
| Coordinate 0 | No, both sign sectors are certified, one-sided, and the derivative is 0 by equation or parity |
| (1,1,1) | No, all three derivatives negative on the box |
| Unsorted cubes, faces between cubes | No, every sorted point has a chain of sorted closed cubes |

### 2c. (S2)
B_k = [I;-H^T] X [I,-H] with X > 0 gives ker B_k = V_k exactly, for every p with q, r > 0. End cells need nothing extra. Block 10 of E6: my own 50-digit computation gives rank 5 for the stacked pairs and rank 4 for the weighted vectors at four different interior weights. (S2) is about the weighted span, so rank 4 is right. The uniqueness proof uses only blocks 0 to 4 anyway.

### 2d. The scripts
| Script | Result here |
|---|---|
| combi.py | all statements true; also confirmed in exact arithmetic by exactT.py |
| const.py | rho in [0.714421, 0.844683] (E7), [0.770173, 0.889824] (E6); all cases n = 2..6 true (closest 0.0104); R^3 form positive definite |
| rootcount.py | 28 against at most 16; 27 against at most 15 |
| r3exact.py | 14, 26, 14, 28, 28 candidates; 1, 2, 1, 2, 2 cliques, each exactly the 16 lines |

### 2e. Hand steps
- **E7, Steps 1 to 6:** all correct. Rederived: 1/m_R = 14 + 7k/2, k <= 24 rho - 2, hence rho >= 1 against rho <= 0.8447; the rank bound 7; the E8 step; the dual-lattice step.
- **E6, Steps 1 to 6:** all correct. Rederived: the sign normalisation along paths of 1/4 edges, the identity (lambda(z)-lambda(y))(11 m_R - 27 m_S) = 0, both cases of Step 4, the four triples (n1,n2,|K|), and the count over omega_1.
- **R^3:** (S1) is enough. The clique search covers all supports because the five nonzero classes are the only values and no two lines are orthogonal.

## Audit 3. Required before release

1. **Replace step 10** by Lemma W (BRIDGE.md) and fix the comment above `quad`.
2. **State uniqueness for lines** (push-forward to projective space, or even measures), up to O(m). On the sphere it is false.
3. **Archive the frozen certificates** with hashes: the three baseline files, cells, `*_verified.json`, `chano.py`, the source kernels and `e6_defective_baseline.json`. Without them nobody can repeat the runs.
4. **Update section 1 of the report**, which still says that the uniqueness combination was not written up.
5. **E6 Step 4:** add why 0 < lambda < 1 (b > 0 because n1 >= 1, and a = 1-b >= 1/2) and why no line is heavier than m_R (the mass at 1/4 is >= 0, so lambda <= 1, and rho < 1).
6. **"Norm"** in E7 Step 4 and E6 Steps 4 and 5 means squared length. Say so once.
7. **combi.py** rounds to 4 decimals. Use exactT.py for the paper.
8. **Trust base:** log and exp rest on tested, not proved, padding. Either say so or use Arb for them.
9. **Do not call it independently verified.** Author and referee are the same family of assistant. The strongest next step is a second implementation of steps 6 to 10.
10. **Scope:** "three of the ten rows of Table 1 not proved there". The table is captioned "Optimal and conjectured optimal configurations". I found no numbered conjecture about these rows in the part of the arXiv text I could read (first 100,000 of 120,000 characters).
11. **Optional gain:** for a fixed measure, I_p and E(p) are continuous in p, so the inequality also holds at p = 4, 6, 8 for free. Uniqueness does not extend.
12. **Citations:** arXiv:2612.29816 and arXiv:2609.32973 exist under the titles you give. I did not confirm Riley as the author. Park's paper could not be opened; a summary of its abstract names no configuration as proved optimal. Read it before claiming priority.

## Files
BRIDGE.md (text for the paper), scripts/ (all checks, with fuzz_log.txt and hk_out.txt).
