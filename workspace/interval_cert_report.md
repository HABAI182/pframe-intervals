# Interval certificates for the p-frame energy on two whole open intervals

Status: both verifiers ran end to end and returned `VERIFIED`. This is a **computer-assisted proof by outward-rounded interval arithmetic plus the hand arguments written out in section 3**. It is not a Lean proof, it has not been refereed, and the engine has not been reimplemented by a second party.

## 1. What is proved

For a Borel probability measure mu on the sphere S^(m-1) put I_p(mu) = double integral of |x.y|^p.

**Theorem A (m = 7).** For every real p with 4 < p < 6 and every mu on S^6, I_p(mu) >= E_7(p), where

    A = (1+32*2^(-p))/63,  B = (1+27*3^(-p))/28,  C = (3/7)*3^(-p/2),
    E_7(p) = (AB-C^2)/(A+B-2C),   w_1(p) = (B-C)/(A+B-2C).

Equality holds for the measure with total mass w_1(p) spread uniformly on the 63 lines of E7 and 1-w_1(p) on the 28 lines of E7*.

**Theorem B (m = 3).** For every real p with 6 < p < 8 and every mu on S^2, I_p(mu) >= E_3(p), with the same two formulas for E and w_1 and

    A = (1+5*5^(-p/2))/6,  B = (1+6*3^(-p)+3*(sqrt5/3)^p)/10,  C = (((5+2sqrt5)/15)^(p/2)+((5-2sqrt5)/15)^(p/2))/2.

Equality holds for mass w_1(p) on the 6 icosahedron lines and 1-w_1(p) on the 10 dodecahedron lines.

In both cases 0 < w_1(p) < 1 is certified (E7: w_1 in [0.72727, 0.75901]; R^3: w_1 in [0.35653, 0.35715]).

**Not proved here**
- Uniqueness of the minimiser. Contacts are listed and slack is strictly positive on all branch-and-bound leaves, but no uniqueness argument was certified.
- Optimality of p-independent weights. The optimal weights **depend on p**. According to `source_chanO/REPORT.md`, the 2019 table prints the rational right-end weights (8/11 : 3/11 and 5/14 : 9/14 in total mass), which are slightly suboptimal inside the interval (excess 3.3e-6 at p=5, 4.0e-8 at p=7; floating point, not certified). The theorems concern the configurations with their optimal weights. I did not re-read the 2019 paper.
- The end points p = 4, 6, 8. The statements are for open intervals; the closed cells are used only to get uniform bounds for the rescaled problem.
- Priority or novelty. No literature search was done.

## 2. The certificate

Let a = 4 (E7) or a = 6 (R^3), p = a+1+y, q = p-a = 1+y, r = a+2-p = 1-y, and

    |t|^p = (r/2)|t|^a + (q/2)|t|^(a+2) + q r G_p(t).

**Kernel.** For a pole z with u = x.z, v = y.z, t = x.y, the kernel is sum_k b_k(u)^T [q r A_k(p) + diag(kappa_n(p) gam_{n,k})] b_k(v) R_k(u,v,t). Here R_k is the reproducing kernel of degree-k harmonics on S^(m-2), and the diagonal part is the exact two-point certificate, kappa_n = (r c_n(a) + q c_n(a+2))/6 with c_n(e) the Gegenbauer coefficients of |t|^e:

| case | c_n(a), n = 2,4,.. | c_n(a+2), n = 2,4,.. |
|---|---|---|
| E7, a=4 | 36/77, 16/33, 0 | 270/1001, 16/33, 32/143 |
| R^3, a=6 | 10/21, 24/77, 16/231, 0 | 40/99, 48/143, 64/495, 128/6435 |

**Null vectors.** The moment vectors of the optimal measure must be annihilated by every block. This is imposed exactly: with pivot rows J of the moment matrix V and H = V_I V_J^(-1), a block is [I;-H^T] X [I,-H], so it is positive semidefinite exactly when its reduced block X = A_II + diag(...) is. The free unknowns theta are the entries of all A_II.

**The projected family theta(p).** The forced equations are F = 0 and vanishing (tangential) gradient at every contact triple:

    M(p) theta = b(p),     theta(p) = theta_0(p) + N [M(p) N]^(-1) (b(p) - M(p) theta_0(p)).

- theta_0 is a frozen polynomial of degree 8 in y with dyadic coefficients (denominator 2^48). N is a frozen dyadic matrix (denominator 2^30). Both are in `*_baseline.json` and need not be trusted.
- M(p)N is proved invertible for all p in every cell, so theta(p) is well defined and satisfies all equations **identically in p**.
- **Correction to the original plan:** after the null vectors are eliminated, M is *not* constant in p, because the optimal weights enter H. A fixed right inverse M^+ does not suffice; the inverse is solved rigorously as a function of p.
- The family is continuous and analytic on each cell. For E7 the last cell [95/16, 6] uses a second baseline theta_0, so the E7 kernel is piecewise, not one formula on all of (4,6). The proof is for each fixed p, so continuity across cells is not needed.

| | E7+E7*, 4<p<6 | icosa+dodeca, 6<p<8 |
|---|---|---|
| blocks k, polynomial degree | 0..7, 14 | 0..8, 18 |
| free parameters | 242 | 274 |
| contact triples (up to order and signs) | 20 (13 interior, 6 boundary, 1 corner) | 24 (16, 7, 1) |
| the same, counted once per sign sector | 29 | 24 |
| independent forced equations | 42 (18 values, 24 gradients) | 62 (22, 40) |

The "29 contact triples" of the task text is the per-sector count; there are 20 distinct classes.

## 3. Proof steps, and what checks each one

1. **Reduction.** If F_p(x,y,z) = avg|.|^p - E(p) - sum over 3 poles of K_p >= 0 for all unit triples and every block is PSD, integrate against mu^3: I_p(mu) - E(p) >= sum of nonnegative terms. *(hand)*
2. **Two-point part.** The addition formula for P_n, n <= a+2, holds as a polynomial identity. *(exact rationals on a grid exceeding the degree in every variable)*
3. **E(p) is the energy of the weighted configuration, for all p.** With M = (r/2)Ma+(q/2)Mb+q r P and an arbitrary symmetric P, both potentials equal E. *(symbolic identity in q, P00, P01, P11, sympy)*
4. **Null vectors for all poles.** The selected columns span all moment vectors *(exact rank over Q(sqrt3), resp. Q(sqrt5, sqrt((5+2sqrt5)/15)))*, and every pole of an orbit gives the same set up to sign *(exact finite check of all pole signatures)*.
5. **Two omitted equations.** One value equation per orbit is not in the linear system because it is dependent. For z in the support, the weighted sum of F over (x,y) is 0; each omitted class is seen from exactly one orbit, with positive multiplicity (matrices diag(480,432) and diag(10,6)). Hence F = 0 there too. *(hand + exact count)*
6. **Positive definiteness for all p in each closed cell.** Bernstein form in p, interval LDL^T of every coefficient matrix. The terms c/q and c/r, which blow up at the ends, are replaced by truncated geometric series that are exact lower bounds. *(mpmath.iv, 80 bits)*
7. **F_p/(q r) >= 0.** Bernstein form of degree 12 in p gives 13 three-variable problems per cell and sign sector. Regions with Gram determinant < 0 are discarded. Elsewhere a second-order Taylor bound with interval remainder is used, optionally after subtracting (nonnegative multiplier) x (Gram determinant). *(Rust, f64 with explicit outward rounding)*
8. **Near contacts.** The Hessian of F, or of F - multiplier x det at boundary contacts, is positive definite on an explicit box, and value and gradient vanish exactly by step 5 and the forced equations. At (1,1,1) all three partial derivatives are negative. *(same engine; uniform in p by the Bernstein form)*

## 4. Results

| | E7+E7*, 4<p<6 | icosa+dodeca, 6<p<8 |
|---|---|---|
| p-cells | 18: [4,65/16], [65/16,33/8], fourteen of width 1/8 from 33/8 to 47/8, [47/8,95/16], [95/16,6] | 16 of width 1/8 |
| certified lower bound for all reduced block eigenvalues | 4.40e-5 | 3.14e-6 |
| smallest certified LDL^T pivot | 5.29e-5 | 7.49e-6 |
| largest contraction in the solve for theta (< 1 needed) | 0.581 | 0.0103 |
| three-variable problems | 468 | 416 |
| **branch-and-bound boxes** | **3,821,060** | **6,059,248** |
| unresolved boxes | 0 | 0 |
| deepest level (box side 2^-level) | 15 | 14 |
| smallest lower bound of F/(q r) on a leaf | 5.2e-15 | 1.3e-14 |
| contact certificates (contacts x cells, each for 13 Bernstein indices) | 522 | 384 |
| smallest contact box half-width | 4.9e-5 | 1.1e-4 |
| smallest boundary multiplier | 1.29e-3 | 2.76e-4 |
| wall time: total / cells / branch and bound | 254 s / 206 s / 38.5 s | 378 s / 300 s / 74.8 s |

Machine: 32 logical processors, Python 3.14.6, mpmath 1.3.0 (pure Python backend), numpy 2.5.4, sympy 1.14.0, rustc 1.98.1.

The tiny leaf bounds are not the margin of the certificate: a leaf is accepted as soon as its bound is positive, and F vanishes at the contacts. They are far above the engine's own rounding error only because that error is already subtracted from them.

**Cross-check.** The engine tensors agree with a separate unscaled mpmath.iv evaluation of F at 72 (E7) and 64 (R^3) random (p, triple) points; largest enclosure width 3.5e-12. This tests the algebra and data export, not the whole engine.

## 5. Defects found and fixed in this session

The Step 1 result (`verified: true`, 3,821,046 boxes) should be regarded as superseded. An audit before the final run found:

1. **`mpmath.iv.exp` is not outward rounded.** In about 0.03% of random tests at 80 bits it misses the true value by up to about 1e-4 ulp; the source of `iv.log` has the same flaw, although no log failure was observed. `log` is in the proof path. Both are now widened by 2^-66 relative plus 2^-86 absolute. After the fix there were 0 failures in 720,000 exact comparisons (log, exp, sqrt, integer powers, +, *, /), of which 240,000 were log and exp.
2. **Missing 1-ulp shift in boundary contact certificates.** The multiplier was centred at the float nearest to an irrational contact, and the resulting change of its value at the exact contact was not enclosed. It is now.
3. **E(p) was checked only at 9 values of p per cell.** Replaced by the symbolic identity of step 3.
4. **The R^3 verifier could not finish**: the orbit check was specific to E7. Replaced by the exact pole-signature check for both cases.
5. **The contact test was too weak.** It asked whether the enclosure over a whole cell contains 0. Two damaged certificates (one contact left out of the projection, true residuals 7e-14 and 2e-13) were **accepted**. The test now requires 0 in the enclosure at 15 separate values of p per cell, plus a size gate of 5e-13; both are now rejected.

None of the fixes changed a verdict on the undamaged certificates. Engine arithmetic was also tested on 300,000 random operations against exact fractions: 0 failures.

## 6. Negative controls

Full list with reasons: `workspace/negative_controls.json`.

**157 of 157 damaged certificates were rejected** (E7: 77, R^3: 80), and all 6 undamaged positive controls were accepted by the same calls (run time 313 s).

| damage | E7 | R^3 | rejected by |
|---|---|---|---|
| E(p) shifted by 1e-10 and 1e-12, first/middle/last cell | 6/6 | 6/6 | energy identity |
| E(p)/(qr) shifted by 1e-10 and 1e-12 | 6/6 | 6/6 | contact equalities |
| slope in p of E(p)/(qr) corrupted by 1e-10 and 1e-12, end cells included | 9/9 | 9/9 | contact equalities, energy identity |
| one block entry lowered so that an eigenvalue becomes negative; whole blocks shifted | 6/6 | 6/6 | interval LDL^T |
| one kernel entry, or its slope in p, +1e-9 after the projection | 6/6 | 6/6 | contact equalities |
| orbit weights moved by 1e-10 | 3/3 | 3/3 | stationarity |
| one contact left out of the projection | 3/3 | 3/3 | contact equalities (after fix 5 above) |
| engine data: E shifted by 1e-10, 1e-7; slope 1e-10; block entry +-1e-6 | 15/15 | 15/15 | contact-value gate and local certificates |
| **each contact triple removed from the engine's list, one at a time** | 20/20 | 24/24 | branch and bound (unresolved boxes) |
| baseline slope in p lowered by 0.1 before the projection, first and last cell | 2/2 | 2/2 | positivity and engine |
| original unrepaired source kernel on the last cell [95/16, 6] | 1/1 | - | branch and bound (208 unresolved boxes) |

The last row is the most informative one: that kernel passes positivity and all contact equalities, and only the global search rejects it. It is also the reason why E7 needs a second baseline near p = 6: the single source kernel is not certified there.

What the controls do and do not show:
- Shifts of E by 1e-10 or 1e-12 are caught by the *equality* tests and by the engine's contact-value gate, not by the branch and bound itself, which could not resolve them close to a contact.
- The gate and the residual tests are tamper detection. The proof itself rests on the exact solve for theta(p), not on residuals being small.
- A small change of the *baseline* theta_0 is not damage: the projection restores all equalities and the result is another valid certificate. This is recorded under `informational`.
- Controls show that the verifier can say no. They do not prove the verifier correct.

## 7. Assumptions and remaining caveats

- **Trusted:** the hand arguments in section 3; the verifier source code; Python integers and fractions; mpmath interval +, -, *, /, integer power and sqrt (directed rounding, read in the source and tested); that log and exp errors are below the 2^-66 padding (an engineering judgement backed by tests, not a proved bound); numpy only for moving objects and for nonnegative error sums inflated by 1+1e-9; IEEE 754 double arithmetic, correct decimal parsing, and rustc.
- Sympy is trusted for one rational-function identity.
- **Not trusted:** the SDP output, the fitted baseline, N, the choice of cells, multipliers and pivots. A bad choice makes the verification fail; it cannot make it wrongly succeed.
- The code was written and audited by the same agent. An independent reimplementation of steps 6-8 would be the most valuable next check.
- Reproducibility: SHA-256 of every input, source file and engine binary is stored in `*_verified.json`.

## 8. Readiness for Lean 4

**Not ready to import as it stands.** The mathematics is in a suitable shape; the numerical payload is not.

| part | state |
|---|---|
| Steps 1, 3, 5 (integration, energy identity, omitted equations) | elementary; can be stated now |
| Step 2 (positivity of R_k, addition formula for n <= 8) | needs zonal kernels on S^1 and S^5; I have not checked what Mathlib offers |
| Step 4 | finite exact linear algebra over an explicit number field |
| Step 6 (positivity in p) | feasible: 18x8 and 16x9 block families; needs rational LDL^T witnesses and verified bounds for log and a^p |
| Steps 7-8 (9.88 million boxes) | the bottleneck; far too large for kernel evaluation in the present form |

Suggested order:
1. Formalise the reduction as a theorem with hypotheses "blocks PSD" and "F >= 0", plus the energy identity.
2. Replace the transcendental theta(p) by certified polynomials in p with explicit error balls, keeping the exact projection as an abstract existence statement.
3. Reduce step 7: coarser certificates (sums of squares away from contacts, or larger contact boxes) to cut the box count by orders of magnitude, or use a verified checker run by `native_decide`, which enlarges the trusted base.
4. Do E7 first: fewer boxes, simpler number field, larger eigenvalue margins.

## 9. How to reproduce

    cd src/bb && rustc --edition 2021 -C opt-level=3 -C target-cpu=native -o bb.exe main.rs && cd ../..
    python src/verify_e7_interval_4_6.py
    python src/verify_r3_interval_6_8.py
    python src/negative_controls.py
    python src/block_margins.py E7
    python src/block_margins.py R3

Outputs in `workspace/`: `e7_4_6_verified.json`, `r3_6_8_verified.json`, `e7_4_6_cert.json`, `r3_6_8_cert.json`, `negative_controls.json`, `e7_4_6_block_margins.json`, `r3_6_8_block_margins.json`. The source tree as it was before this session is in `scratch/backup_s1/`.
