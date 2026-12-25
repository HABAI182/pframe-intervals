# Channel V: audit of E6+E6* (p=5), icosahedron+dodecahedron (p=7) and the interval verifier (Dec 25, 2026)

By Claude, the same assistant that wrote the Channel O and R reports, so this is not an outside referee. Lean was read, not compiled.

## Verdicts
| item | verdict |
|---|---|
| Task 1, E6Dim6P5 | PASS_WITH_MINOR_CAVEAT |
| Task 2, PFrameR3P7 | PASS_WITH_MINOR_CAVEAT |
| Task 3, architecture and the code that was visible | PASS_WITH_REPAIR |
| Theorems A and B | not certified by this audit: the code that builds the p-remainder was not in the message |

Not in the message: pfcert.py, build_cells.py, export_bb.py, exact_checks.py, all of main.rs after Cell::read (the box loop, the contact test, the shells), the end of verify_core.py, the end of interval_cert_report.md, the end of both Attain.lean files, Kernel, Finite, SectorSound, Certs.

## Tasks 1 and 2
E6, p = 5, exact: A = 13/288, C = sqrt6/64, (AB-C^2)/(A+B-2C) = (7661+2538 sqrt6)/326628 = 0.0424881056344946116... Root mass (5107+189 sqrt6)/9073 = 0.61390428319. The 36+27 pasted vectors, transcribed, have norms 8 and 48; the 72 roots are closed under reflection; the sums 1916928, 107495424, 9137111040 are right; both potentials equal the bound exactly.
R^3, p = 7, exact in Q(alpha), 45 a^4 - 30 a^2 + 1 irreducible: the four pasted coefficients are exactly those of (AB-C^2)/(A+B-2C) = 0.12486714379944984993397... Icosahedron mass 0.35653751766. Dodecahedron rows 6 to 10 were cut off, so I completed the list by the standard cyclic images.
What the types already force: a term of type ProbabilityMeasure (Sp m) is a nonnegative Borel measure of mass 1 on unit vectors. isLeast quantifies over all of them. A wrong measure could not pass attainment. What is NOT forced by the type is that the measure is the named configuration.
Caveats:
1. Export the measure as an explicit sum of point masses with its weights and points; the definitions were cut off.
2. PFrameR3P7 has its own pFrameEnergy3 and Sp3. Add `theorem pFrameEnergy3_eq (p) (mu) : pFrameEnergy3 p mu = PFrameEnergy.pFrameEnergy 3 p mu := rfl` in a file importing both (not compiled by me), or state everything for the common definition.
3. State p > 0 in the docstring of the energy. The names E6 and E6* are docstring words, not proved.
4. No uniqueness is claimed or proved. On the sphere it is false (split a line's mass between x and -x).

## Task 3a, rounding
Lemma. For every double x that is the result of one IEEE operation with exact value e, dn(x) <= e <= up(x), in all four rounding modes, including gradual underflow and flush-to-zero, as long as x is finite.
Proof. |x-e| < ulp(x) in any mode (ulp(x) <= 2^-52 |x| for normal x), or at most 2.3e-308 if underflow is flushed. The computed padding w is at least 2.5e-16 |x| (1-2^-52)^2 and at least about 1e-300, so w > ulp(x). x - ulp(x) is a double and x - w < x - ulp(x), so by monotonicity of rounding dn(x) <= x - ulp(x) < e. Same for up. (For flushed results use w >= 1e-300.) QED
Tests: 60,000,000 products and sums, 0 violations, also with simulated rounding toward +infinity. 360,000 operations with overflow and NaN: 0 false enclosures (a NaN end makes every comparison false).
Repairs:
R1. dn0/up0 return 0 when a nonzero number underflows to 0. [-5e-324, 5e-324] times 1/2 becomes exactly [0,0], and is then skipped by z(). Fix: test the number before scaling: `fn dn0(x,f) { let y = x*f; if y.abs() < 1e-290 { if x == 0. {0.} else {-1e-289} } else {y} }`.
R2. T3::mul returns rem = 0 and T3::axpy ignores o.rem. (1 +- 1e-3)(1 +- 1e-3) comes back with remainder 0. Fix: assert!(self.rem == 0. && o.rem == 0.) in mul and assert!(o.rem == 0.) in axpy, or propagate: rem = |a|rem_b + |b|rem_a + rem_a rem_b (upward), rem += |c| rem_o.
R3. axpy with a larger tensor writes to a wrong coefficient silently (tested). Fix: assert o.n[i] <= self.n[i].
R4. trunc moves dropped terms into a bound for the VALUE only. Counterexample run with the pasted trunc: 1e-16 x^2 - 9e-16 x^10 + y^2 + z^2 has value 0 and gradient 0 at 0, the truncated tensor has a positive definite Hessian, and the function is -8e-16 at (1,0,0). So a contact certificate must never read a Hessian or gradient from a tensor with rem > 0. Fix: assert!(t.rem == 0.) at the top of the contact routine, or carry rem1 += n s and rem2 += n(n-1) s for the dropped slice of degree n in each axis, and total degree d(d-1) s for mixed terms.
R5. assert!(all numbers finite) after reading the files. Overflow fails safely, but that should be stated and not be luck. Refuse to run the main proof when DAMAGE is set. Forbid python -O (it removes assert).
R6. Export: a float() of an mpf rounds to nearest. The file must hold nextafter-widened ends, printed with repr. Not visible.

## Task 3b, the p-direction
What is visible is a Taylor model: coefficients .c up to degree 12 in z, |z| <= 1, plus a remainder .e, solved by tm_solve. That is not node interpolation, and the change to Bernstein form is exact linear algebra. The 15 values ZS and the gate 5e-13 are only a test; the equalities hold because theta(p) is defined as the exact solution. But the lines that create .e are not in the message, so the critical check cannot be closed. Use the following.

Lemma (rescaled potential). With L = log t,
   G_p(t) = -[a, a+2, p] (s -> t^s) = -L^2 * integral over l0+l1+l2=1, li >= 0, of t^(l0 a + l1 (a+2) + l2 p).
No division by q or r occurs, so it is uniform up to and at both ends, and G_p <= 0.
Lemma (remainder). For a cell of half-width rho in p, degree D, n = D+3, 0 <= m <= 3, a >= 4, all t in (0,1], all p in the closed cell:
   |d_t^m (G_p - Taylor_D)| <= rho^(D+1)/(D+3)! * sum_{i=0..m} C(n,i) f_{m,i} ((n-i)/(e (a-m)))^(n-i),
   f_{m,i} = value at s = a+2 of the i-th derivative of s(s-1)...(s-m+1).
Proof: the (D+1)-th p-derivative puts L^(D+3) l2^(D+1) under the integral; the integral of l2^(D+1) over the triangle is (D+1)!/(D+3)!; d_t^m (t^s L^n) = d_s^n (s(s-1)...(s-m+1) t^(s-m)); and sup t^c |L|^k = (k/(e c))^k. QED
Values for D = 12 (rigorous, Arb), orders m = 0,1,2,3:
   a=4, rho=1/32:  2.6e-30  1.8e-27  4.9e-24  6.0e-19
   a=4, rho=1/16:  2.2e-26  1.5e-23  4.0e-20  4.9e-15
   a=6, rho=1/16:  4.9e-29  9.9e-27  2.9e-24  1.7e-21
1147 tests against the true remainder: no violation, largest ratio 0.648.
So for |t|^p a missing remainder would be a gap in the proof but not a numerical threat: the smallest leaf bound is 5.2e-15.
For a = 4 the bound stops at m = 3: fourth t-derivatives are not bounded near t = 0, uniformly as p -> 4. The innermost shell must use third order at most.

R7. E(p), w1(p), H(p) are rational in q, r and the numbers G_p(t_i) at the inner products t_i, so they need only Taylor arithmetic: product remainder |A|e_B + |B|e_A + e_A e_B + (sum of moduli of all coefficients of degree > D), every float operation on .e rounded up (numpy adds round to nearest: multiply by 1+1e-12).
R8. Solve: for any approximate y^ and any fixed matrix Y with |I - Y M N| <= k < 1 on the whole cell, |y - y^| <= |Y (b - M theta0 - M N y^)| / (1-k), and the residual must be enclosed over the whole cell, with its remainders. "Contraction 0.581" is then a proof of invertibility.
R9. Bernstein coefficients: z^l -> b_j = sum_i (-1)^(l-i) C(j,i) C(D-j,l-i)/C(D,l), all in [-1,1] (checked exactly for D = 12 and 47). Add +-e to every coefficient. Near a contact +-e must enter the Hessian entries, not the value: put it into each kernel entry and each t-derivative of G_p before differentiating.
R10. Geometric series. With q = q_c(1+s z), 0 < s <= 1, the sum of (-s z)^j up to degree n equals (1-(-s z)^(n+1))/(1+s z). It is below 1/(1+s z) on [-1,1] only when n is ODD. At the end cell s = 1, degree 48 (or 12) gives twice the true value at z = 1; degree 47 (or 11) is a true lower bound. The code calls lam_lower(k, 48). If 48 is the number of terms it is right; if it is the degree, positivity is not proved. Add `assert degree % 2 == 1`. Same for 1/r.
R11. The one-sided series may be used only for positivity. The kernel sent to the engine needs two-sided enclosures.

## Task 3c, contacts and coverage
Recounted with my own code: 20 classes (13, 6, 1), 29 per sector for E7; 24 (16, 7, 1) for R^3. Ranks: values 18 and 22, with gradients 42 and 62, at 4 values of p each, the outer two within 1e-6 of the ends (floating point ranks). Omitted equations: (1/2,1/2,1/2,+) 480 times and (1/3,1/3,1/3,+) 432 times for E7; (1/sqrt5 three times,+) 10 and (1/3 three times,+) 6 for R^3. Step 5 of the report is right.
Completeness of the contact list is not an assumption: a missing contact would leave an unresolved box.
R12. The E7 table entry "polynomial degree 14" is wrong or incomplete. Polynomial blocks give 136 free parameters. The stated 242 is what I get after adding two functions per block, |u|^3 and |u|^5 (times u for odd k). The code agrees: B.bv takes |x| and the sign separately. Print this basis. It matters for the proof: F is then only C^2 across a zero coordinate, so 9 of the 20 E7 classes need their Hessian box taken on the side t >= 0, with one-sided third derivatives.
R13. No cracks, provided these four conditions are asserted in code and written in the paper:
   (i) a cube is dropped as unsorted only if every point of the closed cube is unsorted, and as infeasible only if hi(det) < 0;
   (ii) a cube is given to a contact only if the closed cube lies in the contact box shrunk by the enclosure of the irrational centre;
   (iii) a boundary contact uses F - m(p) det with m(p) the exact ratio of normal derivatives, enclosed with its remainder, and lo(m) > 0; a frozen rational m leaves a nonzero gradient and the Hessian argument fails;
   (iv) at (1,1,1) all three partial derivatives are negative on the whole contact box, which is a cube with corner (1,1,1).
The closed dyadic cubes cover [0,1]^3 in both sign sectors, and the consistency check works: deepest side 2^-15 = 3.1e-5 is below the smallest contact half-width 4.9e-5.

## Task 3d, the ends
The design is right: q r > 0 inside, positivity is proved for F/(q r) on closed cells, and nothing is claimed at p = a, a+2.
R14. One hidden division. The blocks A_IJ and A_JJ contain diag * H / (q r). They stay finite only because the low-degree entries of H vanish at the ends. Do not divide enclosures; use the exact cancelled formula. With e = (1,-1), w0 the design weight, g = matrix of averages of G_p, ka = e.M_a.e, kb = e.M_(a+2).e:
   R^3:  w1 - 5/14 = q r d,  d = -(e.g.w0)/((r/2) ka + (q/2) kb + q r e.g.e)
   E7:   w1 - 8/11 = r d,    d = -(e.g.w0)/(kb/2 + r e.g.e)        (ka = 0)
Limits: E7 d -> 0.0123270 at p = 6; at p = 4 the shift is 0.0317287 and not small, but there the factor 1/q is absent because the degree-6 coefficient of |t|^4 is 0. R^3: (w1-5/14)/q -> -0.00142826 at p = 6, (w1-5/14)/r -> -0.00102349 at p = 8.

## Overclaim
Table 1 of arXiv 1908.00885 has ten rows that are not proved there (read through a text extraction, check the PDF). With this work two are done on their whole range (R^3 16 lines, R^7 91 lines), if Theorems A and B stand, and a third (R^6 63 lines) at p = 5 only. Open: R^3 11 points, R^4 11 and 24, R^5 16 and 41, R^6 22, R^8 36. So "closing the table" is false. The paper states no numbered conjecture for the table; say "conjectured optimisers in Table 1".

## To close Task 3
Send pfcert.py, build_cells.py, export_bb.py, exact_checks.py, the rest of main.rs and verify_core.py, and the baseline and cell files.
