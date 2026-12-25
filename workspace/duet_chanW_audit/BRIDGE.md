# Bridge lemma: from the verified interval run to (S1) and (S2)

Text that can be pasted into the paper. Written by Claude in Channel W (same assistant as Channels O, R and V, so not an outside referee). Not in Lean.

**Setting.** Fix one of the three cases, an exponent p in the open interval (a, a+2), and a closed cell containing p. Write D = 12, z in [-1,1] for the position of p in the cell, and B_0,...,B_D for the Bernstein polynomials evaluated at z. So B_j >= 0 and their sum is 1. Let Phi(x) = F_p(x)/(q r), where q r > 0. A sign sector s is fixed, and x = (u,v,w) stands for the triple (u,v,s w) with u >= v >= w >= 0. Let T be the finite list of contact classes.

**Fact 1 (decomposition at a fixed p).** Each exported Taylor model says that X(p) = sum_l c_l z^l + e with c_l in the exported intervals and |e| <= rad. Put the same e into every Bernstein coefficient. For G_p, the error is a smooth function of t whose first seven derivatives obey the tabulated bounds. This gives functions Phi_0,...,Phi_D, all inside the enclosures used by the engine, with

    Phi = sum_j B_j Phi_j.                                                         (1)

**Warning (needed correction to step 10 of the report).** Phi_j need not vanish at a contact. Only the weighted sum (1) is known to vanish there. The statement "value and gradient vanish at the exact contact" is a statement about Phi, not about the 13 problems the engine treats one by one.

**Lemma W.** Suppose the engine reports no failed local certificate and no unresolved box for this cell. Then Phi(x) >= 0 on every feasible triple, with equality exactly when x is in T.

Proof. Let L be the union of the contact boxes of the sector. The engine uses the same boxes, with the smallest of the 13 radii, for all j.

(a) x not in L. For each j, follow the closed dyadic cubes that contain x and have sorted indices. The recursion ends at a leaf. The leaf is not of type "local", because such a cube lies inside L. It is not of type "det < 0", because x is feasible. So Phi_j(x) > 0, either from the Taylor bound or from Phi_j - M_j det > 0 with M_j >= 0 and det(x) >= 0. By (1), Phi(x) > 0.

(b) x in the box of an interior contact x0, x = x0 + y, y != 0. For every j the engine proves

    Phi_j(x0+y) = Phi_j(x0) + grad Phi_j(x0).y + R_j(y),   R_j(y) > 0.

If the Hessian test was used, R_j is the integral Taylor remainder with a positive definite Hessian on a convex box. If the quadratic form was used, R_j = z^T Q_j(z) z with y = R z, R invertible. The tests, the matrices R and the radii may differ from j to j. Multiply by B_j and add. By (1) the constant and linear parts add up to Phi(x0) + grad Phi(x0).y, and this is 0 by the forced equations. For the two omitted value equations use step 5 of the report. For a coordinate that is 0 at x0, the one-sided derivative is 0 by the forced equation or by parity, and for equal entries the antisymmetric derivatives are 0 by symmetry. So Phi(x) = sum_j B_j R_j(y) > 0.

(c) x in the box of a boundary contact x0 (det(x0) = 0), x feasible, x != x0. The engine takes multipliers M_j >= 0 on {det >= 0} with M_j(x0) d_1 det(x0) = d_1 Phi_j(x0), where d_1 det(x0) != 0. Put P_j = Phi_j - M_j det. As in (b), P_j(x0+y) = const_j + linear_j(y) + R_j(y) with R_j(y) > 0 for y != 0. The sum of the constants is Phi(x0) = 0. The sum of the linear parts is grad Phi(x0) - Lambda grad det(x0) with Lambda = sum_j B_j M_j(x0) = d_1 Phi(x0)/d_1 det(x0). Its first component is 0 by the choice of Lambda. The others are 0 because Phi has zero derivative in every direction tangent to {det = 0} at x0. So Phi(x) = sum_j B_j R_j(y) + det(x) sum_j B_j M_j(x) > 0. This includes points with det(x) = 0, where the last term is 0 and the first is still positive.

(d) x in the box of (1,1,1), x != (1,1,1). All three partial derivatives of every Phi_j are negative on the box, hence so are those of Phi. Every coordinate of x is <= 1 and one is < 1, so Phi(x) > Phi(1,1,1) = 0.

The engine certifies its box around the float centre c, and |x0 - c| <= 1.2e-16. In (b) and (c) the Taylor expansion is made at x0, not at c: c + e with an interval e containing x0 - c is substituted. So no second zero can sit between c and x0.  QED

**(S1)** is Lemma W for every p in the open interval. The cells are closed and cover [a, a+2].

**(S2).** Write the block as B_k = [I; -H^T] X_k [I, -H], where H = V_I V_J^(-1) and X_k is the reduced block. If X_k > 0, then v^T B_k v = 0 holds iff v_I = H v_J, that is, iff v is in the column space of V. The columns of V are independent (the pivot minor V_J is certified invertible on the closed cell), and by exact_checks.null_span they span the weighted moment vectors of all poles of both orbits for every weight. So ker B_k = V_k, for every p with q > 0 and r > 0.
At an end cell X_k contains positive diagonal terms c/q or c/r. Both the truncated series and the Schur form prove X_k > 0 at every p of the cell with q, r > 0, so the end cells need no extra argument.
Block 10 of E6: the pairs (moment over E6, moment over E6*) have rank 5, but V_k is by definition the span of the WEIGHTED vectors, and this has rank 4 for every weight. A 50-digit rank computation also shows that all single-orbit vectors of this block lie in one 4-dimensional space, so V_10 does not depend on p. The uniqueness proof uses only blocks 0 to 4, so block 10 is not needed there at all.

**Conclusion.** (S1) and (S2) hold for every p in the open intervals. With UNIQUENESS.md this gives: every minimiser has as its push-forward to RP^(m-1) the weighted configuration with the weights w_1(p), 1 - w_1(p), up to O(m). On the sphere itself the mass of a line can be split between x and -x in any proportion, so uniqueness must be stated for lines or for even measures.
