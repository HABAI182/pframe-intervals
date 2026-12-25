"""Exact (fractions / Q(sqrt 3)) and mpmath.iv checks of all structural facts used by the proof.  check_all(F) returns a dict name->bool/number and raises on failure."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pfcert import *
def rank_exact(rows):
    """rank over the exact field"""
    M = [list(r) for r in rows]; r = 0; nc = len(M[0])
    for c in range(nc):
        p = next((i for i in range(r, len(M)) if not M[i][c].zero()), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]; iv_ = M[r][c].inv()
        for i in range(r + 1, len(M)):
            if not M[i][c].zero():
                f = M[i][c] * iv_; M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        r += 1
        if r == len(M): break
    return r
def addition_formula(B, a):
    """P_n(t) = sum_k gam[n,k] b_kn(u) b_kn(v) R_k(u,v,t), n<=a+2, as a polynomial identity: verified on a grid larger than the degree in each variable"""
    for n in range(0, a + 3, 2):
        P = geg(Fr(B.m - 2, 2), n); s = sum(P); P = [c / s for c in P]; pts = [Fr(i, n + 1) for i in range(n + 1)]
        for u in pts:
            for v in pts:
                if v > u: continue
                for t in pts:
                    r = sum((B.gam[n, k] * B.bv(k, u)[B.ns[k].index(n)] * B.bv(k, v)[B.ns[k].index(n)] * B.R(k, u, v, t) for k in range(n + 1)), Fr(0))
                    if r != sum((c * t ** i for i, c in enumerate(P)), Fr(0)): return False
    return True
def null_span(F):
    """The r selected columns span the moment vectors w1 alpha + (1-w1) beta of all poles and all configuration points, for EVERY weight w1 for which their pivot minor is nonzero (the latter is proved on every p-cell by tm_solve).
    Every (r+1)-minor of the matrix of all weighted columns is a polynomial of degree <= r+1 in w1; the exact rank is <= r at r+2 different rational w1, so all these minors vanish identically.
    Rows of the low degrees that vanish identically ('zero') are included."""
    out = {}
    for k in range(F.B.K + 1):
        M = [F.alpha(k, z, x, True) for z in F.C.reps for x in F.sig[z]]; r = len(F.cols[k]); out['k%d' % k] = r; assert r == len(F.J[k])
        for l in range(r + 2):
            w = Fr(l + 1, r + 3); assert rank_exact([[a * w + b * (1 - w) for a, b in zip(*c)] for c in M]) <= r, (k, r, w)
    return out
def pole_signatures(F):
    """all poles in one orbit see the same configuration: orbits of the reflection group (E7 and E6 cases), exact"""
    n1 = F.C.sz[0]; IP = F.C.IP; ok = True      # reflections in the first-orbit lines: x -> x-2(x.r)r permutes the lines; orbits by search
    seen = []
    # exact action in integers: S*IP = A + B sqrt(d), S = 12; all identities checked in exact integer arithmetic for every line and every reflection
    S = 12; A = np.array([[int(S * v.a) for v in r] for r in IP], np.int64); Bq = np.array([[int(S * v.b) for v in r] for r in IP], np.int64); d = QS.d
    ok &= all(QS(Fr(int(A[i, j]), S), Fr(int(Bq[i, j]), S)) == IP[i, j] for i in range(F.n) for j in range(F.n)); act = {}
    for r in range(n1):
        ta = S * A - 2 * (np.outer(A[:, r], A[r]) + d * np.outer(Bq[:, r], Bq[r])); tb = S * Bq - 2 * (np.outer(A[:, r], Bq[r]) + np.outer(Bq[:, r], A[r]))     # S^2*IP(s_r x, .)
        for x in range(F.n):
            hit = [y for y in range(F.n) if (ta[x] == S * A[y]).all() and (tb[x] == S * Bq[y]).all() or (ta[x] == -S * A[y]).all() and (tb[x] == -S * Bq[y]).all()]
            ok &= len(hit) == 1; act[r, x] = hit[0]
    for z in F.C.reps:
        orb = {z}; st = [z]
        while st:
            x = st.pop()
            for r in range(n1):
                y = act[r, x]
                if y not in orb: orb.add(y); st.append(y)
        seen.append(len(orb))
    return ok and seen == F.C.sz, seen
def pole_span_symmetry(F):
    """Every pole z of an orbit produces, up to sign, the same set of moment vectors as the orbit representative.  alpha(k,z,x) is a function of the multiset
    {(x_i.z, x_i.x, orbit of i)} and of x.z only; replacing x_i by -x_i leaves it fixed and replacing x or z by its negative multiplies it by (-1)^k.  Exact finite check on integer codes of the exact inner products."""
    ab = {}; sv = []
    for v, g in zip(F.absv, F.sgv): i = ab.setdefault(v, len(ab)); sv.append(0 if v.zero() else g * (i + 1))
    S = np.array(sv)[F.code]; orb = np.arange(F.n) >= F.C.sz[0]; m = 4 * len(ab) + 4
    def key(a, b, xz):
        s = np.where(a != 0, np.sign(a), np.where(b != 0, np.sign(b), 1)); return (tuple(np.sort(((a * s) * m + b * s) * 2 + orb).tolist()), int(xz))
    def sig(z): return {min(key(S[:, z] * e, S[:, x] * f, S[x, z] * e * f) for e in (1, -1) for f in (1, -1)) for x in range(F.n)}
    return [all(sig(z) == sig(F.C.reps[o]) for z in F.rng[o]) for o in (0, 1)]
def energy_formula(F):
    """symbolic proof (sympy, rational functions of q, P00, P01, P11) that for r=2-q and M=(r/2)Ma+(q/2)Mb+q r P the certificate's weights w satisfy (M w)_0=(M w)_1=E, E=(r/2)Ea+(q/2)Eb+q r Et: holds for every p and arbitrary P"""
    import sympy as sp
    q, a, b, c = sp.symbols('q a b c'); r = 2 - q; R = lambda x: sp.Rational(x.numerator, x.denominator); P = sp.Matrix([[a, b], [b, c]]); Ma = sp.Matrix(2, 2, lambda i, j: R(F.Ma[i][j])); Mb = sp.Matrix(2, 2, lambda i, j: R(F.Mb[i][j])); w0 = [R(x) for x in F.w0]; ka, kb = R(F.kapa), R(F.kapb)
    eGw = (a - b) * w0[0] + (b - c) * w0[1]; eGe = a + c - 2 * b
    if F.C.r_type: curv, Dd, pen = kb / 2, r, r * kb / 2
    else: curv = r * ka / 2 + q * kb / 2; Dd = q * r; pen = curv * q * r
    dh = -eGw / (curv + Dd * eGe); d = Dd * dh; w = sp.Matrix([w0[0] + d, w0[1] - d]); Et = pen * dh ** 2 + (w.T * P * w)[0]; E = r / 2 * R(F.Ea) + q / 2 * R(F.Eb) + q * r * Et; U = (r / 2 * Ma + q / 2 * Mb + q * r * P) * w
    M = r / 2 * Ma + q / 2 * Mb + q * r * P; A, B_, C = M[0, 0], M[1, 1], M[0, 1]      # and these are the closed formulas w1 = (B-C)/(A+B-2C), E = (AB-C^2)/(A+B-2C):
    return all(sp.cancel(sp.together(x)) == 0 for x in [U[0] - E, U[1] - E, w[0] - (B_ - C) / (A + B_ - 2 * C), E - (A * B_ - C ** 2) / (A + B_ - 2 * C)])
def triple_multiplicity(F, T, o):
    """sum of weights-classes: number of (x,y) with (x,y,z) of class T for z = representative of orbit o, split by the orbits of x and y"""
    z = F.C.reps[o]; c = 0
    for x in range(F.n):
        for y in range(F.n):
            t = (F.code[x, y], F.code[x, z], F.code[y, z]); s = sorted((F.absv[i] for i in t), key=lambda v: -float(I(v).mid)); sig = F.sgv[t[0]] * F.sgv[t[1]] * F.sgv[t[2]]; sig = 1 if s[2] == 0 else sig
            c += (tuple(s), sig) == T
    return c
def skipped_values(F):
    """the two omitted value equations follow from  sum_{x,y} W W F(x,y,z) = 0 (z in either orbit): their multiplicity matrix must be nonsingular (nonnegative multiplicities)"""
    T = [(tuple(QS.w(x) for x in t), g) for t, g in F.C.skip]; M = [[triple_multiplicity(F, t, o) for t in T] for o in (0, 1)]; return M
def energy_identity(cd, samples=9, damage=0):
    """E(p) used by the certificate minus the energy of the weighted configuration, computed independently with mpmath.iv at several p of the cell"""
    F = cd.F; a = F.C.a; bad = 0; mx = 0
    for i in range(samples):
        z = Fr(2 * i - samples + 1, samples); y = cd.cell.yc + cd.cell.rho * z; p = I(a + 1 + y); q, r = I(1 + y), I(1 - y); ev = lambda T: sum((x[()] * I(z) ** l for l, x in enumerate(T.c)), iv.mpf(0)) + iv.mpf([-1, 1]) * iv.mpf(float(T.e))
        w = [ev(x) for x in cd.w]; pw = lambda x: iv.mpf(0) if x.zero() else iexp(p * ilog(I(x))) if x != 1 else iv.mpf(1)
        M = [[sum((pw(x) * n for x, n in F.dist[i, j].items()), iv.mpf(0)) / F.C.sz[j] for j in (0, 1)] for i in (0, 1)]; U = [M[i][0] * w[0] + M[i][1] * w[1] for i in (0, 1)]
        E = r / 2 * I(F.Ea) + q / 2 * I(F.Eb) + q * r * ev(cd.Et) + iv.mpf(damage)
        for d in (U[0] - E, U[1] - E): lo, hi = lohi(d); bad += not (lo <= 0 <= hi); mx = max(mx, hi - lo)
    return bad == 0, mx
def check_all(F, B):
    r = {}; r['addition_formula'] = addition_formula(B, F.C.a); r['null_space_dimensions'] = null_span(F); r['pole_span_symmetry'] = pole_span_symmetry(F); r['energy_formula_for_all_p'] = energy_formula(F); r['orbits_transitive'], r['orbit_sizes'] = pole_signatures(F) if F.C.name != 'R3' else ('not needed: covered by pole_span_symmetry', F.C.sz); r['skipped_value_matrix'] = M = skipped_values(F); r['skipped_value_matrix_nonsingular'] = M[0][1] == M[1][0] == 0 and M[0][0] > 0 and M[1][1] > 0     # diagonal: each omitted class is seen from one orbit only, so unequal orbit weights do not matter
    r['two_point_coefficients'] = {'t^%d' % F.C.a: {k: str(v) for k, v in F.ca.items()}, 't^%d' % (F.C.a + 2): {k: str(v) for k, v in F.cb.items()}}; r['low_moments'] = F.lowtype; r['design_weights'] = [str(x) for x in F.w0]
    assert all(r['pole_span_symmetry']) and r['energy_formula_for_all_p'] is True and r['addition_formula'] and r['orbits_transitive'] and r['skipped_value_matrix_nonsingular']; return r
if __name__ == '__main__':
    from make_baseline import load; import time; t = time.time(); F, _, _ = load(sys.argv[1]); print(check_all(F, F.B)); TM.D = 12; cd = CellData(F, Fr(-15, 16), Fr(1, 16)); print('energy', energy_identity(cd), 'damaged', energy_identity(cd, damage=1e-12)); print('%.0fs' % (time.time() - t))
