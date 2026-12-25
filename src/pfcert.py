"""Exact kernel family theta(p) on a p-cell, as rigorous Taylor models (mpmath.iv).

Total block:  B_k(p) = A_k(p) + Lam_k(p),  Lam_k = diag(kappa_n(p) gam[n,k]/(q r)),  kernel of F_p is q r B_k, kernel of F_p/(q r) is A_k.
Forced null vectors  B_k V_k = 0, V_k = moment vectors of the optimal measure.  With pivots J (V_J invertible) and H = V_I V_J^-1:
   B_k = [I;-H^T] (B_k)_II [I,-H],   so   B_k >= 0  <=>  (B_k)_II >= 0,
and the free unknowns are the entries of (A_k)_II.  theta(p) = theta0(p) + N^T y(p), y(p) = unique solution of the forced value/gradient equations.
"""
import json, sys, os
from pfcore import *
if os.environ.get('PF_CASE') == 'R3': QS = QT      # exact number field of the case

PIV_E6A = {0: [0, 6], 4: [2, 4], 5: [1], 6: [1, 2, 4], 8: [0, 1, 2, 3], 9: [1], 10: [0, 1, 2, 3]}; PIV_E6B = {0: [0, 6], 4: [2, 4], 5: [1], 6: [1, 2, 4]}      # pivot rows, chosen by column-pivoted QR of the moment matrix; never a row of degree 2, 4, 6
class E7Case:
    name = 'E7'; m, a, K, N = 7, 4, 7, 14; r_type = True      # d = r*dh  (E_a is flat on the weights)
    piv = {0: [0, 4], 4: [2], 5: [1], 6: [1, 2, 3]}
    skip = [((Fr(1, 2), Fr(1, 2), Fr(1, 2)), 1), ((Fr(1, 3), Fr(1, 3), Fr(1, 3)), 1)]
    def __init__(s): QS.d = 3; s.IP, s.sz = e7_config(); s.reps = (0, s.sz[0])

class R3Case:
    name = 'R3'; m, a, K, N = 3, 6, 8, 18; r_type = False     # d = q r dh
    piv = {0: [0, 6], 3: [3], 5: [2], 6: [2]}
    def __init__(s):
        s.IP, s.sz = r3_config(); s.reps = (0, s.sz[0]); i5 = QT(0, Fr(1, 5)); th = QT(Fr(1, 3)); s.skip = [((i5, i5, i5), 1), ((th, th, th), 1)]
class _E6Case:       # r_type as for E7: both orbits are projective 2-designs, so E_4 is flat on the weights
    m, a = 6, 4; r_type = True
    skip = [((Fr(1, 2), Fr(1, 2), Fr(1, 2)), 1), ((Fr(1, 4), Fr(1, 4), Fr(1, 4)), 1)]
    def __init__(s): QS.d = 6; s.IP, s.sz = e6_config(); s.reps = (0, s.sz[0])
class E6ACase(_E6Case): name = 'E6A'; K, N = 10, 22; piv = PIV_E6A       # used on [4, 9/2]
class E6BCase(_E6Case): name = 'E6B'; K, N = 7, 16; piv = PIV_E6B        # used on [9/2, 6]
CASES = {'E7': E7Case, 'R3': R3Case, 'E6A': E6ACase, 'E6B': E6BCase}
def _rat(x):
    v = x.rational(); assert v is not None, 'irrational moment'; return v
class Family:
    def __init__(s, case, basis):
        s.C, s.B = case, basis; IP = case.IP; n = len(IP); s.n = n; n1, n2 = case.sz; m, a = case.m, case.a
        # --- integer codes of the inner products
        vals = {}; s.code = np.zeros((n, n), int); s.vals = []
        for i in range(n):
            for j in range(n):
                x = IP[i, j]
                if x not in vals: vals[x] = len(s.vals); s.vals.append(x)
                s.code[i, j] = vals[x]
        s.ivals = [I(x) for x in s.vals]; s.absv = [x if float(I(x).mid) >= 0 else -x for x in s.vals]; s.sgv = [1 if float(I(x).mid) >= 0 else -1 for x in s.vals]
        rng = [range(0, n1), range(n1, n)]; s.rng = rng
        # pair distribution |ip| -> count, for each orbit pair (constant along the first orbit: checked)
        s.dist = {}
        for o in (0, 1):
            for o2 in (0, 1):
                ds = set()
                for z in rng[o]:
                    d = {}
                    for x in rng[o2]: k = s.absv[s.code[z, x]]; d[k] = d.get(k, 0) + 1
                    ds.add(frozenset(d.items()))
                assert len(ds) == 1; s.dist[o, o2] = dict(next(iter(ds)))
        mean = lambda o, o2, e: sum((x ** e * c for x, c in s.dist[o, o2].items()), QS(0)) * Fr(1, case.sz[o2])
        Mb = [[mean(i, j, a + 2) for j in (0, 1)] for i in (0, 1)]; Ma = [[mean(i, j, a) for j in (0, 1)] for i in (0, 1)]
        rat = lambda x: _rat(x)
        Mb = [[rat(x) for x in r] for r in Mb]; Ma = [[rat(x) for x in r] for r in Ma]; assert Mb[0][1] == Mb[1][0] and Ma[0][1] == Ma[1][0]
        s.Ea, s.Eb = moment(m, a), moment(m, a + 2); S = Mb[0][0] + Mb[1][1] - 2 * Mb[0][1]; w1 = (Mb[1][1] - Mb[0][1]) / S; s.w0 = (w1, 1 - w1); s.kapb = S; s.kapa = Ma[0][0] + Ma[1][1] - 2 * Ma[0][1]
        quad = lambda M, w: sum(M[i][j] * w[i] * w[j] for i in (0, 1) for j in (0, 1))
        assert quad(Mb, s.w0) == s.Eb and quad(Ma, s.w0) == s.Ea and s.kapb > 0; s.Ma, s.Mb = Ma, Mb
        assert (s.kapa == 0) == case.r_type
        # --- expansions |t|^a, |t|^(a+2) in P_n: c_n = E[t^a P_n]/E[P_n^2]
        P = {k: geg(Fr(m - 2, 2), k) for k in range(0, a + 3, 2)}; P = {k: [c / sum(v) for c in v] for k, v in P.items()}; s.Pn = P
        cf = lambda e, k: expect(m, pmul([Fr(0)] * e + [Fr(1)], P[k])) / expect(m, pmul(P[k], P[k]))
        s.ca = {k: cf(a, k) for k in P}; s.cb = {k: cf(a + 2, k) for k in P}; assert s.ca[a + 2] == 0 and s.ca[0] == s.Ea and s.cb[0] == s.Eb
        assert all(s.ca[k] > 0 for k in range(2, a + 1, 2)) and all(s.cb[k] > 0 for k in range(2, a + 3, 2))
        # --- which low moments vanish: sum over orbit pairs of P_n
        ev = lambda k, x: sum((c * x ** e for e, c in enumerate(P[k]) if c), QS(0)); s.lowtype = {}
        for k in range(2, a + 3, 2):
            Z = [[sum((ev(k, x) * c for x, c in s.dist[i, j].items()), QS(0)) * Fr(1, case.sz[j]) for j in (0, 1)] for i in (0, 1)]
            if all(Z[i][j].zero() for i in (0, 1) for j in (0, 1)): s.lowtype[k] = 'zero'      # both orbits kill degree k
            else:
                assert sum((Z[i][j] * s.w0[i] * s.w0[j] for i in (0, 1) for j in (0, 1)), QS(0)).zero(); s.lowtype[k] = 'd'   # killed by the design weights: moment proportional to d
        s.nullcols(); s.triples(); s.svec()
    # ---- moment vectors
    def alpha(s, k, z, x, exact):
        """[(1/N_o) sum_{i in orbit o} b_k(x_i.z) R_k(x_i.z, x.z, x_i.x)] for o=0,1"""
        out = []
        for o in (0, 1):
            cnt = {}
            for i in s.rng[o]: key = (s.code[i, z], s.code[i, x]); cnt[key] = cnt.get(key, 0) + 1
            tot = None
            for (c1, c2), mult in cnt.items():
                ty = (lambda c: s.vals[c]) if exact else (lambda c: s.ivals[c]); au = s.absv[c1] if exact else abs(s.ivals[c1])
                key = (k, c1, exact)
                if key not in s.bc: s.bc[key] = s.B.bv(k, au, s.sgv[c1])
                r = s.B.R(k, ty(c1), ty(s.code[x, z]), ty(c2)) * mult; v = [y * r for y in s.bc[key]]; tot = v if tot is None else [p + q for p, q in zip(tot, v)]
            out.append([(y * Fr(1, s.C.sz[o]) if exact else y / s.C.sz[o]) for y in tot])
        return out
    def nullcols(s):
        """numerical choice of independent WEIGHTED moment columns (z orbit representative, x in the configuration), at the design weights; that they span all moment vectors for every weight is proved in exact_checks.null_span.
        (In block 10 of E6 the pairs (alpha,beta) have rank 5 but the weighted vectors have rank 4 for every weight.)"""
        s.bc = {}; s.cols = {}; s.sig = {}
        for z in s.C.reps:
            seen = {}
            for x in range(s.n):
                key = tuple(sorted((s.code[i, z], s.code[i, x], int(i >= s.C.sz[0])) for i in range(s.n))) + (s.code[x, z],)
                seen.setdefault(key, x)
            s.sig[z] = sorted(seen.values())
        for k in range(s.B.K + 1):
            C = []; lab = []
            for z in s.C.reps:
                for x in s.sig[z]: al = s.alpha(k, z, x, False); C.append(mid(np.array(al[0], object)) * float(s.w0[0]) + mid(np.array(al[1], object)) * float(s.w0[1])); lab.append((z, x))
            C = np.array(C); chosen = []; R = C.copy()
            for _ in range(s.B.dim[k]):      # pivoted Gram-Schmidt within each pole class
                nr = np.linalg.norm(R, axis=1)
                if nr.max() < 1e-7: break
                i = int(nr.argmax()); chosen.append(lab[i]); v = R[i] / nr[i]; R = R - np.outer(R @ v, v)
            s.cols[k] = chosen
    def V(s, k):
        """interval matrices (alpha, beta) (dim x ncols), each column scaled by a float"""
        a, b = zip(*[s.alpha(k, z, x, False) for z, x in s.cols[k]]); A = np.array(a, object).T; Bt = np.array(b, object).T; sc = [1 / np.linalg.norm(mid(A[:, j]) * float(s.w0[0]) + mid(Bt[:, j]) * float(s.w0[1])) for j in range(A.shape[1])]
        for j, x in enumerate(sc): A[:, j] = A[:, j] * iv.mpf(float(x)); Bt[:, j] = Bt[:, j] * iv.mpf(float(x))
        return A, Bt
    # ---- contact triples in sector form ((u,v,w)>=0, sigma)
    def triples(s):
        S = {}; f = [float(I(x).mid) for x in s.absv]; X = s.code; n = s.n; sg = np.array(s.sgv)
        for i in range(n):
            for j in range(i, n):
                for k in range(j, n):
                    c = (X[i, j], X[i, k], X[j, k]); t = sorted((s.absv[y] for y in c), key=lambda y: -float(I(y).mid)); sig = int(sg[c[0]] * sg[c[1]] * sg[c[2]]); sig = 1 if t[2] == 0 else sig
                    key = (tuple(t), sig)
                    if key not in S: S[key] = (i, j, k)
        s.T = sorted(S, key=lambda K: [float(I(y).mid) for y in K[0]] + [K[1]]); s.Tex = S
    def eqs(s):
        """list of (triple, sigma, direction or None)"""
        out = []; skip = [(tuple(QS.w(x) for x in t), g) for t, g in s.C.skip]; s.kind = {}
        for (u, v, w), sig in s.T:
            det = QS(1) + 2 * sig * (u * v * w) - u * u - v * v - w * w; assert not det.zero() or True
            if (u, v, w) == (QS(1),) * 3: kd = 'corner'
            elif det.zero(): kd = 'boundary'
            else: kd = 'interior'
            s.kind[(u, v, w), sig] = kd
            if ((u, v, w), sig) not in skip: out.append(((u, v, w), sig, None))
            if kd == 'corner': continue
            G = [sig * v * w - u, sig * u * w - v, sig * u * v - w]        # half the gradient of det
            e = [[QS(int(i == j)) for j in range(3)] for i in range(3)]; Z = [x.zero() for x in (u, v, w)]
            # symmetric directions only: swap symmetry of equal entries, evenness in an entry when another entry is 0 and that entry is 0
            grp = []
            if u == v and v == w: grp = [[QS(1)] * 3]
            elif u == v: grp = [[QS(1), QS(1), QS(0)], e[2]]
            elif v == w: grp = [e[0], [QS(0), QS(1), QS(1)]]
            else: grp = [e[0], e[1], e[2]]
            nz = sum(Z)
            def triv(d):    # derivative vanishes by parity: moving only entries equal to 0 while another remaining entry is 0
                mv = [i for i in range(3) if not d[i].zero()]; return all(Z[i] for i in mv) and nz >= 2
            grp = [d for d in grp if not triv(d)]
            if kd == 'boundary':
                dn = [sum((d[i] * G[i] for i in range(3)), QS(0)) for d in grp]; new = []; ref = next((i for i, x in enumerate(dn) if not x.zero()), None)
                for i, d in enumerate(grp):
                    if i == ref: continue
                    f = dn[i] / dn[ref]; new.append([d[l] - f * grp[ref][l] for l in range(3)])
                grp = new
            for d in grp: out.append(((u, v, w), sig, d))
        return out
    def svec(s):
        s.J = {k: list(s.C.piv.get(k, [])) for k in range(s.B.K + 1)}
        s.II = {k: [i for i in range(s.B.dim[k]) if i not in s.J[k]] for k in range(s.B.K + 1)}; s.off = {}; o = 0; s.iu = {}
        for k in range(s.B.K + 1): n = len(s.II[k]); s.iu[k] = np.triu_indices(n); s.off[k] = (o, o + n * (n + 1) // 2); o += n * (n + 1) // 2
        s.nth = o

class CellData:
    """everything on one p-cell"""
    def __init__(s, F, yc, rho):
        s.F = F; C, B = F.C, F.B; s.cell = c = Cell(C.a, yc, rho); one = c.one; q, r = c.q, c.r; s.G0 = {}
        def Gv(x, m=0):
            if (x, m) not in s.G0: s.G0[x, m] = TM.const(np.array(0, object)) if x.zero() or (x == 1 and m == 0) else c.G(I(x), m)
            return s.G0[x, m]
        s.Gv = Gv
        # pair averages of G and the scaled weights
        P = [[None, None], [None, None]]
        for i in (0, 1):
            for j in (0, 1):
                t = TM.const(np.array(0, object))
                for x, n in F.dist[i, j].items(): t = t + Gv(x).scale(Fr(n, C.sz[j]))
                P[i][j] = t
        P[1][0] = P[0][1]; w0 = [I(x) for x in F.w0]
        eGw = (P[0][0] - P[1][0]).scale(w0[0]) + (P[0][1] - P[1][1]).scale(w0[1]); eGe = P[0][0] + P[1][1] - P[0][1].scale(2)
        if C.r_type: curv = TM.const(np.array(F.kapb / 2, object)); s.Dd = r; pen = r.scale(F.kapb / 2)
        else: curv = r.scale(F.kapa / 2) + q.scale(F.kapb / 2); s.Dd = q * r; pen = curv * q * r
        den = curv + s.Dd * eGe; s.den = den; dh = -(eGw * tm_recip(den)); d = s.Dd * dh; w = [TM.const(np.array(F.w0[0], object)) + d, TM.const(np.array(F.w0[1], object)) - d]
        s.dh, s.w = dh, w; s.Et = pen * dh * dh + P[0][0] * w[0] * w[0] + P[1][1] * w[1] * w[1] + (P[0][1] * w[0] * w[1]).scale(2)
        # H = V_I V_J^-1,  H_low = Dd * Hred
        s.H, s.LH, s.HLH, s.vcert = {}, {}, {}, {}
        for k in range(B.K + 1):
            J, II = F.J[k], F.II[k]
            if not F.cols[k]: assert not J; continue
            al, be = F.V(k); assert al.shape[1] == len(J); ns = B.ns[k]; base = al * w0[0] + be * w0[1]; dif = al - be; zero = iv.mpf(0)
            Vt = TM([base] + [np.full(base.shape, zero, object) for _ in range(TM.D)]) + TM([dif] + [np.full(base.shape, zero, object) for _ in range(TM.D)]) * _bc(d, base.shape)
            red = TM([dif] + [np.full(base.shape, zero, object) for _ in range(TM.D)]) * _bc(dh, base.shape); low = {i: F.lowtype[n] for i, n in enumerate(ns) if 0 < n <= C.a + 2}
            assert not any(i in low for i in J)
            Vinv, cert = tm_solve(Vt[J, :].T, TM.const(np.array([[int(i == j) for j in range(len(J))] for i in range(len(J))], object))); s.vcert[k] = cert; Vinv = Vinv.T     # V_J^-1
            HI = []; HR = {}
            for ii, i in enumerate(II):
                if low.get(i) == 'zero': HI.append(TM.const(np.zeros((1, len(J)), int)))
                elif low.get(i) == 'd': h = red[[i], :] @ Vinv; HR[ii] = h; HI.append(h * _bc(s.Dd, h.shape))
                else: HI.append(Vt[[i], :] @ Vinv)
            s.H[k] = tmcat(HI, 0); LH = []; hlh = TM.const(np.zeros((len(J), len(J)), int))
            for ii, i in enumerate(II):
                if ii in HR:
                    LD = s.lamD(ns[i], k); x = HR[ii] * _bc(LD, HR[ii].shape); LH.append(x); hlh = hlh + (HR[ii].T @ x) * _bc(s.Dd, hlh.shape)
                else: LH.append(TM.const(np.zeros((1, len(J)), int)))
            s.LH[k] = tmcat(LH, 0); s.HLH[k] = hlh
    def lamD(s, n, k):
        """Dd * kappa_n gam/(q r) as a smooth TM"""
        F = s.F; a = F.C.a; g = F.B.gam[n, k] / 3
        if F.C.r_type: assert n == a + 2; return TM.const(np.array(F.cb[n] / 2 * g, object))
        assert n <= a; return s.cell.r.scale(F.ca[n] / 2 * g) + s.cell.q.scale(F.cb[n] / 2 * g)
    def row(s, E):
        """(row over theta, constant):  value = avg(G) - Et - sum_k <A_k,S_k>  -> row.theta = rhs"""
        F = s.F; T, sig, d = E; iT = [I(x) for x in T]; parts = []; rhs = TM.const(np.array(0, object))
        if d is None:
            for x in T: rhs = rhs + s.Gv(x).scale(Fr(1, 3))
            rhs = rhs - s.Et; di = None
        else:
            di = [I(x) for x in d]
            for x, y, z in zip(T, d, di):
                if not y.zero() and not x.zero(): rhs = rhs + s.Gv(x, 1).scale(z / 3)
        for k in range(F.B.K + 1):
            S = F.Scache(k, T, sig, d, iT, di); II, J = F.II[k], F.J[k]; M = TM.const(np.zeros((len(II), len(II)), int)); M.c[0] = S[np.ix_(II, II)]
            if J:
                H = s.H[k]; X = H.rmul(S[np.ix_(J, II)]); M = M - X - X.T + H.rmul(S[np.ix_(J, J)]) @ H.T
                a = s.LH[k].rmul(S[np.ix_(J, II)]); rhs = rhs + _tr(a).scale(2); rhs = rhs - _tr(s.HLH[k].rmul(S[np.ix_(J, J)]))
            i, j = F.iu[k]; f = np.where(i == j, 1, 2); f2 = np.array([iv.mpf(int(x)) for x in f], object); parts.append(TM([x[i, j] * f2 for x in M.c], M.e[i, j] * f * INFL))
        return tmcat(parts, 0), rhs
    def system(s, eqs):
        R, b = zip(*[s.row(E) for E in eqs]); return tmstack(R), tmstack(b)
    def solve(s, eqs, th0, Nt):
        """th0: TM vector (nth), Nt: exact matrix (nth x neq) as intervals"""
        M, b = s.system(eqs); s.M_, s.b_ = M, b; res = b - _mv(M, th0); y, s.cert = tm_solve(M.rmul(Nt), TM([x[:, None] for x in res.c], res.e[:, None])); s.nrm = s.cert['kappa']; y = y[:, 0]; s.ysol = y
        s.theta = th0 + y.lmul(Nt); return s.theta
    def AII(s, k):
        a, b = s.F.off[k]; n = len(s.F.II[k]); i, j = s.F.iu[k]; t = s.theta[slice(a, b)]; out = []
        for x in t.c: M = np.empty((n, n), object); M[i, j] = x; M[j, i] = x; out.append(M)
        e = np.zeros((n, n)); e[i, j] = t.e; e[j, i] = t.e; return TM(out, e)
    def full(s, k):
        F = s.F; A = s.AII(k); II, J = F.II[k], F.J[k]
        if not J: return A
        H = s.H[k]; AIJ = -(A @ H) - s.LH[k]; AJJ = H.T @ (A @ H) + s.HLH[k]; n = F.B.dim[k]; perm = np.argsort(II + J); X = tmcat([tmcat([A, AIJ], 1), tmcat([AIJ.T, AJJ], 1)], 0); return X[np.ix_(perm, perm)]
    def lam_lower(s, k, D=None):
        """exact polynomial minorants in z (list over II of ascending Fractions, degree D) of Lam_k on the cell, valid for all 0<q, 0<r:
        1/q = sum_i (qh-q)^i/qh^(i+1), expanded at the RIGHT end qh of the cell: all terms are nonnegative for 0<q<=qh, so every truncation is a lower bound (same for 1/r).
        The last degree is required to be odd as well (then the bound does not depend on the point of expansion), and 1 - q T(z) = ((1-z) rho/qh)^(D+1) >= 0 is checked as an exact polynomial identity.
        One-sided: used for block positivity only, never exported to the engine."""
        F = s.F; a = F.C.a; rho = s.cell.rho; qh = 1 + s.cell.yc + rho; rh = 1 - s.cell.yc + rho; D = TM.D + 1 - TM.D % 2 if D is None else D; assert D % 2 == 1, 'last degree of the truncated geometric series must be odd'
        def trunc(h, sg):     # h - (.) = rho (1 - sg z)
            out = [Fr(0)] * (D + 1); P = [Fr(1)]
            for i in range(D + 1):
                for l, c in enumerate(P): out[l] += c / h ** (i + 1)
                P = pmul(P, [rho, -sg * rho])
            lhs = pmul(out, [h - rho, sg * rho]); lhs = [-x for x in lhs]; lhs[0] += 1; assert lhs == [c / h ** (D + 1) for c in P] and h > 0      # 1 - (.) T = (h-(.))^(D+1)/h^(D+1), even power
            return out
        iq, ir = trunc(qh, 1), trunc(rh, -1); out = []
        for i in F.II[k]:
            n = F.B.ns[k][i]; out.append([(F.ca[n] / 2 * x + F.cb[n] / 2 * y) * F.B.gam[n, k] / 3 for x, y in zip(iq, ir)] if 0 < n <= a + 2 else [Fr(0)] * (D + 1))
        return out
def schur_end(s, k, shift=None):
    """exact positivity test at a singular end, no truncated series.  With v = q (cell starting at p=a) or v = r (cell ending at p=a+2) the reduced block is
        X(p) = R(p) + diag(c)/v,   c_i > 0 on the low degrees L, c_i = 0 on the rest H,   R smooth up to the end.
    For v>0:  X > 0  <=>  P = v R_LL + diag(c_L) > 0  and  S = R_HH - v R_HL P^-1 R_LH > 0.  P and S are Taylor models on the CLOSED cell.  shift: the same test for X - shift*Id.  Returns (P, S, H, L); L may be empty"""
    F = s.F; a = F.C.a; y0, rho = s.cell.yc, s.cell.rho; left = y0 - rho == -1; assert left or y0 + rho == 1; v, w = (s.cell.q, s.cell.r) if left else (s.cell.r, s.cell.q); cs, cr = (F.ca, F.cb) if left else (F.cb, F.ca); iw = tm_recip(w)
    R = s.AII(k); n = R.shape[0]; ns = [F.B.ns[k][i] for i in F.II[k]]; sg = [cs[m] / 6 * F.B.gam[m, k] if 0 < m <= a + 2 else Fr(0) for m in ns]; rg = [cr[m] / 6 * F.B.gam[m, k] if 0 < m <= a + 2 else Fr(0) for m in ns]; assert all(x >= 0 for x in sg + rg)
    add = TM([np.full((n, n), iv.mpf(0), object) for _ in range(TM.D + 1)])
    for i in range(n):
        t = iw.scale(rg[i])
        for l in range(TM.D + 1): add.c[l][i, i] = t.c[l][()]
        add.e[i, i] = float(t.e)
        if shift is not None: add.c[0][i, i] = add.c[0][i, i] - iv.mpf(shift)
    R = R + add; L = [i for i in range(n) if sg[i] > 0]; H = [i for i in range(n) if sg[i] == 0]
    if not L: return None, R, H, L
    P = R[np.ix_(L, L)] * _bc(v, (len(L),) * 2) + TM.const(np.array([[sg[i] if i == j else Fr(0) for j in L] for i in L], object)); RLH = R[np.ix_(L, H)]; Y, _ = tm_solve(P, RLH); return P, R[np.ix_(H, H)] - (RLH.T @ Y) * _bc(v, (len(H),) * 2), H, L
def _bc(x, sh):   # broadcast scalar TM
    return TM([np.full(sh, y[()], object) for y in x.c], np.full(sh, float(x.e)))
def _tr(X):
    n = X.shape[0]; return TM([_box(sum((x[i, i] for i in range(n)), iv.mpf(0))) for x in X.c], np.asarray(sum(float(X.e[i, i]) for i in range(n)) * INFL))
def _mv(M, x):
    r = M @ TM([y[:, None] for y in x.c], x.e[:, None]); return r[:, 0]
from pfcore import _box
def _Scache(F, k, T, sig, d, iT, di):
    if not hasattr(F, '_S'): F._S = {}
    key = (k, T, sig, None if d is None else tuple(d))
    if key not in F._S: F._S[key] = F.B.S(k, iT, sig, di)
    return F._S[key]
Family.Scache = _Scache
CellData.schur_end = schur_end
