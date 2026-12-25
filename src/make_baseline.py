"""Freeze the rational data of the certificate: basis, baseline theta0(y) (polynomial in y with dyadic coefficients) and projection matrix N.
Input: the floating-point kernel family of source_chanO.  Output: workspace/<case>_baseline.json.  Nothing here needs to be trusted."""
import sys, os, json
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, '..', 'scratch'))
from pfcert import *
import numpy.polynomial.chebyshev as Ch
def make(nm, deg, out, extra=()):
    """extra: list of 'file.npz' with kernel families on other p-ranges (fields lo,hi); family 0 is the whole-interval kernel"""
    from chano import Fam, S, E7 as FE7, R3 as FR3
    Fo = {'E7': FE7, 'R3': FR3}[nm](); P = Fo.P; C = {'E7': E7Case, 'R3': R3Case}[nm]()
    TM.D = 1; B = Basis(C.m, C.K, C.N, [c.T for c in P.ker.xc] if P.ker.xc else None); F = Family(C, B); E = F.eqs(); dyi = lambda A, b: [[str(int(round(float(x) * 2 ** b))) for x in r] for r in A]; fams = []
    for fn in [None] + list(extra):
        Fm = Fo
        if fn: Fm = Fam.__new__(Fam); Fm.P = P; d = np.load(fn, allow_pickle=False); Fm.y, Fm.Zm, Fm.lo, Fm.hi, Fm.J = d['y'], d['Zm'], float(d['lo']), float(d['hi']), int(d['J'])
        def th(q):
            x = Fm.x(q); o = []
            for k in range(B.K + 1):
                i, j = P.ker.iu[k]; A = np.zeros((B.dim[k],) * 2); v = x[P.ker.off[k]:P.ker.off[k] + len(i)]; A[i, j] = v; A[j, i] = v; o.append(A[np.ix_(F.II[k], F.II[k])][F.iu[k]])
            return np.concatenate(o)
        nn = 2 * deg + 3; mc, hw = (Fm.lo + Fm.hi) / 2, (Fm.hi - Fm.lo) / 2; z = np.cos(np.pi * (np.arange(nn) + .5) / nn); X = np.array([th(mc + hw * t) for t in z]); c = Ch.chebfit(z, X, deg); print('fit error', abs(Ch.chebval(z, c).T - X).max())
        pw = np.array([np.pad(Ch.cheb2poly(np.eye(deg + 1)[i]), (0, deg - i)) for i in range(deg + 1)]).T @ c      # coefficients in (y-center)/halfwidth
        fams.append(dict(center=str(Fr(mc) - 1), half=str(Fr(hw)), coef=dyi(pw, 48)))
    cd = CellData(F, Fr(0), Fr(1, 64)); M, _ = cd.system(E); M0 = mid(M.c[0]); sv = np.linalg.svd(M0)[1]; print('equations', M0.shape, 'singular values', sv[0], sv[-1]); N = np.linalg.pinv(M0)
    json.dump(dict(case=nm, m=C.m, a=C.a, K=C.K, N=C.N, basis=[[[str(x) for x in f] for f in fs] for fs in B.b], theta0_bits=48, theta0=fams, Nt_bits=30, Nt=dyi(N, 30)), open(out, 'w'))
def make_e6(deg, out, files, prob=((10, 22, 3), (7, 16, 2)), names=('E6A', 'E6B'), warm=None):
    """E6+E6*: two pieces with different bases, from the refitted kernels of Channel R (source_chanR); files = [(piece, file.npz), ...] in family order; warm = existing baseline whose basis is kept"""
    from chano import Fam, Prob
    pieces = []
    for pc, nm in enumerate(names):
        P = Prob('E6', *prob[pc]); C = CASES[nm](); TM.D = 1; B = Basis(C.m, C.K, C.N, [c.T for c in P.ker.xc]); F = Family(C, B); E = F.eqs(); dyi = lambda A, b: [[str(int(round(float(x) * 2 ** b))) for x in r] for r in A]; fams = []; cen = None
        for q, fn in files:
            if q != pc: continue
            Fm = Fam.__new__(Fam); Fm.P = P; d = np.load(fn, allow_pickle=False); Fm.y, Fm.Zm, Fm.lo, Fm.hi, Fm.J = d['y'], d['Zm'], float(d['lo']), float(d['hi']), int(d['J']); mc, hw = (Fm.lo + Fm.hi) / 2, (Fm.hi - Fm.lo) / 2; cen = cen or Fr(mc) - 1
            def th(q):
                x = Fm.x(q); o = []
                for k in range(B.K + 1):
                    i, j = P.ker.iu[k]; A = np.zeros((B.dim[k],) * 2); v = x[P.ker.off[k]:P.ker.off[k] + len(i)]; A[i, j] = v; A[j, i] = v; o.append(A[np.ix_(F.II[k], F.II[k])][F.iu[k]])
                return np.concatenate(o)
            nn = 2 * deg + 3; z = np.cos(np.pi * (np.arange(nn) + .5) / nn); X = np.array([th(mc + hw * t) for t in z]); c = Ch.chebfit(z, X, deg); pw = np.array([np.pad(Ch.cheb2poly(np.eye(deg + 1)[i]), (0, deg - i)) for i in range(deg + 1)]).T @ c
            print(nm, os.path.basename(fn), 'fit error %.1e' % abs(Ch.chebval(z, c).T - X).max(), 'largest entry %.1e' % abs(X).max()); fams.append(dict(center=str(Fr(mc) - 1), half=str(Fr(hw)), coef=dyi(pw, 48)))
        cd = CellData(F, cen, Fr(1, 64)); M, _ = cd.system(E); M0 = mid(M.c[0]); sv = np.linalg.svd(M0)[1]; print('equations', M0.shape, 'singular values %.2e %.2e' % (sv[0], sv[-1])); N = np.linalg.pinv(M0)
        pieces.append(dict(case=nm, m=C.m, a=C.a, K=C.K, N=C.N, basis=[[[str(x) for x in f] for f in fs] for fs in B.b], theta0_bits=48, theta0=fams, Nt_bits=30, Nt=dyi(N, 30)))
    json.dump(dict(case='E6', pieces=pieces), open(out, 'w'))
def load(path, piece=0):
    """baseline file: one case, or {"pieces": [...]} with a different kernel basis on different parts of the p-interval"""
    d = json.load(open(path)); d = d['pieces'][piece] if 'pieces' in d else d; C = CASES[d['case']](); assert (d['m'], d['a'], d['K'], d['N']) == (C.m, C.a, C.K, C.N); B = Basis(d['m'], d['K'], d['N'], stored=[[[Fr(x) for x in f] for f in fs] for fs in d['basis']]); F = Family(C, B)
    t0 = [(Fr(f['center']), Fr(f['half']), [[Fr(int(x), 2 ** d['theta0_bits']) for x in r] for r in f['coef']]) for f in d['theta0']]; Nt = np.array([[Fr(int(x), 2 ** d['Nt_bits']) for x in r] for r in d['Nt']], object); return F, t0, Nt
if __name__ == '__main__': make_e6(int(sys.argv[2]), sys.argv[3], [(int(x.split(',')[0]), x.split(',', 1)[1]) for x in sys.argv[4:]]) if sys.argv[1] == 'E6' else make(sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4:])
