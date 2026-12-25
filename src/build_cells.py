"""For every p-cell: rigorous Taylor models of the exact kernel, interval positive-definiteness of all blocks for all p in the closed cell, Bernstein export.
usage: build_cells.py <baseline.json> <outdir> <cells.json> [processes]     cells.json = [[p_lo, p_hi, baseline family index], ...]"""
import os, sys, json, time
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ[v] = '1'
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from multiprocessing import Pool
from pfcert import *
from make_baseline import load
import make_baseline
def shift_poly(c, yc, rho):
    """coefficients in z of sum c_i (yc+rho z)^i"""
    n = len(c); return [sum((c[i] * math.comb(i, l) * yc ** (i - l) * rho ** l for i in range(l, n)), Fr(0)) for l in range(n)]
def interval_pd(M):
    """interval Cholesky (LDL^T without pivoting): True proves that every symmetric matrix in the enclosure is positive definite; returns the smallest pivot lower bound"""
    n = len(M); A = M.copy(); mn = math.inf
    for i in range(n):
        d = A[i, i]; lo = lohi(d)[0]
        if not lo > 0: return False, lo
        mn = min(mn, lo)
        for r in range(i + 1, n):
            f = A[r, i] / d
            for c in range(i + 1, r + 1): A[r, c] = A[r, c] - f * A[i, c]
            for c in range(i + 1, r + 1): A[c, r] = A[r, c]
    return True, mn
def theta_cell(F, t0, Nt, yc, rho, D):
    """rigorous CellData with theta solved"""
    ct, hw, t0 = t0; TM.D = D; cd = CellData(F, yc, rho); E = F.eqs(); sh = [[Fr(0)] * F.nth for _ in range(max(D + 1, len(t0)))]
    for e in range(F.nth):
        for l, v in enumerate(shift_poly([r[e] for r in t0], (yc - ct) / hw, rho / hw)): sh[l][e] = v
    rem = np.array([sum(abs(float(sh[l][e])) for l in range(D + 1, len(sh))) for e in range(F.nth)]) * INFL
    cd.solve(E, TM([Iarr(np.array(sh[l], object)) for l in range(D + 1)], rem), Iarr(Nt)); return cd
def pd_blocks(cd, shift=None, info=None):
    """for every block: (positive definite for all p of the cell with 0<q, 0<r; smallest pivot; approximate smallest eigenvalue).  shift=s: the same for block - s*Id.
    Method 'series': polynomial minorants of 1/q, 1/r.  On a cell touching p=a or p=a+2 also method 'schur' (exact, see schur_end); either one is a proof, the better result is reported"""
    res = []; F = cd.F; y0, rho = cd.cell.yc, cd.cell.rho; end = y0 - rho == -1 or y0 + rho == 1; DP = 47 if end else TM.D + 1 - TM.D % 2     # higher Bernstein degree next to the singular ends
    def test(X):
        ok, mn, ev = True, math.inf, math.inf
        for M in tm_bernstein(X):
            o, p = interval_pd(M); ok &= o; mn = min(mn, p); ev = min(ev, float(np.linalg.eigvalsh(mid(M))[0]))
        return ok, mn, ev
    for k in range(F.B.K + 1):
        L = cd.lam_lower(k, DP); X = cd.AII(k); z = np.empty(X.shape, object); z[...] = iv.mpf(0); X = TM([x.copy() for x in X.c] + [z.copy() for _ in range(DP - TM.D)], X.e)
        for i in range(len(L)):
            for l in range(DP + 1): X.c[l][i, i] = X.c[l][i, i] + I(L[i][l])
            if shift is not None: X.c[0][i, i] = X.c[0][i, i] - iv.mpf(shift)
        r = test(X); how = 'series'
        if end:
            try:
                P, S, _, _ = cd.schur_end(k, shift); r2 = test(S)
                if P is not None: rp = test(P); r2 = (r2[0] and rp[0], min(r2[1], rp[1]), r2[2] if rp[0] else min(r2[2], rp[2]))
                if (r2[0], r2[2]) > (r[0], r[2]): r = r2; how = 'schur'
            except ArithmeticError: pass        # cell too wide for the inner solve: only the series result counts
        res.append(r)
        if info is not None: info.append(how)
    return res
LAST = LAST_INPUT = None
def work(a):
    global LAST, LAST_INPUT
    path, out, i, n, D, (lo, hi, fam, *pc) = a; t = time.time(); F, t0, Nt = load(path, pc[0] if pc else 0); LAST_INPUT = (t0, Nt); yc = (Fr(lo) + Fr(hi)) / 2 - F.C.a - 1; rho = (Fr(hi) - Fr(lo)) / 2; cd = theta_cell(F, t0[fam], Nt, yc, rho, D); LAST = cd; how = []; pd = pd_blocks(cd, info=how)
    w1 = lohi(cd.w[0].range()[()]); den = lohi(cd.den.range()[()]); blocks = []
    for k in range(F.B.K + 1):
        X = cd.full(k); blocks.append([[[[*lohi(x)] for x in r] for r in M] for M in tm_bernstein(X)])
    Et = [[*lohi(x[()])] for x in tm_bernstein(cd.Et)]
    d = dict(case=F.C.name, a=F.C.a, i=i, n=n, D=D, family=fam, yc=str(yc), rho=str(rho), p=[str(F.C.a + 1 + yc - rho), str(F.C.a + 1 + yc + rho)], pd=[bool(x[0]) for x in pd], min_pivot=[x[1] for x in pd], approx_min_eig=[x[2] for x in pd], positivity_method=how,
             solve_contraction=cd.nrm, solve_certificate=cd.cert, null_vector_solve={str(k): v for k, v in cd.vcert.items()}, theta_remainder=float(cd.theta.e.max()), w1=w1, stationarity_denominator=den, Et=Et, blocks=blocks, seconds=time.time() - t)
    json.dump(d, open(os.path.join(out, 'cell_%02d.json' % i), 'w')); del d['blocks']; return d
if __name__ == '__main__':
    path, out = sys.argv[1], sys.argv[2]; cells = json.load(open(sys.argv[3])); n = len(cells); os.makedirs(out, exist_ok=True); D = int(os.environ.get('DEG', '12')); sel = list(map(int, os.environ['CELLS'].split(','))) if 'CELLS' in os.environ else range(n)
    print('contiguous:', all(Fr(cells[i][1]) == Fr(cells[i + 1][0]) for i in range(n - 1)))
    with Pool(min(len(sel), int(sys.argv[4]) if len(sys.argv) > 4 else 16)) as P:
        for d in P.imap_unordered(work, [(path, out, i, n, D, cells[i]) for i in sel], 1):
            print(d['i'], d['p'], 'PD', all(d['pd']), [(k, m, '%.1e' % e) for k, (m, e) in enumerate(zip(d['positivity_method'], d['approx_min_eig'])) if m != 'series'], 'eig', '%.2e' % min(d['approx_min_eig']), 'pivot %.1e' % min(d['min_pivot']), 'contraction %.2e' % d['solve_contraction'], 'rem %.1e' % d['theta_remainder'], 'w1', d['w1'], 'Et width %.1e' % max(b - a for a, b in d['Et']), 't%.0f' % d['seconds'], flush=True)
