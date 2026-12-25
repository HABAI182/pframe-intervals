"""Export of outward-rounded data for the branch-and-bound engine (all numbers computed with mpmath.iv or exact fractions).
usage: export_bb.py <baseline.json> <celldir> <outdir> [processes]"""
import os, sys, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from multiprocessing import Pool
from build_cells import *
SH, NS, MO = 18, 32, 7      # dyadic shells [2^-(s+1),2^-s], subintervals per shell, Taylor order with interval remainder
f2 = lambda x: '%r %r' % lohi(x)
def centers(F):
    """(value as exact dyadic, half width, tag): 8 root intervals, then one centre per contact coordinate"""
    L = [(Fr(2 * i + 1, 16), Fr(1, 16)) for i in range(8)]; cc = sorted({x for t, _ in F.T for x in t}, key=lambda x: float(I(x).mid)); tag = {}
    for x in cc: tag[x] = len(L); L.append((Fr(float(I(x).mid)), Fr(1, 16)))
    return L, tag
def common(F, out, file=None):
    L, tag = centers(F); B = F.B; o = ['%d %d %d' % (B.K, B.N, len(L))]
    for k in range(B.K + 1): o.append('%d %d ' % (B.dim[k], len(B.rk[k])) + ' '.join(f2(I(c)) for c in B.rk[k]))
    for c, h in L:
        o.append('%r %r' % (float(c), float(h)))
        for k in range(B.K + 1):
            for f in B.b[k]: g = shift_poly(f, c, h); g += [Fr(0)] * (B.N + 1 - len(g)); o.append(' '.join('0.0 0.0' if x == 0 else f2(I(x)) for x in g))
    o.append(str(len(F.T)))
    for t, sig in F.T:
        ex = [int(I(x).a == I(x).b and Fr(float(I(x).mid)) == x.rational()) for x in t]
        o.append('%d %s ' % (sig, F.kind[t, sig]) + ' '.join(str(tag[x]) for x in t) + ' ' + ' '.join(map(str, ex)))
    open(file or os.path.join(out, 'common.txt'), 'w').write('\n'.join(o))
def gdata(a, yc, rho, D):
    """Bernstein coefficients (index j) of p -> G_p^(m)(t)/m!"""
    TM.D = D; c = Cell(a, yc, rho); M = np.array(bern_matrix(D), object); BW = Iarr(M).dot(c.W); pm = iv.mpf([-1, 1]); o = []
    def ev(t, m):
        f, tail = c.f_coefs(t, m); f = np.array(f, object); e = c.rem(f, tail, t, m); return [(x + pm * iv.mpf(e)) / math.factorial(m) for x in BW.dot(f)]
    for s in range(SH):
        w = 2.0 ** (-s - 1) / NS
        for i in range(NS):
            lo = 2.0 ** (-s - 1) + i * w; ctr = lo + w / 2; rows = [ev(iv.mpf(ctr), m) for m in range(MO)] + [ev(iv.mpf([lo, lo + w]), MO)]
            for j in range(D + 1): o.append(' '.join(f2(r[j]) for r in rows))
    # intervals [0,tau]: bound of |G^(3)|/6 with sup t^al |ln t|^n/n! <= min(al^-n, value at tau when tau <= e^(-n/al))
    P = [abs(float(x)) for x in c.fall(3)]; al = a + 1 - 3; Ws = [float(x) for x in mag(BW).max(0)]; J = c.IMAX
    for s in range(3, SH + 1):
        tau = iv.mpf(2.0 ** -s); lt = -ilog(tau)
        def sup(n):
            b = fup(iv.mpf(1) / iv.mpf(al) ** n)
            return min(b, fup(tau ** al * lt ** n / math.factorial(n))) if float(lt.a.mid) * al > n + 1e-9 else b
        F_ = [sum(P[j] * sup(i - j) for j in range(len(P)) if i >= j) * INFL for i in range(J + 1)]
        tot = sum(Ws[i] * F_[i] for i in range(J + 1)) * INFL + max(sum(float(c.over[i]) * F_[i] for i in range(J + 1)) * INFL, c.integral_remainder_sup(3)) + sum(P) * fup(iv.mpf(1) / iv.mpf(al) ** (J - 2)) * 2 * (J + 8)
        o.append('%r' % math.nextafter(tot * INFL / 6, math.inf))
    return o
def cellout(a):
    path, cd, out = a; d = json.load(open(cd)); D = d['D']; aa = d['a']; o = ['%d' % D, ' '.join('%r %r' % tuple(x) for x in d['Et'])]
    for j in range(D + 1):
        for k in range(len(d['blocks'])):
            for r in d['blocks'][k][j]: o.append(' '.join('%r %r' % tuple(x) for x in r))
    o.append('%d %d %d' % (SH, NS, MO)); o += gdata(aa, Fr(d['yc']), Fr(d['rho']), D); open(os.path.join(out, os.path.basename(cd).replace('.json', '.txt')), 'w').write('\n'.join(o)); return cd
if __name__ == '__main__':
    path, cdir, out = sys.argv[1:4]; os.makedirs(out, exist_ok=True); t = time.time(); F, _, _ = load(path); F.eqs(); common(F, out); L = sorted(os.path.join(cdir, f) for f in os.listdir(cdir) if f.startswith('cell_') and f.endswith('.json'))
    with Pool(min(len(L), int(sys.argv[4]) if len(sys.argv) > 4 else 16)) as P:
        for c in P.imap_unordered(cellout, [(path, c, out) for c in L]): pass
    print('exported', len(L), 'cells in %.0fs' % (time.time() - t))
