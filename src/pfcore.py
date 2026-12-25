"""Exact data and rigorous Taylor-model algebra (mpmath.iv, outward rounding) for the uniform p-frame certificates.

Notation (a = left end of the open p-interval, p = a+1+y, -1<y<1, q = p-a = 1+y, r = a+2-p = 1-y)
  |t|^p = (r/2)|t|^a + (q/2)|t|^(a+2) + q r G_p(t).
A p-cell is y = yc + rho*z, -1<=z<=1.  A TM is  sum_l c[l] z^l + e  with interval coefficients c[l] and |e|<=rad (float upper bounds).
Everything in this file that enters the proof is a Fraction, an element of Q(sqrt 3) (class QS), or an mpmath.iv interval.
"""
import itertools, math, sys
if not __debug__ or sys.flags.optimize: raise SystemExit('python -O removes the assertions of this verifier: refusing to run')
from fractions import Fraction as Fr
from functools import lru_cache
import numpy as np
from mpmath import iv
iv.prec = 80

INFL = 1 + 1e-9     # inflation factor for sums/products of nonnegative floats (covers < 1e6 roundings of relative size 2^-52)

def I(x):
    """exact number -> interval"""
    if isinstance(x, Fr): return iv.mpf(x.numerator) / x.denominator
    if isinstance(x, QF): return x.iv()
    return iv.mpf(x)
_PAD = iv.mpf([-1, 1]) * iv.mpf(2) ** -66
def _pad(x): return x + (abs(x) + iv.mpf(2) ** -20) * _PAD
def ilog(x):
    """log with explicit safety margin.  mpmath.iv computes log and exp with about 10 guard bits but does not add the approximation error before the directed rounding
    (iv.exp misses the true value by up to about 1e-4 ulp in roughly 0.03 percent of random tests at 80 bits); the enclosure is therefore widened by 2^-66 relative, i.e. more than 10^4 ulp, plus 2^-86 absolute"""
    return _pad(iv.log(x))
def iexp(x): return _pad(iv.exp(x))
def Iarr(A):
    A = np.asarray(A, object); out = np.empty(A.shape, object)
    for i in np.ndindex(A.shape): out[i] = I(A[i])
    return out
def fup(x):   # upper float bound of |interval|
    lo, hi = float(x.a.mid), float(x.b.mid)
    return max(abs(lo), abs(hi)) * (1 + 1e-15) + 1e-300
def mag(A):
    A = np.asarray(A, object); out = np.empty(A.shape)
    for i in np.ndindex(A.shape): out[i] = fup(A[i])
    return out
def mid(A):
    A = np.asarray(A, object); out = np.empty(A.shape)
    for i in np.ndindex(A.shape): out[i] = float(A[i].mid)
    return out
def midiv(A):
    out = np.empty(A.shape, object)
    for i in np.ndindex(A.shape): out[i] = iv.mpf(A[i].mid.a if hasattr(A[i].mid, 'a') else A[i].mid)
    return out
def lohi(x):
    """outward float64 pair of an interval"""
    lo = float(x.a.mid); hi = float(x.b.mid)
    return math.nextafter(lo, -math.inf), math.nextafter(hi, math.inf)

class QS:
    """a+b sqrt(d), exact"""
    d = 3
    __slots__ = ('a', 'b')
    def __init__(s, a, b=0): s.a, s.b = Fr(a), Fr(b)
    @staticmethod
    def w(o): return o if isinstance(o, QS) else QS(o)
    def __add__(s, o): o = QS.w(o); return QS(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __neg__(s): return QS(-s.a, -s.b)
    def __sub__(s, o): return s + (-QS.w(o))
    def __rsub__(s, o): return QS.w(o) - s
    def __mul__(s, o): o = QS.w(o); return QS(s.a * o.a + QS.d * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__
    def inv(s): n = s.a * s.a - QS.d * s.b * s.b; return QS(s.a / n, -s.b / n)
    def __truediv__(s, o): return s * QS.w(o).inv()
    def __pow__(s, n):
        r = QS(1)
        for _ in range(n): r = r * s
        return r
    def __eq__(s, o): o = QS.w(o); return s.a == o.a and s.b == o.b
    def __hash__(s): return hash((s.a, s.b))
    def zero(s): return s.a == 0 and s.b == 0
    def rational(s): return s.a if s.b == 0 else None
    def iv(s): return I(s.a) + I(s.b) * iv.sqrt(QS.d)
class QT:
    """a + b s over Q(sqrt 5), a=(a0,a1), b=(b0,b1), s^2 = (5+2 sqrt 5)/15, exact (elements stored as 4 Fractions on 1, sqrt5, s, s sqrt5)"""
    __slots__ = ('c',)
    def __init__(s, a, b=0, c=0, d=0): s.c = (Fr(a), Fr(b), Fr(c), Fr(d))
    @staticmethod
    def w(o): return o if isinstance(o, QT) else QT(o)
    @staticmethod
    def m5(x, y): return (x[0] * y[0] + 5 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])
    def __add__(s, o): o = QT.w(o); return QT(*[x + y for x, y in zip(s.c, o.c)])
    __radd__ = __add__
    def __neg__(s): return QT(*[-x for x in s.c])
    def __sub__(s, o): return s + (-QT.w(o))
    def __rsub__(s, o): return QT.w(o) - s
    def __mul__(s, o):
        o = QT.w(o); a, b, c, d = s.c[:2], s.c[2:], o.c[:2], o.c[2:]; x = QT.m5(a, c); y = QT.m5(QT.m5(b, d), (Fr(1, 3), Fr(2, 15))); z = QT.m5(a, d); t = QT.m5(b, c); return QT(x[0] + y[0], x[1] + y[1], z[0] + t[0], z[1] + t[1])
    __rmul__ = __mul__
    def inv(s):
        cj = QT(s.c[0], s.c[1], -s.c[2], -s.c[3]); n = s * cj; k = n.c[0] ** 2 - 5 * n.c[1] ** 2; return cj * QT(n.c[0] / k, -n.c[1] / k)
    def __truediv__(s, o): return s * QT.w(o).inv()
    def __pow__(s, n):
        r = QT(1)
        for _ in range(n): r = r * s
        return r
    def __eq__(s, o): return s.c == QT.w(o).c
    def __hash__(s): return hash(s.c)
    def zero(s): return not any(s.c)
    def rational(s): return s.c[0] if not any(s.c[1:]) else None
    def iv(s): r5 = iv.sqrt(5); return I(s.c[0]) + I(s.c[1]) * r5 + (I(s.c[2]) + I(s.c[3]) * r5) * iv.sqrt((5 + 2 * r5) / 15)
QF = (QS, QT)

# ---------------------------------------------------------------- Taylor models in z
class TM:
    __slots__ = ('c', 'e')
    D = 8
    def __init__(s, c, e=None):
        s.c = [x if isinstance(x, np.ndarray) else _box(x) for x in c]; s.e = np.zeros(s.c[0].shape) if e is None else np.asarray(e, float)
    @staticmethod
    def const(A, isarr=True):
        A = Iarr(A); z = np.empty(A.shape, object); z[...] = iv.mpf(0); return TM([A] + [z.copy() for _ in range(TM.D)])
    @property
    def shape(s): return s.c[0].shape
    @property
    def T(s): return TM([x.T for x in s.c], s.e.T)
    def __getitem__(s, i):
        f = lambda x: x[i] if isinstance(x[i], np.ndarray) else _box(x[i])
        g = s.e[i]; return TM([f(x) for x in s.c], np.asarray(g, float))
    def __add__(s, o): return TM([x + y for x, y in zip(s.c, o.c)], (s.e + o.e) * INFL)
    def __sub__(s, o): return TM([x - y for x, y in zip(s.c, o.c)], (s.e + o.e) * INFL)
    def __neg__(s): return TM([-x for x in s.c], s.e)
    def mag(s): return (sum(mag(x) for x in s.c) + s.e) * INFL
    def lmul(s, A):   # constant interval matrix times TM
        return TM([np.dot(A, x) for x in s.c], np.dot(mag(A), s.e) * INFL)
    def rmul(s, A): return TM([np.dot(x, A) for x in s.c], np.dot(s.e, mag(A)) * INFL)
    def scale(s, a): a = I(a) if not isinstance(a, type(iv.mpf(0))) else a; return TM([x * a for x in s.c], s.e * fup(a) * INFL)
    def _prod(s, o, op):
        D = TM.D; n = [None] * (D + 1); ms = [mag(x) for x in s.c]; mo = [mag(x) for x in o.c]
        nzs = [m.any() and m.max() > 1e-290 for m in ms]; nzo = [m.any() and m.max() > 1e-290 for m in mo]
        e = op(sum(ms), o.e) + op(s.e, sum(mo) + o.e)
        for i in range(D + 1):
            for j in range(D + 1):
                if not (nzs[i] and nzo[j]):
                    e = e + op(ms[i], mo[j]) * 1.0; continue
                if i + j <= D:
                    t = op(s.c[i], o.c[j]); n[i + j] = t if n[i + j] is None else n[i + j] + t
                else: e = e + op(ms[i], mo[j])
        sh = np.shape(e)
        for l in range(D + 1):
            if n[l] is None: n[l] = np.empty(sh, object); n[l][...] = iv.mpf(0)
            elif not isinstance(n[l], np.ndarray): n[l] = _box(n[l])
        return TM(n, np.asarray(e, float) * INFL)
    def __matmul__(s, o): return s._prod(o, np.dot)
    def __mul__(s, o): return s._prod(o, np.multiply)
    def range(s):
        """interval enclosure over the cell"""
        out = np.empty(s.shape, object); u = iv.mpf([-1, 1])
        for i in np.ndindex(s.shape): out[i] = sum((x[i] * (u if l % 2 else iv.mpf([0, 1])) for l, x in enumerate(s.c) if l), s.c[0][i]) + iv.mpf([-1, 1]) * iv.mpf(float(s.e[i]))
        return out
def _box(x): z = np.empty((), object); z[()] = x; return z
def tmcat(L, axis): return TM([np.concatenate([x.c[l] for x in L], axis) for l in range(TM.D + 1)], np.concatenate([x.e for x in L], axis))
def tmstack(L): return TM([np.array([x.c[l][()] if x.c[l].shape == () else x.c[l] for x in L], object) for l in range(TM.D + 1)], np.array([x.e for x in L], float))

def tm_solve(M, B):
    """rigorous solution X of M X = B for EVERY p of the closed cell (existence, uniqueness and enclosure).  Y = approximate inverse (fixed matrix), Xh = explicit polynomial:
    kappa >= |I - Y M| on the whole cell, kappa < 1  =>  M(p) invertible and |X - Xh| <= |Y (B - M Xh)| / (1 - kappa),  the residual being enclosed over the whole cell with all Taylor remainders.
    Returns (X, certificate)"""
    C = np.linalg.inv(mid(M.c[0])); CI = Iarr(C); M1 = M.lmul(CI); B1 = B.lmul(CI); n = C.shape[0]; D = TM.D
    m = [mid(x) for x in M1.c]; b = [mid(x) for x in B1.c]; inv0 = np.linalg.inv(m[0]); X = []
    for l in range(D + 1): X.append(inv0 @ (b[l] - sum((m[i] @ X[l - i] for i in range(1, l + 1)), np.zeros_like(b[l]))))
    Xh = TM([Iarr(x) for x in X]); R = B1 - M1 @ Xh
    for _ in range(2):      # residual refinement (Xh stays an arbitrary explicit approximation; only the final residual matters)
        b = [mid(x) for x in R.c]; X = []
        for l in range(D + 1): X.append(inv0 @ (b[l] - sum((m[i] @ X[l - i] for i in range(1, l + 1)), np.zeros_like(b[l]))))
        Xh = TM([midiv(x + Iarr(y)) for x, y in zip(Xh.c, X)]); R = B1 - M1 @ Xh
    J = M1 - TM.const(np.array([[int(i == j) for j in range(n)] for i in range(n)], object)); Jm = J.mag(); v = np.ones(n)
    for _ in range(60): v = Jm @ v + 1e-3 * v.max(); v = v / v.max()          # weights of the norm |x| = max |x_i|/v_i (any positive v is valid)
    nrm = float(((Jm @ v) / v).max() * INFL)
    if not nrm < 0.9: raise ArithmeticError('cell too wide for the linear solve: %g' % nrm)
    Rm = R.mag(); err = v[:, None] * (Rm / v[:, None]).max(0) / (1 - nrm) * INFL       # |X - Xh| <= (1-|J|)^-1 |R| in that norm
    assert np.isfinite(err).all() and (v > 0).all() and err.shape == Rm.shape and (err >= Rm).all()
    return TM(Xh.c, err), dict(kappa=nrm, residual=float(Rm.max()), error=float(err.max()))
def tm_recip(f):
    """1/f for a scalar TM"""
    m = [float(x[()].mid) for x in f.c]; g = [1 / m[0]]
    for l in range(1, TM.D + 1): g.append(-sum(m[i] * g[l - i] for i in range(1, l + 1)) / m[0])
    g = TM([_box(iv.mpf(x)) for x in g])
    for _ in range(2): h = g + g * (TM.const(np.array(1, object)) - f * g); g = TM([midiv(x) for x in h.c])      # Newton refinement; g stays an arbitrary explicit polynomial
    d = float((TM.const(np.array(1, object)) - f * g).mag())
    assert d < .5; return TM(g.c, np.asarray(float(g.mag()) * d / (1 - d) * INFL))

# ---------------------------------------------------------------- exact kernel basis
def geg(lam, n):
    """coefficients (ascending) of C_n^lam, lam a Fraction"""
    a, b = [Fr(1)], [Fr(0), 2 * lam]
    if n == 0: return a
    for j in range(1, n):
        c = [Fr(0)] * (j + 2)
        for i, x in enumerate(b): c[i + 1] += 2 * (j + lam) * x / (j + 1)
        for i, x in enumerate(a): c[i] -= (j + 2 * lam - 1) * x / (j + 1)
        a, b = b, c
    return b
def dimh(M, k): return 1 if k == 0 else (2 if M == 2 else Fr(2 * k + M - 2, k + M - 2) * math.prod(Fr(M - 2 + i, i) for i in range(1, k + 1)))
def moment(m, n):
    """E x_1^n on S^(m-1)"""
    return Fr(0) if n % 2 else math.prod((Fr(2 * i + 1, m + 2 * i) for i in range(n // 2)), start=Fr(1))
def pmul(a, b):
    c = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): c[i + j] += x * y
    return c
def expect(m, a): return sum(c * moment(m, i) for i, c in enumerate(a))
def dy(x, bits): return Fr(round(float(x) * 2 ** bits), 2 ** bits)

class Basis:
    """b[k][i] = ascending power coefficients (Fractions, dyadic) of the i-th basis function of block k on u>=0; the function has parity (-1)^k.
    Rk = sum_j rk[k][j] A^(k-2j) B^j,  A = t-uv,  B = (1-u^2)(1-v^2)  (reproducing kernel of degree-k harmonics on S^(m-2))."""
    def __init__(s, m, K, N, extc=None, XP=3, stored=None):
        s.m, s.K, s.N = m, K, N; s.ns = [[n for n in range(0, N + 1, 2) if n >= k] for k in range(K + 1)]; s.b = []; s.gam = {}; half = Fr(m - 2, 2)
        for k in range(K + 1):
            fs = []
            for n in s.ns[k]:
                C = geg(half + k, n - k); w = pmul(C, C)
                for _ in range(k): w = pmul(w, [Fr(1), Fr(0), Fr(-1)])
                c2 = 1 / (expect(m, w) * dimh(m, n)); ct = stored[k][len(fs)][-1] / C[-1] if stored else dy(math.sqrt(c2), 48 - math.floor(math.log2(math.sqrt(c2))))
                s.gam[n, k] = c2 / ct ** 2     # P_n(x.y) = sum_k gam[n,k] b_kn(u) b_kn(v) R_k
                fs.append([ct * c for c in C]); assert not stored or fs[-1] == stored[k][len(fs) - 1]
            if extc is not None:
                for col in extc[k]:            # col = float coefficients on (polynomial part, raw extras)
                    f = [Fr(0)] * (N + 1); np_ = len(s.ns[k])
                    for i in range(np_):
                        for e, c in enumerate(fs[i]): f[e] += Fr(float(col[i])) * c
                    f = [dy(x, 50) for x in f]
                    for j in range(len(col) - np_): f[XP + 2 * j + k % 2] += dy(col[np_ + j], 50)
                    while f[-1] == 0: f.pop()
                    fs.append(f)
            if stored:                          # extra functions: any polynomial in |u| with terms |u|^e, e>=3 when e has the wrong parity
                for f in stored[k][len(fs):]:
                    assert all(c == 0 or e % 2 == k % 2 or e >= XP + k % 2 for e, c in enumerate(f)) and len(f) <= N + 1; fs.append(list(f))
            s.b.append(fs)
        for k in range(K + 1): s.ns[k] = s.ns[k] + [1000 + j for j in range(len(s.b[k]) - len(s.ns[k]))]
        s.rk = []; M = m - 1
        for k in range(K + 1):
            if M == 2: # 2 T_k (k>0)
                a, b = [Fr(1)], [Fr(0), Fr(1)]
                for _ in range(max(k - 1, 0)): c = [Fr(0)] + [2 * x for x in b]; c = [x - (a[i] if i < len(a) else 0) for i, x in enumerate(c)]; a, b = b, c
                g = a if k == 0 else [2 * x for x in b]
            else:
                g = geg(Fr(M - 2, 2), k); v = sum(g); g = [x * dimh(M, k) / v for x in g]
            s.rk.append([g[k - 2 * j] for j in range(k // 2 + 1)])
        s.dim = [len(n) for n in s.ns]
    def bv(s, k, u, sg=1, der=False):
        """(b_k(sg*u), derivative with respect to u) for u>=0 of any exact/interval type"""
        pw = [u * 0 + 1]
        for _ in range(s.N + 1): pw.append(pw[-1] * u)
        f = sg if k % 2 else 1; cv = (lambda x: x) if isinstance(u, (Fr, QS, QT, float)) else I
        v = [sum((cv(c * f) * pw[i] for i, c in enumerate(g) if c), pw[0] * 0) for g in s.b[k]]
        if not der: return v
        return v, [sum((cv(c * f * i) * pw[i - 1] for i, c in enumerate(g) if c and i), pw[0] * 0) for g in s.b[k]]
    def R(s, k, u, v, t):
        A = t - u * v; B = (1 - u * u) * (1 - v * v); cv = (lambda x: x) if isinstance(A, (Fr, QS, QT, float)) else I
        pa = [A * 0 + 1]; pb = [A * 0 + 1]
        for _ in range(k): pa.append(pa[-1] * A); pb.append(pb[-1] * B)
        return sum((cv(c) * pa[k - 2 * j] * pb[j] for j, c in enumerate(s.rk[k])), A * 0)
    def dR(s, k, u, v, t, du, dv, dt):
        A = t - u * v; X = 1 - u * u; Y = 1 - v * v; B = X * Y; dA = dt - du * v - u * dv; dB = -2 * u * du * Y - 2 * v * dv * X; pa = [iv.mpf(1)]; pb = [iv.mpf(1)]; out = iv.mpf(0)
        for _ in range(k): pa.append(pa[-1] * A); pb.append(pb[-1] * B)
        for j, c in enumerate(s.rk[k]):
            i = k - 2 * j
            if i: out += I(c) * i * pa[i - 1] * dA * pb[j]
            if j: out += I(c) * j * pb[j - 1] * dB * pa[i]
        return out
    def S(s, k, T, sig, d=None):
        """symmetric matrix S_k with  sum_cyc K = sum_k <A_k,S_k>  at (u,v,sig*w), T=(u,v,w)>=0;  with d: derivative along d in the coordinates (u,v,w)"""
        n = s.dim[k]; out = np.empty((n, n), object); out[...] = iv.mpf(0)
        for (i, j, l) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            # signs: replacing w by -w flips b_k by (-1)^k and R_k(a,b,c) -> the net effect is R_k(a,b,sig*c) with positive arguments
            a, b, c = T[i], T[j], T[l]
            if d is None:
                x, y = s.bv(k, a), s.bv(k, b); R = s.R(k, a, b, sig * c); M = np.outer(np.array(x, object), np.array(y, object)) * R
            else:
                (x, dx), (y, dy_) = s.bv(k, a, der=True), s.bv(k, b, der=True); R = s.R(k, a, b, sig * c); dR = s.dR(k, a, b, sig * c, d[i], d[j], sig * d[l])
                x, dx, y, dy_ = (np.array(z, object) for z in (x, dx, y, dy_)); M = np.outer(dx * d[i], y) * R + np.outer(x, dy_ * d[j]) * R + np.outer(x, y) * dR
            out = out + M
        return (out + out.T) * iv.mpf(0.5)

# ---------------------------------------------------------------- G_p and its t-derivatives as TMs on a cell
class Cell:
    IMAX = 60
    def __init__(s, a, yc, rho):
        s.a, s.yc, s.rho = a, Fr(yc), Fr(rho); D = TM.D; J = s.IMAX
        W = [[Fr(0)] * (J + 1) for _ in range(D + 1)]; s.over = np.zeros(J + 1)
        pw = [Fr(1)]
        for _ in range(J): pw.append(pw[-1] * s.yc)
        rp = [Fr(1)]
        for _ in range(J): rp.append(rp[-1] * s.rho)
        for i in range(J - 1):       # y^i = sum_l C(i,l) yc^(i-l) rho^l z^l
            co = [math.comb(i, l) * pw[i - l] * rp[l] for l in range(i + 1)]; ov = float(sum(abs(c) for c in co[D + 1:])) * INFL
            for ii in range(i + 2, J + 1, 2):
                for l in range(min(i, D) + 1): W[l][ii] -= co[l]
                s.over[ii] += ov * INFL
        s.W = Iarr(np.array(W, object))
        z = [Fr(0)] * (D + 1); z[0], z[1] = s.yc, s.rho; s.y = TM([_box(I(c)) for c in z]); one = TM.const(np.array(1, object)); s.q = one + s.y; s.r = one - s.y; s.one = one
    def fall(s, m):
        """(s)(s-1)..(s-m+1) at s = a+1+y, coefficients in y"""
        P = [Fr(1)]
        for j in range(m): P = pmul(P, [Fr(s.a + 1 - j), Fr(1)])
        return P
    def f_coefs(s, t, m, L=None):
        """coefficients f_i, i<=IMAX, of y -> d^m/dt^m t^(a+1+y) and a bound of sum_{i>IMAX} (i/2+1)|f_i|, for an interval t>0"""
        L = ilog(t) if L is None else L; J = s.IMAX; E = [iv.mpf(1)]
        for i in range(1, J + 1): E.append(E[-1] * L / i)
        P = s.fall(m); ta = t ** (s.a + 1 - m); f = [sum((I(P[j]) * E[i - j] for j in range(len(P)) if i >= j), iv.mpf(0)) * ta for i in range(J + 1)]
        l = fup(L); base = fup(ta) * sum(abs(float(x)) for x in P) * INFL; i0 = J + 1 - m; term = l ** i0 / math.factorial(i0); ratio = l / (i0 + 1) * (i0 / 2 + 5) / (i0 / 2 + 4)
        assert ratio < .9; tail = base * term * (J / 2 + 6) / (1 - ratio) * INFL * (m + 1)
        return f, tail
    def fall_sup(s, m):
        """bounds over s in [a,a+2] of |d^i/ds^i s(s-1)..(s-m+1)|, i = 0..m"""
        P = [abs(float(x)) for x in s.fall(m)]; return [sum(P[j] * math.perm(j, i) for j in range(i, len(P))) * INFL for i in range(m + 1)]
    def integral_remainder(s, t, m):
        """second, independent bound of the Taylor remainder in p of d^m/dt^m G_p(t) on the closed cell, 0<t<=1:  G_p(t) = -L^2 int t^(l0 a + l1 (a+2) + l2 p) over the simplex, L = log t, gives with n = D+3
        |remainder| <= rho^(D+1)/n! * sum_i C(n,i) sup|d^i/ds^i (s)_m| |L|^(n-i) t^(a-m)      (no division by q or r)"""
        n = TM.D + 3; L = fup(ilog(t)); assert float(t.b.mid) <= 1; return float(s.rho) ** (n - 2) / math.factorial(n) * sum(math.comb(n, i) * x * L ** (n - i) for i, x in enumerate(s.fall_sup(m))) * fup(t ** (s.a - m)) * INFL ** 3
    def integral_remainder_sup(s, m):
        """the same bound, uniform in 0<t<=1 (m < a), from sup t^c |log t|^k = (k/(e c))^k"""
        n = TM.D + 3; assert m < s.a; return float(s.rho) ** (n - 2) / math.factorial(n) * sum(math.comb(n, i) * x * ((n - i) / (2.718281828 * (s.a - m))) ** (n - i) for i, x in enumerate(s.fall_sup(m))) * INFL ** 3
    def rem(s, f, tail, t, m):
        """remainder used everywhere: series tail + the LARGER of the two bounds of the part of degree > D in z (valid as soon as one of the two derivations is right)"""
        return (max(float((s.over * mag(f)).sum()) * INFL, s.integral_remainder(t, m)) + tail) * INFL
    def G(s, t, m=0):
        """TM (scalar) of d^m/dt^m G_p(t), t>0 interval"""
        f, tail = s.f_coefs(t, m); f = np.array(f, object); c = s.W.dot(f); return TM([_box(x) for x in c], np.asarray(s.rem(f, tail, t, m)))

@lru_cache(None)
def bern_matrix(D):
    """z^i = sum_j M[j][i] B_j^D((1+z)/2)"""
    M = [[Fr(0)] * (D + 1) for _ in range(D + 1)]
    for j in range(D + 1):
        P = [Fr(1)]
        for _ in range(j): P = pmul(P, [Fr(1), Fr(1)])
        for _ in range(D - j): P = pmul(P, [Fr(1), Fr(-1)])
        for i in range(D + 1): M[j][i] = P[i] / math.comb(D, i)
    # exact check of the conversion as a polynomial identity (D+1 points) and of |M| <= 1
    for i in range(D + 1):
        for h in range(D + 1):
            u = Fr(h, D) if D else Fr(0); assert sum((M[j][i] * math.comb(D, j) * u ** j * (1 - u) ** (D - j) for j in range(D + 1)), Fr(0)) == (2 * u - 1) ** i
    assert all(abs(x) <= 1 for r in M for x in r); return M
def tm_bernstein(X):
    """list over j of (lo,hi)-interval arrays: X(p) = sum_j B_j(p) X_j(p), X_j(p) in the returned interval for every p"""
    D = len(X.c) - 1; M = bern_matrix(D); out = []; pm = iv.mpf([-1, 1])
    for j in range(D + 1):
        A = sum((X.c[i] * I(M[j][i]) for i in range(1, D + 1)), X.c[0]); A = A if isinstance(A, np.ndarray) else _box(A); E = np.empty(A.shape, object)
        for i in np.ndindex(A.shape): E[i] = A[i] + pm * iv.mpf(float(X.e[i]))
        out.append(E)
    return out

# ---------------------------------------------------------------- exact configurations
def e7_config():
    """E8 model: x.y values of normalised lines as exact elements of Q(sqrt 3); returns (IP matrix of QS, sizes)"""
    V = []
    for i in range(8):
        for j in range(i + 1, 8):
            for a in (2, -2):
                for b in (2, -2): v = [0] * 8; v[i], v[j] = a, b; V.append(tuple(v))
    V += [s for s in itertools.product((1, -1), repeat=8) if math.prod(s) == 1]      # E8 roots times 2
    r = V[0]; dot = lambda x, y: sum(a * b for a, b in zip(x, y)); L = [[], []]
    for v in V:
        d = dot(v, r)
        if d == 0 and tuple(-x for x in v) not in L[0]: L[0].append(v)
        if d == 4: w = tuple(2 * x - y for x, y in zip(v, r)); L[1].append(w) if tuple(-x for x in w) not in L[1] else None   # 4*(v-r/2), norm 16*3/2=24
    X = L[0] + L[1]; nr = [8] * len(L[0]) + [24] * len(L[1]); n = len(X); IP = np.empty((n, n), object); memo = {}
    for i in range(n):
        for j in range(n):
            d = dot(X[i], X[j]); k = (d, nr[i], nr[j])
            if k not in memo:
                if nr[i] == nr[j]: memo[k] = QS(Fr(d, nr[i]))
                else: memo[k] = QS(0, Fr(d, 24))        # sqrt(8*24)=8 sqrt 3 ; d/(8 sqrt3) = d sqrt3/24
            IP[i, j] = memo[k]
    return IP, [len(L[0]), len(L[1])]

def r3_config():
    """icosahedron (6) + dodecahedron (10) lines, inner products exact in Q(sqrt5)(s)"""
    ph = QT(Fr(1, 2), Fr(1, 2)); ip = ph - 1; o, z = QT(1), QT(0)          # golden ratio and its inverse
    ico = [v for s in (1, -1) for v in ((z, o, ph * s), (o, ph * s, z), (ph * s, z, o))]
    dod = [(QT(1), QT(a), QT(b)) for a in (1, -1) for b in (1, -1)] + [v for s in (1, -1) for v in ((z, ph, ip * s), (ph, ip * s, z), (ip * s, z, ph))]
    X = ico + dod; dot = lambda x, y: sum((a * b for a, b in zip(x, y)), QT(0)); n1 = dot(ico[0], ico[0]); assert all(dot(v, v) == n1 for v in ico) and all(dot(v, v) == 3 for v in dod)
    cr = QT(0, 0, Fr(3, 2), Fr(-1, 2)); assert cr * cr * n1 * 3 == 1 and float(I(cr).a.mid) > 0             # 1/sqrt(3 n1) = s (3-sqrt5)/2
    n = len(X); IP = np.empty((n, n), object)
    for i in range(n):
        for j in range(n): d = dot(X[i], X[j]); IP[i, j] = d / n1 if max(i, j) < 6 else (d / 3 if min(i, j) >= 6 else d * cr)
    return IP, [6, 10]

def e6_config():
    """E8 model: r, r2 = two roots with product -1; E6 = 36 root lines orthogonal to both, E6* = 27 lines = projections of the roots v with v.r=1, v.r2=0; inner products exact in Q(sqrt 6)"""
    V = []
    for i in range(8):
        for j in range(i + 1, 8):
            for a in (2, -2):
                for b in (2, -2): v = [0] * 8; v[i], v[j] = a, b; V.append(tuple(v))
    V += [s for s in itertools.product((1, -1), repeat=8) if math.prod(s) == 1]      # E8 roots times 2
    dot = lambda x, y: sum(a * b for a, b in zip(x, y)); r = V[0]; r2 = next(v for v in V if dot(v, r) == -4); L = [[], []]
    for v in V:
        d, e = dot(v, r), dot(v, r2)
        if d == 0 and e == 0 and tuple(-x for x in v) not in L[0]: L[0].append(v)
        if d == 4 and e == 0: w = tuple(3 * x - 2 * y - z for x, y, z in zip(v, r, r2)); assert tuple(-x for x in w) not in L[1]; L[1].append(w)     # 6*(v-(2r+r2)/3), norm 36*4/3=48
    assert [len(x) for x in L] == [36, 27] and all(dot(v, v) == 8 and dot(v, r) == dot(v, r2) == 0 for v in L[0]) and all(dot(v, v) == 48 and dot(v, r) == dot(v, r2) == 0 for v in L[1])
    X = L[0] + L[1]; nr = [8] * 36 + [48] * 27; n = len(X); IP = np.empty((n, n), object); memo = {}
    for i in range(n):
        for j in range(n):
            d = dot(X[i], X[j]); k = (d, nr[i], nr[j])
            if k not in memo: memo[k] = QS(Fr(d, nr[i])) if nr[i] == nr[j] else QS(0, Fr(d, 48))        # sqrt(8*48) = 8 sqrt 6;  d/(8 sqrt 6) = d sqrt6/48
            IP[i, j] = memo[k]
    return IP, [36, 27]
