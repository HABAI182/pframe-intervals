"""End-to-end rigorous verification of the p-frame energy statement for one configuration on a whole open p-interval.

Stage 1  exact arithmetic: configuration, two-point data, null-space dimensions, addition formula, transitivity, redundancy of the two omitted equations.
Stage 2  mpmath.iv, for every p-cell (closed cells covering [a,a+2]): exact kernel family theta(p) (unique solution of the forced equations), positive definiteness of
         every reduced block for all p in the cell, contact residuals, weights in (0,1), energy identity, outward-rounded export.
Stage 3  branch and bound (src/bb/main.rs, outward-rounded f64 intervals): F_p(T)/(q r) >= 0 for all p in the cell and all Gram triples T, both sign sectors.
Stage 4  cross-check of the stage 3 tensors against a direct, unscaled mpmath.iv evaluation.
Damaged certificates are tested on EVERY cell inside stage 2; engine-level damage is in negative_controls.py.
"""
import os, sys, json, time, subprocess, hashlib, random
if not __debug__ or sys.flags.optimize: raise SystemExit("python -O removes the assertions of this verifier: refusing to run")
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ.setdefault(v, '1')
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from multiprocessing import Pool
from build_cells import *
from export_bb import common, cellout
from exact_checks import check_all, energy_identity
import build_cells as BC
D_ = 12
GATE = 5e-13      # admissible |residual| over the whole cell of the forced equations, and admissible enclosure radius of theta(p)
def zero_inside(c, e, depth=6):
    """True proves: |sum_l c_l z^l| <= e for ALL z in [-1,1], i.e. the Taylor-model enclosure contains 0 at every p of the cell (Bernstein form with subdivision; no sampling)"""
    b = [sum((c[i] * I(bern_matrix(len(c) - 1)[j][i]) for i in range(1, len(c))), c[0]) for j in range(len(c))]
    def rec(b, d):
        if all(fup(x) <= e for x in b): return True
        if d == 0 or max(abs(lohi(x)[0]) for x in (b[0], b[-1])) > 2 * e + 1e-300: return False
        L, R, w = [], [], list(b)
        while w: L.append(w[0]); R.append(w[-1]); w = [(x + y) / 2 for x, y in zip(w, w[1:])]
        return rec(L, d - 1) and rec(R[::-1], d - 1)
    return rec(b, depth)
def contact_rows(cd):
    """rows of all forced equations plus the two omitted value equations: (M, b, is_value_row)"""
    F = cd.F; eq = F.eqs()
    if not hasattr(cd, '_rows'):
        R, b = zip(*[cd.row((tuple(QS_(F).w(x) for x in t), g, None)) for t, g in F.C.skip]); cat = lambda X, Y: TM([np.concatenate([x, y]) for x, y in zip(X.c, Y.c)], np.concatenate([X.e, Y.e])); cd._rows = cat(cd.M_, tmstack(R)), cat(cd.b_, tmstack(b)), np.array([e[2] is None for e in eq] + [True] * len(R))
    return cd._rows
def contact_residuals(cd, th=None, dE=(0., 0.)):
    """residual of every forced equation over the whole cell (value and gradient at ALL contact triples): (proved: the enclosure contains 0 at EVERY p of the closed cell, largest modulus over the cell).  dE = damage (constant, slope in z) of E(p)/(q r)"""
    from pfcert import _mv
    M, b, val = contact_rows(cd); v = b - _mv(M, cd.theta if th is None else th); ok = True; mx = 0.
    for l in (0, 1):
        if dE[l]: v.c[l] = np.array([x - iv.mpf(dE[l]) if f else x for x, f in zip(v.c[l], val)], object)
    for r in v.range(): lo, hi = lohi(r); mx = max(mx, abs(lo), abs(hi))
    for i in range(v.shape[0]): ok &= zero_inside([c[i] for c in v.c], float(v.e[i]))       # the true residual vanishes for EVERY p, hence 0 must lie in the enclosure at each single p, not only in the range over the cell
    return ok, mx
def accept_solve(d):
    """the solve certificates: kappa = |I - Y M(p) N| < 1 on the whole cell (theta(p) exists, is unique and solves the forced equations identically in p), radius |Y residual|/(1-kappa) small; the same for the pivot minors of the null vectors"""
    L = [d['solve_certificate']] + list(d['null_vector_solve'].values()); return all(c['kappa'] < .9 and c['error'] < GATE for c in L) and d['theta_remainder'] < GATE
def accept_contacts(x): return x[0] and x[1] < GATE
def drop_equation(cd, i, t0, Nt):
    """kernel obtained when forced equation i is left out of the projection"""
    from pfcert import _mv
    F = cd.F; keep = [j for j in range(len(F.eqs())) if j != i]; ct, hw, c = t0; D = TM.D; sh = np.array([shift_poly([r[e] for r in c] + [Fr(0)] * (D + 1 - len(c)), (cd.cell.yc - ct) / hw, cd.cell.rho / hw) for e in range(F.nth)], object).T
    assert sh.shape[0] == D + 1; th0 = TM([Iarr(x) for x in sh]); M = cd.M_[keep, :]; N = Iarr(Nt)[:, keep]; res = cd.b_[keep] - _mv(M, th0); y, _ = tm_solve(M.rmul(N), TM([x[:, None] for x in res.c], res.e[:, None])); return th0 + y[:, 0].lmul(N)
def python_controls(cd, i0, t0, Nt):
    """damaged certificates on one cell; value = [rejected, reason]"""
    F = cd.F; o = {}; put = lambda k, ok, why: o.__setitem__(k, [bool(not ok), why])
    q = F.eqs(); vq = [j for j, y in enumerate(q) if y[2] is None]; i = vq[i0 % len(vq)]; x = contact_residuals(cd, drop_equation(cd, i, t0, Nt)); put('contact triple %s omitted from the projection: contact equalities' % ([round(float(I(y).mid), 4) for y in q[i][0]] + [q[i][1]]), accept_contacts(x), 'residual %.2e' % x[1])
    x = contact_residuals(cd); assert accept_contacts(x) and energy_identity(cd)[0]; good = pd_blocks(cd); assert all(y[0] for y in good); eigs = [y[2] for y in good]       # the undamaged cell passes the same tests
    for s in (1e-10, 1e-12):
        x = energy_identity(cd, damage=s); put('E*(p) + %g: energy identity' % s, x[0], 'enclosure width %.1e' % x[1]); x = contact_residuals(cd, dE=(s, 0.)); put('E*(p)/(qr) + %g: contact equalities' % s, accept_contacts(x), 'residual %.2e' % x[1])
    for s in (1e-10, 1e-12): x = contact_residuals(cd, dE=(0., s)); put('slope in p of E*(p)/(qr) changed by %g per half cell: contact equalities' % s, accept_contacts(x), 'residual %.2e' % x[1])
    Et = cd.Et; c = [x for x in Et.c]; c[1] = c[1] + iv.mpf(1e-10); cd.Et = TM(c, Et.e); x = energy_identity(cd); cd.Et = Et; put('slope in p of E*(p)/(qr) changed by 1e-10 per half cell: energy identity', x[0], 'enclosure width %.1e' % x[1])
    k = int(np.argmin(eigs)); A = mid(cd.AII(k).c[0]) + np.diag([float(x[0]) for x in cd.lam_lower(k, 47)]); w, V = np.linalg.eigh(A); m = int(np.argmax(abs(V[:, 0]))); dl = 1.1 * w[0] / V[m, 0] ** 2; th = cd.theta; a, b = F.off[k]; pos = a + [n for n, (i, j) in enumerate(zip(*F.iu[k])) if i == j == m][0]; A[m, m] -= dl
    tc = [x.copy() for x in th.c]; tc[0][pos] = tc[0][pos] - iv.mpf(float(dl)); cd.theta = TM(tc, th.e); x = pd_blocks(cd); cd.theta = th; put('one diagonal entry of block %d lowered by %.2e (smallest eigenvalue becomes %.1e): interval positivity' % (k, dl, np.linalg.eigvalsh(A)[0]), all(y[0] for y in x), 'block %d pivot %.1e' % (k, x[k][1]))
    ev = min(eigs); put('all blocks shifted by -1.01 x smallest eigenvalue: interval positivity', all(x[0] for x in pd_blocks(cd, shift=1.01 * ev)), 'shift %.2e' % (1.01 * ev))
    for l, nm in ((0, 'one kernel entry + 1e-9'), (1, 'slope in p of one kernel entry + 1e-9')): tc = [x.copy() for x in th.c]; tc[l][5] = tc[l][5] + iv.mpf(1e-9); x = contact_residuals(cd, TM(tc, th.e)); put(nm + ' after projection: contact equalities', accept_contacts(x), 'residual %.2e' % x[1])
    w = cd.w; e = TM.const(np.array(Fr(1, 10 ** 10), object)); cd.w = [w[0] + e, w[1] - e]; x = energy_identity(cd); cd.w = w; put('orbit weights moved by 1e-10: stationarity', x[0], 'enclosure width %.1e' % x[1])
    return o
def QS_(F): return type(F.vals[0])
def direct_value(cd, p, T, sig, damage=None):
    """[avg|t|^p - E(p) - sum_cyc K_total]/(q r) at one p and one Gram triple, from the unscaled blocks q r A + diag(kappa); independent of the tensor code"""
    F = cd.F; a = F.C.a; B = F.B; y = Fr(p) - a - 1; z = (y - cd.cell.yc) / cd.cell.rho; q, r = 1 + y, 1 - y; ev = lambda X: sum((x * I(z) ** l for l, x in enumerate(X.c) if l), X.c[0]); pm = iv.mpf([-1, 1]); t = [iv.mpf(x) for x in T]
    pw = lambda x: iexp(I(Fr(p)) * ilog(x)); s = sum((pw(x) for x in t), iv.mpf(0)) / 3; Et = ev(cd.Et); Et = Et[()] if hasattr(Et, 'shape') else Et; E = I(r / 2 * F.Ea + q / 2 * F.Eb) + I(q * r) * (Et + pm * float(cd.Et.e)); s = s - E; st = [t[0], t[1], t[2] * sig]
    for k in range(B.K + 1):
        X = s_full(cd, k); A = ev(X); n = B.dim[k]
        M = [[I(q * r) * (A[i, j] + pm * float(X.e[i, j])) for j in range(n)] for i in range(n)]
        for i, nn in enumerate(B.ns[k]):
            if 0 < nn <= a + 2: M[i][i] = M[i][i] + I((F.ca[nn] * r / 2 + F.cb[nn] * q / 2) / 3 * B.gam[nn, k])
        for (i, j, l) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            bx = B.bv(k, abs(st[i]), -1 if (i == 2 and sig < 0) else 1); by = B.bv(k, abs(st[j]), -1 if (j == 2 and sig < 0) else 1); R = B.R(k, st[i], st[j], st[l])
            s = s - sum((bx[u] * M[u][v] * by[v] for u in range(n) for v in range(n)), iv.mpf(0)) * R
    return s / I(q * r)
def s_full(cd, k):
    if not hasattr(cd, '_full'): cd._full = {}
    if k not in cd._full: cd._full[k] = cd.full(k)
    return cd._full[k]
def cell_job(a):
    path, cdir, bdir, i, n, cell = a; t = time.time(); d = BC.work((path, cdir, i, n, D_, cell)); cd = BC.LAST; F = cd.F; yc, rho = cd.cell.yc, cd.cell.rho; assert TM.D == D_
    d['contact_residuals_contain_zero'], d['contact_residual_max'] = contact_residuals(cd); d['energy_identity'], d['energy_identity_width'] = energy_identity(cd); cellout((path, os.path.join(cdir, 'cell_%02d.json' % i), bdir)); assert TM.D == D_
    # cross-check values
    rnd = random.Random(1000 + i); pts = []
    for _ in range(4):
        while True:
            T = sorted((rnd.randrange(1, 2 ** 20) / 2 ** 20 for _ in range(3)), reverse=True); sg = rnd.choice((1, -1))
            if 1 + 2 * sg * T[0] * T[1] * T[2] - sum(x * x for x in T) > 0: break
        z = Fr(rnd.randrange(-999, 1000), 1000); p = F.C.a + 1 + yc + rho * z; pts.append((T, sg, str(z), [*lohi(direct_value(cd, p, T, sg))]))
    d['probe'] = pts; t0, Nt = BC.LAST_INPUT; d['seconds_proof'] = time.time() - t; d['controls'] = python_controls(cd, i, t0[cell[2]], Nt)
    d['seconds'] = time.time() - t; return d
def exact_job(a): t = time.time(); F, _, _ = load(*a); F.eqs(); return check_all(F, F.B), time.time() - t
def engine(common_file, out, files, threads=30, maxl=22, damage=None, probe=None):
    """proof mode unless damage / probe is given (the engine itself refuses DAMAGE or PROBE in the environment)"""
    opt = ['--control', damage] if damage else ['--probe', probe] if probe else []
    if os.path.exists(out): os.remove(out)
    r = subprocess.run([os.path.join(HERE, 'bb', 'bb.exe')] + opt + [common_file, out, str(threads), str(maxl)] + files, capture_output=True, text=True); return r.returncode, r.stdout + r.stderr
def refuse_damage():
    if any(x in os.environ for x in ('DAMAGE', 'PROBE')): raise SystemExit('DAMAGE/PROBE is set in the environment: refusing to run the proof')
def run(case, a, base, cellsf, tag, title, procs=20):
    """cells = [[p_lo, p_hi, baseline family, piece (optional)], ...]; every piece has its own kernel basis (own common file and engine call)"""
    refuse_damage(); W = os.path.abspath(os.path.join(HERE, '..', 'workspace')); T0 = time.time(); path = os.path.join(W, base); cells = json.load(open(os.path.join(W, cellsf))); n = len(cells); cdir = os.path.join(W, tag + '_cells'); bdir = os.path.join(W, tag + '_bb'); os.makedirs(cdir, exist_ok=True); os.makedirs(bdir, exist_ok=True)
    for dd in (cdir, bdir):
        for f in os.listdir(dd):
            if f.startswith('cell_'): os.remove(os.path.join(dd, f))
    assert Fr(cells[0][0]) == a and Fr(cells[-1][1]) == a + 2 and all(Fr(c[0]) < Fr(c[1]) for c in cells) and all(Fr(cells[i][1]) == Fr(cells[i + 1][0]) for i in range(n - 1)); pc = lambda i: cells[i][3] if len(cells[i]) > 3 else 0; pieces = sorted({pc(i) for i in range(n)}); info = {}; cf = {}
    for q in pieces: F, _, _ = load(path, q); eq = F.eqs(); assert F.C.a == a; cf[q] = os.path.join(bdir, 'common_%d.txt' % q); common(F, bdir, cf[q]); info[q] = dict(case=F.C.name, blocks=F.B.K, degree=F.B.N, block_dimensions=F.B.dim, extra_functions='|u|^e (times sign(u) for odd k), e = ' + str(sorted({e for k, fs in enumerate(F.B.b) for g in fs for e, x in enumerate(g) if x and e % 2 != k % 2})), contacts=len(F.T), forced_equations=len(eq), free_parameters=F.nth, cells=[i for i in range(n) if pc(i) == q])
    t1 = time.time()
    with Pool(min(n, procs) + len(pieces)) as P: ex_ = P.map_async(exact_job, [(path, q) for q in pieces], 1); R = sorted(P.imap_unordered(cell_job, [(path, cdir, bdir, i, n, cells[i]) for i in range(n)], 1), key=lambda d: d['i']); EX = ex_.get()
    ex = {info[q]['case']: e[0] for q, e in zip(pieces, EX)}; tex = max(e[1] for e in EX)
    print('stage 1 (concurrent with stage 2): exact checks passed, %.0fs' % tex, flush=True)
    good = len(R) == n and all(all(d['pd']) and accept_solve(d) and accept_contacts((d['contact_residuals_contain_zero'], d['contact_residual_max'])) and d['energy_identity'] and 0 < d['w1'][0] and d['w1'][1] < 1 for d in R); print('stage 2: %d cells, all positive definite, solve certificates and exact constraints consistent: %s  %.0fs' % (n, good, time.time() - t1), flush=True); t2 = time.time()
    fl = lambda i: os.path.join(bdir, 'cell_%02d.txt' % i); bbc = []; rcs = []; logs = ''; boxes = 0
    for q in pieces:
        js = os.path.join(W, tag + '_bb_result%s.json' % ('' if len(pieces) == 1 else '_%d' % q)); L = info[q]['cells']; rc, log = engine(cf[q], js, [fl(i) for i in L]); logs += log; bb = json.load(open(js)); assert bb['mode'] == 'proof' and [os.path.basename(c['file']) for c in bb['cells']] == [os.path.basename(fl(i)) for i in L]; rcs.append(rc == 0 and bb['verified'] and all(c['verified'] and c['unresolved'] == 0 for c in bb['cells'])); bbc += bb['cells']; boxes += bb['total_boxes']; print('stage 3 (%s):' % info[q]['case'], log.strip().splitlines()[-1], flush=True)
    open(os.path.join(W, 'logs', tag + '_engine.log'), 'w').write(logs); t3 = time.time()
    # stage 4: tensors against direct evaluation: sum_j B_j(z) F_j(T) must meet the direct enclosure
    pok = True; mw = 0; npr = 0
    for q in pieces:
        L = info[q]['cells']; pr = [(m, x) for m, i in enumerate(L) for x in R[i]['probe']]; pf = os.path.join(bdir, 'probe_%d.txt' % q); open(pf, 'w').write('%d\n' % len(pr) + '\n'.join('%d %d %r %r %r' % (m, 0 if x[1] > 0 else 1, *x[0]) for m, x in pr)); po = os.path.join(bdir, 'probe_out_%d.txt' % q); engine(cf[q], po, [fl(i) for i in L], probe=pf); V = [list(map(float, l.split())) for l in open(po)]; npr += len(pr)
        for m, (i, x) in enumerate(pr):
            z = Fr(x[2]); u = (1 + z) / 2; v = sum((iv.mpf(V[m * (D_ + 1) + j]) * I(math.comb(D_, j) * u ** j * (1 - u) ** (D_ - j)) for j in range(D_ + 1)), iv.mpf(0)); lo, hi = lohi(v); a0, b0 = x[3]; pok &= lo <= b0 and a0 <= hi; mw = max(mw, hi - lo, b0 - a0)
    print('  direct evaluation agrees with the engine tensors at %d points: %s (largest width %.1e)' % (npr, pok, mw), flush=True)
    nc = {'cell %d: %s' % (d['i'], k): v for d in R for k, v in d['controls'].items()}
    for k, v in nc.items():
        if not v[0]: print('  CONTROL NOT REJECTED: %s (%s)' % (k, v[1]), flush=True)
    print('  damaged Taylor-model certificates rejected: %d of %d' % (sum(v[0] for v in nc.values()), len(nc)), flush=True)
    ok = bool(good and all(rcs) and len(bbc) == n and pok and len(nc) >= 10 * n and all(v[0] for v in nc.values())); sha = lambda f: hashlib.sha256(open(f, 'rb').read()).hexdigest()
    margins = dict(min_ldl_pivot=min(min(d['min_pivot']) for d in R), approx_min_block_eigenvalue=min(min(d['approx_min_eig']) for d in R), max_contact_residual=max(d['contact_residual_max'] for d in R), max_solve_contraction=max(d['solve_contraction'] for d in R), max_null_vector_contraction=max(c['kappa'] for d in R for c in d['null_vector_solve'].values()), max_theta_remainder=max(d['theta_remainder'] for d in R), w1_range=[min(d['w1'][0] for d in R), max(d['w1'][1] for d in R)], min_local_radius=min(x['radius'] for c in bbc for x in c['local']), min_boundary_multiplier=min(x['min_lambda'] for c in bbc for x in c['local'] if x['kind'] == 'boundary'), min_leaf_bound=min(c['min_leaf_bound'] for c in bbc), max_level=max(c['max_level'] for c in bbc))
    res = dict(title=title, verified=ok, margins=margins, statement='for every real p in the open interval (%d,%d)' % (a, a + 2), p_interval=[a, a + 2], cells=cells, pieces=[info[q] for q in pieces], exact=ex, contacts=info[pieces[0]]['contacts'], taylor_degree_in_p=D_, three_dimensional_problems=n * (D_ + 1) * 2, total_boxes=boxes,
        stage2=[{k: v for k, v in d.items() if k not in ('probe', 'controls')} for d in R], stage3=bbc, cross_check=dict(points=npr, agree=pok, max_width=mw), negative_controls=nc, seconds=dict(total=time.time() - T0, exact_checks_concurrent=tex, cells=t2 - t1, branch_and_bound=t3 - t2, cross_check=time.time() - t3),
        sha256={os.path.basename(f): sha(f) for f in [path, os.path.join(W, cellsf)] + [os.path.join(HERE, x) for x in ('pfcore.py', 'pfcert.py', 'exact_checks.py', 'make_baseline.py', 'build_cells.py', 'export_bb.py', 'verify_core.py', os.path.join('bb', 'main.rs'), os.path.join('bb', 'bb.exe'))]})
    json.dump(res, open(os.path.join(W, tag + '_verified.json'), 'w'), indent=1); cert = json.load(open(path)); cert['cells'] = cells; json.dump(cert, open(os.path.join(W, tag + '_cert.json'), 'w')); print('VERIFIED' if ok else 'NOT VERIFIED', '%.0fs' % (time.time() - T0)); return ok
