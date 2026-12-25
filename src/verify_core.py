"""End-to-end rigorous verification of the p-frame energy statement for one configuration on a whole open p-interval.

Stage 1  exact arithmetic: configuration, two-point data, null-space dimensions, addition formula, transitivity, redundancy of the two omitted equations.
Stage 2  mpmath.iv, for every p-cell (closed cells covering [a,a+2]): exact kernel family theta(p) (unique solution of the forced equations), positive definiteness of
         every reduced block for all p in the cell, contact residuals, weights in (0,1), energy identity, outward-rounded export.
Stage 3  branch and bound (src/bb/main.rs, outward-rounded f64 intervals): F_p(T)/(q r) >= 0 for all p in the cell and all Gram triples T, both sign sectors.
Stage 4  cross-check of the stage 3 tensors against a direct, unscaled mpmath.iv evaluation.
Damaged certificates are tested on three cells inside stage 2; engine-level damage is in negative_controls.py.
"""
import os, sys, json, time, subprocess, hashlib, random
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ.setdefault(v, '1')
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from multiprocessing import Pool
from build_cells import *
from export_bb import common, cellout
from exact_checks import check_all, energy_identity
import build_cells as BC
D_ = 12
ZS = [Fr(j, 7) for j in range(-7, 8)]
GATE = 5e-13      # admissible |residual| (sum of the moduli of all Taylor coefficients in p plus remainder) of the forced equations
def contact_rows(cd):
    """rows of all forced equations plus the two omitted value equations: (M, b, is_value_row)"""
    F = cd.F; eq = F.eqs()
    if not hasattr(cd, '_rows'):
        R, b = zip(*[cd.row((tuple(QS_(F).w(x) for x in t), g, None)) for t, g in F.C.skip]); cat = lambda X, Y: TM([np.concatenate([x, y]) for x, y in zip(X.c, Y.c)], np.concatenate([X.e, Y.e])); cd._rows = cat(cd.M_, tmstack(R)), cat(cd.b_, tmstack(b)), np.array([e[2] is None for e in eq] + [True] * len(R))
    return cd._rows
def contact_residuals(cd, th=None, dE=(0., 0.)):
    """residual of every forced equation over the whole cell (value and gradient at ALL contact triples): (the enclosure at each of 15 values of p contains 0, largest modulus over the cell).  dE = damage (constant, slope in z) of E(p)/(q r)"""
    from pfcert import _mv
    M, b, val = contact_rows(cd); v = b - _mv(M, cd.theta if th is None else th); ok = True; mx = 0.
    for l in (0, 1):
        if dE[l]: v.c[l] = np.array([x - iv.mpf(dE[l]) if f else x for x, f in zip(v.c[l], val)], object)
    for r in v.range(): lo, hi = lohi(r); mx = max(mx, abs(lo), abs(hi))
    for z in ZS:       # the true residual vanishes for EVERY p, hence 0 must lie in the enclosure at each single p, not only in the range over the cell
        zz = [I(z ** l) for l in range(TM.D + 1)]
        for i in range(v.shape[0]): lo, hi = lohi(sum((c[i] * x for c, x in zip(v.c, zz)), iv.mpf([-1, 1]) * iv.mpf(float(v.e[i])))); ok &= lo <= 0 <= hi
    return ok, mx
def accept_contacts(x): return x[0] and x[1] < GATE
def drop_equation(cd, i, t0, Nt):
    """kernel obtained when forced equation i is left out of the projection"""
    from pfcert import _mv
    F = cd.F; keep = [j for j in range(len(F.eqs())) if j != i]; ct, hw, c = t0; D = TM.D; sh = np.array([shift_poly([r[e] for r in c] + [Fr(0)] * (D + 1 - len(c)), (cd.cell.yc - ct) / hw, cd.cell.rho / hw) for e in range(F.nth)], object).T
    assert sh.shape[0] == D + 1; th0 = TM([Iarr(x) for x in sh]); M = cd.M_[keep, :]; N = Iarr(Nt)[:, keep]; res = cd.b_[keep] - _mv(M, th0); y, _ = tm_solve(M.rmul(N), TM([x[:, None] for x in res.c], res.e[:, None])); return th0 + y[:, 0].lmul(N)
def python_controls(cd, i0, t0, Nt, part):
    """damaged certificates on one cell; value = [rejected, reason]"""
    F = cd.F; o = {}; put = lambda k, ok, why: o.__setitem__(k, [bool(not ok), why])
    if part == 1:
        q = F.eqs(); i = [j for j, y in enumerate(q) if y[2] is None][3 + i0 % 5]; x = contact_residuals(cd, drop_equation(cd, i, t0, Nt)); put('contact triple %s omitted from the projection: contact equalities' % ([round(float(I(y).mid), 4) for y in q[i][0]] + [q[i][1]]), accept_contacts(x), 'residual %.2e' % x[1]); return o
    x = contact_residuals(cd); assert accept_contacts(x) and energy_identity(cd)[0]; good = pd_blocks(cd); assert all(y[0] for y in good); eigs = [y[2] for y in good]       # the undamaged cell passes the same tests
    for s in (1e-10, 1e-12):
        x = energy_identity(cd, damage=s); put('E*(p) + %g: energy identity' % s, x[0], 'enclosure width %.1e' % x[1]); x = contact_residuals(cd, dE=(s, 0.)); put('E*(p)/(qr) + %g: contact equalities' % s, accept_contacts(x), 'residual %.2e' % x[1])
    for s in (1e-10, 1e-12): x = contact_residuals(cd, dE=(0., s)); put('slope in p of E*(p)/(qr) changed by %g per half cell: contact equalities' % s, accept_contacts(x), 'residual %.2e' % x[1])
    Et = cd.Et; c = [x for x in Et.c]; c[1] = c[1] + iv.mpf(1e-10); cd.Et = TM(c, Et.e); x = energy_identity(cd); cd.Et = Et; put('slope in p of E*(p)/(qr) changed by 1e-10 per half cell: energy identity', x[0], 'enclosure width %.1e' % x[1])
    k = int(np.argmin(eigs)); A = mid(cd.AII(k).c[0]) + np.diag([float(x[0]) for x in cd.lam_lower(k, 48)]); w, V = np.linalg.eigh(A); m = int(np.argmax(abs(V[:, 0]))); dl = 1.1 * w[0] / V[m, 0] ** 2; th = cd.theta; a, b = F.off[k]; pos = a + [n for n, (i, j) in enumerate(zip(*F.iu[k])) if i == j == m][0]; A[m, m] -= dl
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
    path, cdir, bdir, i, n, cell = a; t = time.time(); d = BC.work((path, cdir, i, n, D_, cell)); cd = BC.LAST; F = cd.F; yc, rho = cd.cell.yc, cd.cell.rho
    d['contact_residuals_contain_zero'], d['contact_residual_max'] = contact_residuals(cd); d['energy_identity'], d['energy_identity_width'] = energy_identity(cd); cellout((path, os.path.join(cdir, 'cell_%02d.json' % i), bdir))
    # cross-check values
    rnd = random.Random(1000 + i); pts = []
    for _ in range(4):
        while True:
            T = sorted((rnd.randrange(1, 2 ** 20) / 2 ** 20 for _ in range(3)), reverse=True); sg = rnd.choice((1, -1))
            if 1 + 2 * sg * T[0] * T[1] * T[2] - sum(x * x for x in T) > 0: break
        z = Fr(rnd.randrange(-999, 1000), 1000); p = F.C.a + 1 + yc + rho * z; pts.append((T, sg, str(z), [*lohi(direct_value(cd, p, T, sg))]))
    d['probe'] = pts
    d['seconds'] = time.time() - t; return d
def control_job(a):
    path, i, cell, part = a; F, t0, Nt = load(path); yc = (Fr(cell[0]) + Fr(cell[1])) / 2 - F.C.a - 1; return i, python_controls(theta_cell(F, t0[cell[2]], Nt, yc, (Fr(cell[1]) - Fr(cell[0])) / 2, D_), i, t0[cell[2]], Nt, part)
def exact_job(path): t = time.time(); F, _, _ = load(path); F.eqs(); return check_all(F, F.B), time.time() - t
def engine(bdir, out, files, threads=24, maxl=18, damage=None, probe=None):
    env = dict(os.environ); [env.pop(x, None) for x in ('DAMAGE', 'PROBE')]
    if damage: env['DAMAGE'] = damage
    if probe: env['PROBE'] = probe
    r = subprocess.run([os.path.join(HERE, 'bb', 'bb.exe'), os.path.join(bdir, 'common.txt'), out, str(threads), str(maxl)] + files, env=env, capture_output=True, text=True); return r.returncode, r.stdout + r.stderr
def run(case, a, base, cellsf, tag, title, procs=18):
    W = os.path.join(HERE, '..', 'workspace'); W = os.path.abspath(W); T0 = time.time(); path = os.path.join(W, base); cells = json.load(open(os.path.join(W, cellsf))); n = len(cells); cdir = os.path.join(W, tag + '_cells'); bdir = os.path.join(W, tag + '_bb'); os.makedirs(cdir, exist_ok=True); os.makedirs(bdir, exist_ok=True)
    for dd in (cdir, bdir):
        for f in os.listdir(dd):
            if f.startswith('cell_'): os.remove(os.path.join(dd, f))
    assert Fr(cells[0][0]) == a and Fr(cells[-1][1]) == a + 2 and all(Fr(cells[i][1]) == Fr(cells[i + 1][0]) for i in range(n - 1)); F, _, _ = load(path); eq = F.eqs(); common(F, bdir); t1 = time.time()
    ctl = sorted({0, n // 2, n - 1})
    with Pool(min(n, procs) + 1 + 2 * len(ctl)) as P: ex_ = P.apply_async(exact_job, (path,)); ct_ = P.map_async(control_job, [(path, i, cells[i], part) for i in ctl for part in (0, 1)], 1); R = sorted(P.imap_unordered(cell_job, [(path, cdir, bdir, i, n, cells[i]) for i in range(n)], 1), key=lambda d: d['i']); ex, tex = ex_.get(); CT = ct_.get()
    print('stage 1 (concurrent with stage 2): exact checks passed, %.0fs' % tex, flush=True)
    good = all(all(d['pd']) and accept_contacts((d['contact_residuals_contain_zero'], d['contact_residual_max'])) and d['energy_identity'] and 0 < d['w1'][0] and d['w1'][1] < 1 for d in R); print('stage 2: %d cells, all positive definite and exact constraints consistent: %s  %.0fs' % (n, good, time.time() - t1), flush=True); t2 = time.time()
    files = [os.path.join(bdir, 'cell_%02d.txt' % i) for i in range(n)]; js = os.path.join(W, tag + '_bb_result.json'); rc, log = engine(bdir, js, files); open(os.path.join(W, 'logs', tag + '_engine.log'), 'w').write(log); bb = json.load(open(js)); print('stage 3:', log.strip().splitlines()[-1], flush=True); t3 = time.time()
    # stage 4: tensors against direct evaluation: sum_j B_j(z) F_j(T) must meet the direct enclosure
    pr = [(i, x) for i, d in enumerate(R) for x in d['probe']]; pf = os.path.join(bdir, 'probe.txt'); open(pf, 'w').write('%d\n' % len(pr) + '\n'.join('%d %d %r %r %r' % (i, 0 if x[1] > 0 else 1, *x[0]) for i, x in pr)); po = os.path.join(bdir, 'probe_out.txt'); engine(bdir, po, files, probe=pf); V = [list(map(float, l.split())) for l in open(po)]; pok = True; mw = 0
    for m, (i, x) in enumerate(pr):
        z = Fr(x[2]); u = (1 + z) / 2; v = sum((iv.mpf(V[m * (D_ + 1) + j]) * I(math.comb(D_, j) * u ** j * (1 - u) ** (D_ - j)) for j in range(D_ + 1)), iv.mpf(0)); lo, hi = lohi(v); a0, b0 = x[3]; pok &= lo <= b0 and a0 <= hi; mw = max(mw, hi - lo, b0 - a0)
    print('  direct evaluation agrees with the engine tensors at %d points: %s (largest width %.1e)' % (len(pr), pok, mw), flush=True)
    nc = {}
    for i, o in CT:
        for k, v in o.items(): nc['cell %d: %s' % (i, k)] = v
    for k, v in nc.items(): print('  control rejected=%s: %s (%s)' % (v[0], k, v[1]), flush=True)
    ok = bool(good and rc == 0 and bb['verified'] and pok and len(nc) >= 30 and all(v[0] for v in nc.values())); sha = lambda f: hashlib.sha256(open(f, 'rb').read()).hexdigest()
    margins = dict(min_ldl_pivot=min(min(d['min_pivot']) for d in R), approx_min_block_eigenvalue=min(min(d['approx_min_eig']) for d in R), max_contact_residual=max(d['contact_residual_max'] for d in R), max_solve_contraction=max(d['solve_contraction'] for d in R), max_theta_remainder=max(d['theta_remainder'] for d in R), w1_range=[min(d['w1'][0] for d in R), max(d['w1'][1] for d in R)], min_local_radius=min(x['radius'] for c in bb['cells'] for x in c['local']), max_level=max(c['max_level'] for c in bb['cells']))
    res = dict(title=title, verified=ok, margins=margins, statement='for every real p in the open interval (%d,%d)' % (a, a + 2), p_interval=[a, a + 2], cells=cells, exact=ex, contacts=len(F.T), forced_equations=len(eq), free_parameters=F.nth, taylor_degree_in_p=D_, three_dimensional_problems=n * (D_ + 1) * 2, total_boxes=bb['total_boxes'],
        stage2=[{k: v for k, v in d.items() if k != 'probe'} for d in R], stage3=bb['cells'], cross_check=dict(points=len(pr), agree=pok, max_width=mw), negative_controls=nc, seconds=dict(total=time.time() - T0, exact_checks_concurrent=tex, cells=t2 - t1, branch_and_bound=t3 - t2, cross_check=time.time() - t3),
        sha256={os.path.basename(f): sha(f) for f in [path, os.path.join(W, cellsf)] + [os.path.join(HERE, x) for x in ('pfcore.py', 'pfcert.py', 'exact_checks.py', 'build_cells.py', 'export_bb.py', 'verify_core.py', os.path.join('bb', 'main.rs'), os.path.join('bb', 'bb.exe'))]})
    json.dump(res, open(os.path.join(W, tag + '_verified.json'), 'w'), indent=1); cert = json.load(open(path)); cert['cells'] = cells; json.dump(cert, open(os.path.join(W, tag + '_cert.json'), 'w')); print('VERIFIED' if ok else 'NOT VERIFIED', '%.0fs' % (time.time() - T0)); return ok
