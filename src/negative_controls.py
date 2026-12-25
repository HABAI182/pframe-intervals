"""Hostile negative controls for the interval verifiers.  Run after the verify_*.py scripts:
    python src/negative_controls.py E7 R3        -> workspace/negative_controls.json
    python src/negative_controls.py E6           -> workspace/e6_negative_controls.json
Part A  (computed inside verify_*.py on EVERY p-cell, read from *_verified.json): damage of the rigorous Taylor models of a cell.
Part B  engine-level damage of the exported data (E6: every p-cell; E7, R3: first, middle, last); every single contact triple of every piece is dropped once.
Part C  damage of the frozen input file (baseline kernel), and genuinely defective kernels, pushed through the whole pipeline of one cell.
Part D  hostile environment: DAMAGE set, python -O, truncated / non-finite engine input, unknown option.  The verifier must refuse to run.
Positive controls: the undamaged data must be accepted by exactly the same call (control mode with the damage 'none 0')."""
import os, sys, json, time, shutil, subprocess
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.abspath(os.path.join(HERE, '..', 'workspace')); EXE = os.path.join(HERE, 'bb', 'bb.exe')
CASES = {'E7': dict(tag='e7_4_6', base='e7_baseline.json', cells='e7_cells.json', script='verify_e7_interval_4_6.py'), 'R3': dict(tag='r3_6_8', base='r3_baseline.json', cells='r3_cells.json', script='verify_r3_interval_6_8.py'), 'E6': dict(tag='e6_4_6', base='e6_baseline.json', cells='e6_cells.json', script='verify_e6_interval_4_6.py')}
ENGINE_DAMAGE = (('E*(p)/(qr) + 1e-10', 'et 1e-10'), ('E*(p)/(qr) + 1e-7', 'et 1e-7'), ('slope in p of E*(p)/(qr) + 1e-10 per half cell', 'slope 1e-10'), ('entry (0,0) of block 3 + 1e-6', 'block 1e-6'), ('entry (0,0) of block 3 - 1e-6', 'block -1e-6'))
THREADS = 4
def clean_env(**kw): return {**{k: v for k, v in os.environ.items() if k not in ('DAMAGE', 'PROBE')}, **kw}
def engine(tmp, common, cell, name, damage, maxl):
    out = os.path.join(tmp, name + '.json'); t = time.time(); r = subprocess.run([EXE, '--control', damage, common, out, str(THREADS), str(maxl), cell], env=clean_env(), capture_output=True, text=True); d = json.load(open(out)) if os.path.exists(out) else None
    if d is None: return dict(accepted=False, reason='engine crashed: ' + r.stderr[-200:], valid_run=False)
    assert d['mode'] == 'control' and d['verified'] is False; c = d['cells'][0]; fl = [l for l in r.stderr.splitlines() if 'FAILED' in l]
    return dict(accepted=r.returncode == 10 and d['control_accepted'] is True, reason='accepted' if d['control_accepted'] else ('%d local certificates or contact values failed' % len(fl) if fl else '%d unresolved boxes' % c['unresolved']), seconds=round(time.time() - t, 1), valid_run=r.returncode in (10, 11))
WORKER = r'''
import os, sys, json
src, base, cells, idx, kind, amount, out = sys.argv[1:8]; sys.path.insert(0, src)
import verify_core as V; from verify_core import *
i = int(idx); c = json.load(open(cells))[i]; pc = (c[3] if len(c) > 3 else 0) if kind != 'kernel' else 0; b = json.load(open(base)); os.makedirs(out, exist_ok=True); B = b['pieces'][pc] if 'pieces' in b else b
if kind == 'slope':                      # damage of the slope in p of the first diagonal entry of every block of the baseline kernel, before the projection
    F, _, _ = load(base, pc)
    for k in range(F.B.K + 1): f = B['theta0'][c[2]]['coef'][1]; p = F.off[k][0]; f[p] = str(int(f[p]) + int(round(float(amount) * 2 ** B['theta0_bits'])))
if kind == 'family': c = [c[0], c[1], int(amount), pc]
if kind == 'kernel': c = [c[0], c[1], 0, 0]        # base is a different baseline file
p = os.path.join(out, 'baseline.json'); json.dump(b, open(p, 'w')); d = V.BC.work((p, out, 0, 1, V.D_, c)); cd = V.BC.LAST; r = contact_residuals(cd); common(cd.F, out); cellout((p, os.path.join(out, 'cell_00.json'), out))
print('RESULT ' + json.dumps(dict(pd=all(d['pd']), min_eig=min(d['approx_min_eig']), contacts=bool(accept_contacts(r) and accept_solve(d)))))
'''
def pipeline(tmp, case, i, kind, amount, name, base=None, maxl=16):
    c = CASES[case]; out = os.path.join(tmp, name); t = time.time(); env = clean_env(PF_CASE=case, PYTHONOPTIMIZE='')
    r = subprocess.run([sys.executable, '-c', WORKER, HERE, os.path.join(W, base or c['base']), os.path.join(W, c['cells']), str(i), kind, str(amount), out], env=env, capture_output=True, text=True)
    L = [l for l in r.stdout.splitlines() if l.startswith('RESULT ')]
    if not L: return dict(accepted=False, valid_run='too wide' in r.stderr, reason=r.stderr[-200:])
    d = json.loads(L[0][7:]); e = engine(tmp, os.path.join(out, 'common.txt'), os.path.join(out, 'cell_00.txt'), name + '_bb', 'none 0', maxl); return dict(accepted=d['pd'] and d['contacts'] and e['accepted'], valid_run=e['valid_run'], reason='positive definite=%s (smallest eigenvalue about %.2e), contact equalities=%s, engine: %s' % (d['pd'], d['min_eig'], d['contacts'], e['reason']), seconds=round(time.time() - t, 1))
def refusal(tmp, case, kind, common, cell):
    """the proof-mode call itself must refuse; accepted=True would mean that a proof was claimed"""
    out = os.path.join(tmp, 'refuse_%s.json' % kind); script = os.path.join(HERE, CASES[case]['script']); cmd = [EXE, common, out, '2', '10', cell]; env = clean_env()
    if kind == 'engine_env': env['DAMAGE'] = 'et 1e-7'; want = 3
    if kind == 'engine_option': cmd = [EXE, '--damage', 'et 1e-7'] + cmd[1:]; want = 3
    if kind == 'script_env': cmd = [sys.executable, script]; env['DAMAGE'] = 'et 1e-7'; want = 1
    if kind == 'python_O': cmd = [sys.executable, '-O', script]; want = 1
    if kind in ('truncated', 'infinite', 'nan'):
        s = open(cell).read().split(); f = os.path.join(tmp, kind + '.txt'); s = s[:-5] if kind == 'truncated' else s[:len(s) // 2] + [{'infinite': 'inf', 'nan': 'nan'}[kind]] + s[len(s) // 2 + 1:]; open(f, 'w').write(' '.join(s)); cmd[-1] = f; want = 101
    r = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=120); return dict(accepted=r.returncode == 0 or os.path.exists(out), valid_run=r.returncode == want, reason='exit code %d: %s' % (r.returncode, (r.stderr + r.stdout).strip()[-160:]))
def run_case(case):
    T0 = time.time(); c = CASES[case]; tmp = os.path.join(W, 'negctl_tmp_' + case); os.makedirs(tmp, exist_ok=True); jobs = {}; res = dict(positive={}, engine_and_input_controls={}, refusal_controls={}, informational={})
    cells = json.load(open(os.path.join(W, c['cells']))); n = len(cells); bd = os.path.join(W, c['tag'] + '_bb'); V = json.load(open(os.path.join(W, c['tag'] + '_verified.json'))); f = lambda i: os.path.join(bd, 'cell_%02d.txt' % i); pc = lambda i: cells[i][3] if len(cells[i]) > 3 else 0; cm = lambda i: os.path.join(bd, 'common_%d.txt' % pc(i))
    need = lambda i: V['stage3'][i]['max_level'] + 1; ALL = range(n) if case == 'E6' else (0, n // 2, n - 1)
    with ThreadPoolExecutor(max(1, 28 // THREADS)) as X:
        pipe = [('slope', 0, -0.1, 'baseline kernel: slope in p of one diagonal entry per block lowered by 0.1, first cell', None), ('slope', n - 1, -0.1, 'baseline kernel: slope in p of one diagonal entry per block lowered by 0.1, last cell', None)]
        if case == 'E7': pipe.append(('family', n - 1, 0, 'last cell with the original unrepaired source kernel', None))
        if case == 'E6': pipe += [('kernel', i, 0, 'cell %d with the defective source kernel of Channel O (negative near p=4.69 according to Channel R)' % i, 'e6_defective_baseline.json') for i in range(n) if cells[i][0] == '37/8']
        for q, (k, i, a, nm, base) in enumerate(pipe): jobs['reject', nm] = X.submit(pipeline, tmp, case, i, k, a, 'pipe%d' % q, base)
        jobs['info', 'baseline kernel slope changed by 1e-7 BEFORE the projection (harmless by design: the projection restores all equalities)'] = X.submit(pipeline, tmp, case, n // 2, 'slope', 1e-7, 'info', None, need(n // 2) + 1)
        for i in ALL:
            jobs['accept', 'undamaged cell %d' % i] = X.submit(engine, tmp, cm(i), f(i), 'ok_%d' % i, 'none 0', need(i))
            for nm, dm in ENGINE_DAMAGE: jobs['reject', 'engine, cell %d: %s' % (i, nm)] = X.submit(engine, tmp, cm(i), f(i), 'd%d_%s' % (i, dm.replace(' ', '_')), dm, need(i))
        for p in V['pieces']:
            L = p['cells']; pick = (L[0], L[len(L) // 2], L[-1])
            for k in range(p['contacts']): i = pick[k % 3]; jobs['reject', 'engine, piece %s, cell %d: contact triple %d removed from the contact list' % (p['case'], i, k)] = X.submit(engine, tmp, cm(i), f(i), 'drop%d_%d' % (i, k), 'drop %d' % k, 16)
        for k in ('engine_env', 'engine_option', 'script_env', 'python_O', 'truncated', 'infinite', 'nan'): jobs['refuse', k] = X.submit(refusal, tmp, case, k, cm(0), f(0))
        for (typ, nm), j in jobs.items():
            r = j.result(); key = {'accept': 'positive', 'reject': 'engine_and_input_controls', 'info': 'informational', 'refuse': 'refusal_controls'}[typ]; res[key][nm] = dict(accepted=r['accepted'], rejected=not r['accepted'], reason=r['reason'], seconds=r.get('seconds'), valid_run=r['valid_run'])
            if typ != 'info' and not (r['valid_run'] and r['accepted'] == (typ == 'accept')): print('UNEXPECTED', case, typ, nm, r, flush=True)
    A = {k: dict(rejected=v[0], reason=v[1]) for k, v in V['negative_controls'].items()}; a = list(A.values()) + list(res['engine_and_input_controls'].values()) + list(res['refusal_controls'].values())
    res = dict(verified_run=V['verified'], damaged_total=len(a), damaged_rejected=sum(x['rejected'] and x.get('valid_run', True) for x in a), undamaged_total=len(res['positive']), undamaged_accepted=sum(x['accepted'] and x['valid_run'] for x in res['positive'].values()), engine_sha256_matches=V['sha256']['bb.exe'] == __import__('hashlib').sha256(open(EXE, 'rb').read()).hexdigest(), taylor_model_controls=A, **res, seconds=round(time.time() - T0, 1))
    res['all_ok'] = bool(res['verified_run'] and res['engine_sha256_matches'] and res['damaged_total'] == res['damaged_rejected'] and res['undamaged_total'] == res['undamaged_accepted'] > 0)
    print(case, 'rejected %d of %d damaged certificates; accepted %d of %d undamaged; %.0fs' % (res['damaged_rejected'], res['damaged_total'], res['undamaged_accepted'], res['undamaged_total'], res['seconds']), '| info:', [(v['accepted'], v['reason']) for v in res['informational'].values()], flush=True)
    if res['all_ok']: shutil.rmtree(tmp)
    return res
if __name__ == '__main__':
    L = sys.argv[1:] or ['E7', 'R3', 'E6']; ok = True
    for grp, out in ((['E7', 'R3'], 'negative_controls.json'), (['E6'], 'e6_negative_controls.json')):
        g = [c for c in grp if c in L]
        if not g: continue
        p = os.path.join(W, out); old = json.load(open(p)) if os.path.exists(p) and len(g) < len(grp) else {}; d = {c: old[c] for c in grp if c in old}
        for c in g: d[c] = run_case(c)
        d['all_ok'] = all(d[c]['all_ok'] for c in d if c in CASES); json.dump(d, open(p, 'w'), indent=1); ok &= d['all_ok']
    print('ALL OK' if ok else 'FAILURE'); sys.exit(0 if ok else 1)
