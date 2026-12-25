"""Hostile negative controls for both interval verifiers.  Run after the two verify_*.py scripts:   python src/negative_controls.py
Part A  (computed inside verify_*.py, read from the *_verified.json files): damage applied to the rigorous Taylor models of a cell.
Part B  engine-level damage of the exported data of the first, middle and last p-cell; every single contact triple is dropped once.
Part C  damage of the frozen input file (baseline kernel), pushed through the whole pipeline of one cell.
Every group starts with a positive control: the undamaged data must be accepted by exactly the same call.
Output: workspace/negative_controls.json"""
import os, sys, json, time, shutil, subprocess
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.abspath(os.path.join(HERE, '..', 'workspace')); EXE = os.path.join(HERE, 'bb', 'bb.exe'); TMP = os.path.join(W, 'negctl_tmp')
CASES = {'E7': dict(tag='e7_4_6', base='e7_baseline.json', cells='e7_cells.json', K=7), 'R3': dict(tag='r3_6_8', base='r3_baseline.json', cells='r3_cells.json', K=8)}

def engine(case, bdir, cell, name, damage=None, maxl=16):
    out = os.path.join(TMP, '%s_%s.json' % (case, name)); env = {k: v for k, v in os.environ.items() if k not in ('DAMAGE', 'PROBE')}
    if damage: env['DAMAGE'] = damage
    t = time.time(); r = subprocess.run([EXE, os.path.join(bdir, 'common.txt'), out, '4', str(maxl), cell], env=env, capture_output=True, text=True); d = json.load(open(out)) if os.path.exists(out) else None
    if d is None: return dict(accepted=False, reason='engine crashed: ' + r.stderr[-200:], valid_run=False)
    c = d['cells'][0]; fl = [l for l in r.stderr.splitlines() if 'FAILED' in l]
    return dict(accepted=r.returncode == 0 and d['verified'], reason='verified' if d['verified'] else ('%d local certificates or contact values failed' % len(fl) if fl else '%d unresolved boxes' % c['unresolved']), seconds=round(time.time() - t, 1), valid_run=r.returncode in (0, 1))

WORKER = r'''
import os, sys, json
case, src, base, cells, idx, kind, amount, out = sys.argv[1:9]; os.environ['PF_CASE'] = case; sys.path.insert(0, src)
import verify_core as V; from verify_core import *
i = int(idx); c = json.load(open(cells))[i]; b = json.load(open(base)); os.makedirs(out, exist_ok=True); C = {'E7': V.BC.E7Case, 'R3': V.BC.R3Case}[case]
if kind == 'slope':                      # damage of the slope in p of the first diagonal entry of every block of the baseline kernel, before the projection
    from make_baseline import load
    F, _, _ = load(base)
    for k in range(F.B.K + 1): f = b['theta0'][c[2]]['coef'][1]; p = F.off[k][0]; f[p] = str(int(f[p]) + int(round(float(amount) * 2 ** b['theta0_bits'])))
if kind == 'family': c = [c[0], c[1], int(amount)]
p = os.path.join(out, 'baseline.json'); json.dump(b, open(p, 'w')); d = V.BC.work((p, out, 0, 1, V.D_, c)); cd = V.BC.LAST; r = contact_residuals(cd); common(cd.F, out); cellout((p, os.path.join(out, 'cell_00.json'), out))
print('RESULT ' + json.dumps(dict(pd=all(d['pd']), min_eig=min(d['approx_min_eig']), contacts=bool(accept_contacts(r)))))
'''
def pipeline(case, i, kind, amount, name):
    c = CASES[case]; out = os.path.join(TMP, name); t = time.time(); r = subprocess.run([sys.executable, '-c', WORKER, case, HERE, os.path.join(W, c['base']), os.path.join(W, c['cells']), str(i), kind, str(amount), out], capture_output=True, text=True)
    L = [l for l in r.stdout.splitlines() if l.startswith('RESULT ')]
    if not L: return dict(accepted=False, valid_run='too wide' in r.stderr, reason=r.stderr[-200:])
    d = json.loads(L[0][7:]); e = engine(case, out, os.path.join(out, 'cell_00.txt'), name); return dict(accepted=d['pd'] and d['contacts'] and e['accepted'], valid_run=e['valid_run'], reason='positive definite=%s (smallest eigenvalue about %.2e), contact equalities=%s, engine: %s' % (d['pd'], d['min_eig'], d['contacts'], e['reason']), seconds=round(time.time() - t, 1))

def main():
    T0 = time.time(); os.makedirs(TMP, exist_ok=True); res = {}; jobs = {}
    with ThreadPoolExecutor(6) as X:            # 6 engines with 4 threads, or 6 single-threaded python workers
        for case, c in CASES.items():
            n = len(json.load(open(os.path.join(W, c['cells'])))); bd = os.path.join(W, c['tag'] + '_bb'); V = json.load(open(os.path.join(W, c['tag'] + '_verified.json'))); nk = V['contacts']; f = lambda i: os.path.join(bd, 'cell_%02d.txt' % i)
            pipe = [('E7', n - 1, 'family', 0, 'last cell with the original unrepaired source kernel')] if case == 'E7' else []
            pipe += [(case, 0, 'slope', -0.1, 'baseline kernel: slope in p of one diagonal entry per block lowered by 0.1, first cell'), (case, n - 1, 'slope', -0.1, 'baseline kernel: slope in p of one diagonal entry per block lowered by 0.1, last cell')]
            for q, (_, i, k, a, nm) in enumerate(pipe): jobs[case, 'reject', nm] = X.submit(pipeline, case, i, k, a, '%s_pipe%d' % (case, q))
            if case == 'E7': jobs[case, 'info', 'baseline kernel slope changed by 1e-7 BEFORE the projection (harmless by design: the projection restores all equalities)'] = X.submit(pipeline, case, 0, 'slope', 1e-7, 'E7_info')
            for i in (0, n // 2, n - 1):
                jobs[case, 'accept', 'undamaged cell %d' % i] = X.submit(engine, case, bd, f(i), 'ok_%d' % i)
                for nm, dm in (('E*(p)/(qr) + 1e-10', 'et 1e-10'), ('E*(p)/(qr) + 1e-7', 'et 1e-7'), ('slope in p of E*(p)/(qr) + 1e-10 per half cell', 'slope 1e-10'), ('entry (0,0) of block 3 + 1e-6', 'block 1e-6'), ('entry (0,0) of block 3 - 1e-6', 'block -1e-6')):
                    jobs[case, 'reject', 'engine, cell %d: %s' % (i, nm)] = X.submit(engine, case, bd, f(i), 'd%d_%s' % (i, dm.replace(' ', '_')), dm)
            for k in range(nk): i = (0, n // 2, n - 1)[k % 3]; jobs[case, 'reject', 'engine, cell %d: contact triple %d removed from the contact list' % (i, k)] = X.submit(engine, case, bd, f(i), 'drop%d' % k, 'drop %d' % k)
            res[case] = dict(verified_run=V['verified'], taylor_model_controls={k: dict(rejected=v[0], reason=v[1]) for k, v in V['negative_controls'].items()}, positive={}, engine_and_input_controls={}, informational={})
        for (case, typ, nm), j in jobs.items():
            r = j.result(); ok = r['valid_run'] and (r['accepted'] == (typ == 'accept')); key = {'accept': 'positive', 'reject': 'engine_and_input_controls', 'info': 'informational'}[typ]
            res[case][key][nm] = dict(accepted=r['accepted'], rejected=not r['accepted'], reason=r['reason'], seconds=r.get('seconds'), valid_run=r['valid_run'])
            if typ != 'info' and not ok: print('UNEXPECTED', case, nm, r, flush=True)
    for case, d in res.items():
        a = list(d['taylor_model_controls'].values()) + list(d['engine_and_input_controls'].values()); d['damaged_total'] = len(a); d['damaged_rejected'] = sum(x['rejected'] and x.get('valid_run', True) for x in a); d['all_undamaged_accepted'] = all(x['accepted'] for x in d['positive'].values()); d['all_ok'] = d['verified_run'] and d['all_undamaged_accepted'] and d['damaged_total'] == d['damaged_rejected']
        print(case, 'rejected %d of %d damaged certificates; undamaged accepted: %s' % (d['damaged_rejected'], d['damaged_total'], d['all_undamaged_accepted'])); print('   info:', d['informational'])
    res['seconds'] = round(time.time() - T0, 1); res['all_ok'] = all(res[c]['all_ok'] for c in CASES); json.dump(res, open(os.path.join(W, 'negative_controls.json'), 'w'), indent=1); print('ALL OK' if res['all_ok'] else 'FAILURE', '%.0fs' % res['seconds'])
    shutil.rmtree(TMP) if res['all_ok'] else None; return res['all_ok']
if __name__ == '__main__': sys.exit(0 if main() else 1)
