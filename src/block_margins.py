"""Rigorous lower bounds for the smallest eigenvalue of every reduced block, uniformly in p on every closed p-cell.
Interval LDL^T of (block - s*Id) with s = 0.9 x (floating estimate) proves lambda_min >= s for all p of the cell (at p = a, a+2 the bound refers to the finite minorant of the block).
usage: python src/block_margins.py E7|R3|E6      output: workspace/<tag>_block_margins.json"""
import os, sys, json, time
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); W = os.path.abspath(os.path.join(HERE, '..', 'workspace'))
class One:
    """view of a cell that shows only block k (as block 0) to pd_blocks"""
    def __init__(s, cd, k): from types import SimpleNamespace as N; s.cd, s.k, s.cell, s.F = cd, k, cd.cell, N(B=N(K=0))
    def lam_lower(s, _, D): return s.cd.lam_lower(s.k, D)
    def AII(s, _): return s.cd.AII(s.k)
    def schur_end(s, _, shift=None): return s.cd.schur_end(s.k, shift)
def job(a):
    from build_cells import load, theta_cell, pd_blocks, Fr
    path, i, c = a; F, t0, Nt = load(path, c[3] if len(c) > 3 else 0); cd = theta_cell(F, t0[c[2]], Nt, (Fr(c[0]) + Fr(c[1])) / 2 - F.C.a - 1, (Fr(c[1]) - Fr(c[0])) / 2, 12); est = [x[2] for x in pd_blocks(cd)]; o = []
    for k, e in enumerate(est):
        s = 0.9 * e
        while not pd_blocks(One(cd, k), shift=s)[0][0]: s *= 0.8; assert s > 1e-9
        o.append(s)
    return dict(cell=i, p=c[:2], case=F.C.name, certified_lambda_min=o, estimate=est)
if __name__ == '__main__':
    case = sys.argv[1]; os.environ['PF_CASE'] = case; tag, n = {'E7': ('e7_4_6', 18), 'R3': ('r3_6_8', 16), 'E6': ('e6_4_6', 20)}[case]; t = time.time(); base = os.path.join(W, case.lower() + '_baseline.json'); cells = json.load(open(os.path.join(W, case.lower() + '_cells.json')))
    with Pool(n) as P: R = P.map(job, [(base, i, c) for i, c in enumerate(cells)], 1)
    d = dict(per_block={q: [min(x) for x in zip(*[r['certified_lambda_min'] for r in R if r['case'] == q])] for q in dict.fromkeys(r['case'] for r in R)}, overall=min(min(r['certified_lambda_min']) for r in R), cells=R, seconds=round(time.time() - t, 1)); json.dump(d, open(os.path.join(W, tag + '_block_margins.json'), 'w'), indent=1); print(case, 'certified min eigenvalue %.3e' % d['overall'], {q: ['%.2e' % x for x in v] for q, v in d['per_block'].items()}, d['seconds'], 's')
