"""Rigorous lower bounds for the smallest eigenvalue of every reduced block, uniformly in p on every closed p-cell.
Interval LDL^T of (block - s*Id) with s = 0.9 x (floating estimate) proves lambda_min >= s for all p of the cell (at p = a, a+2 the bound refers to the finite minorant of the block).
usage: python src/block_margins.py E7|R3      output: workspace/<tag>_block_margins.json"""
import os, sys, json, time
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); W = os.path.abspath(os.path.join(HERE, '..', 'workspace'))
def job(a):
    from build_cells import load, theta_cell, pd_blocks, Fr
    path, i, c = a; F, t0, Nt = load(path); cd = theta_cell(F, t0[c[2]], Nt, (Fr(c[0]) + Fr(c[1])) / 2 - F.C.a - 1, (Fr(c[1]) - Fr(c[0])) / 2, 12); est = [x[2] for x in pd_blocks(cd)]; o = []
    for k, e in enumerate(est):
        s = 0.9 * e
        while not pd_blocks(cd, shift=s)[k][0]: s *= 0.9; assert s > 1e-9
        o.append(s)
    return dict(cell=i, p=c[:2], certified_lambda_min=o, estimate=est)
if __name__ == '__main__':
    case = sys.argv[1]; os.environ['PF_CASE'] = case; tag, n = {'E7': ('e7_4_6', 18), 'R3': ('r3_6_8', 16)}[case]; t = time.time(); base = os.path.join(W, case.lower() + '_baseline.json'); cells = json.load(open(os.path.join(W, case.lower() + '_cells.json')))
    with Pool(n) as P: R = P.map(job, [(base, i, c) for i, c in enumerate(cells)], 1)
    K = len(R[0]['estimate']); d = dict(per_block=[min(r['certified_lambda_min'][k] for r in R) for k in range(K)], overall=min(min(r['certified_lambda_min']) for r in R), cells=R, seconds=round(time.time() - t, 1)); json.dump(d, open(os.path.join(W, tag + '_block_margins.json'), 'w'), indent=1); print(case, 'certified min eigenvalue %.3e' % d['overall'], ['%.2e' % x for x in d['per_block']], d['seconds'], 's')
