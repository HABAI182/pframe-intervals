"""Icosahedron + dodecahedron (16 lines in R^3) minimises the p-frame energy for every p in (6,8).  Run: python src/verify_r3_interval_6_8.py"""
import os, sys
os.environ['PF_CASE'] = 'R3'; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
if __name__ == '__main__':
    from verify_core import run
    sys.exit(0 if run('R3', 6, 'r3_baseline.json', 'r3_cells.json', 'r3_6_8', 'icosahedron+dodecahedron, R^3, 6<p<8', procs=16) else 1)
