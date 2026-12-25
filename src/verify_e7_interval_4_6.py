"""E7 + E7* (91 lines in R^7) minimises the p-frame energy for every p in (4,6).  Run: python src/verify_e7_interval_4_6.py"""
import os, sys
os.environ['PF_CASE'] = 'E7'; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
if __name__ == '__main__':
    from verify_core import run
    sys.exit(0 if run('E7', 4, 'e7_baseline.json', 'e7_cells.json', 'e7_4_6', 'E7+E7*, R^7, 4<p<6') else 1)
