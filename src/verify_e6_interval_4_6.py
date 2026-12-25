"""E6 + E6* (36 + 27 lines in R^6) minimises the p-frame energy for every p in (4,6).  Run: python src/verify_e6_interval_4_6.py
Two pieces: kernel basis (K=10, degree 22, |u|^3,|u|^5,|u|^7) on [4,9/2] and (K=7, degree 16, |u|^3,|u|^5) on [9/2,6]."""
import os, sys
os.environ['PF_CASE'] = 'E6'; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
if __name__ == '__main__':
    from verify_core import run
    sys.exit(0 if run('E6', 4, 'e6_baseline.json', 'e6_cells.json', 'e6_4_6', 'E6+E6*, R^6, 4<p<6') else 1)
