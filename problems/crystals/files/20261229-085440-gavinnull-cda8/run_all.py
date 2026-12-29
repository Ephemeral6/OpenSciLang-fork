#!/usr/bin/env python3
"""Run every cfg/*.json through pairlp.py, 4 jobs x 4 threads, skipping finished ones."""
import glob, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

os.makedirs('out', exist_ok=True)
os.makedirs('log', exist_ok=True)
env = dict(os.environ, OMP_NUM_THREADS='4', OPENBLAS_NUM_THREADS='4', MKL_NUM_THREADS='4')
names = sorted(os.path.basename(p)[:-5] for p in glob.glob('cfg/*.json'))
if len(sys.argv) > 1:
    names = [n for n in names if any(n.startswith(a) for a in sys.argv[1:])]


def run(n):
    if os.path.exists(f'out/{n}.json'):
        return
    with open(f'log/{n}.log', 'w') as f:
        subprocess.run(['timeout', '5400', sys.executable, '-u', 'pairlp.py', f'cfg/{n}.json', f'out/{n}.json'],
                       stdout=f, stderr=subprocess.STDOUT, env=env)


with ThreadPoolExecutor(4) as ex:
    list(ex.map(run, names))
