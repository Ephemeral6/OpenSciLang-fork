"""Part 5: rigid-body Hessian (900 x 900, O translation in A and rotation vector in rad, not mass weighted)
of each representative after w4p.relax, by central differences of the analytic gradient (step 1e-5).
usage: python hessian.py FILE MODEL"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import sys
import numpy as np
import w4p

path, model = sys.argv[1], sys.argv[2]
c, x = w4p.read_xyz(path)[0]
o, R = w4p.frames_from_atoms(x)
o, R, e, g = w4p.relax(o, R, model)
S = w4p.Rigid(o, R, model)
n = 900
H = np.zeros((n, n))
h = 1e-5
for k in range(n):
    d = np.zeros(n); d[k] = h
    H[:, k] = (S.fg(d)[1] - S.fg(-d)[1]) / (2 * h)
asym = np.abs(H - H.T).max()
ev = np.linalg.eigvalsh((H + H.T) / 2)
print(f'{os.path.basename(path)} {model} E={e:.7f} gmax={g:.2e} asym={asym:.2e} '
      f'six smallest |ev| max={np.abs(ev[:6]).max():.2e} ev7={ev[6]:.4f} ev_min={ev[0]:.2e} ev_max={ev[-1]:.1f}')
