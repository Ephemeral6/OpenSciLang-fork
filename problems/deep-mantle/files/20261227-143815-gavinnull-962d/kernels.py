"""Degree-0 density kernels (VS, VP fixed) integrated over shells above/below the CMB.
usage: python kernels.py LABEL L FTARGET_uHz {full|cowling} HFINE OUT.json
"""
import sys, json, time
import numpy as np
sys.path.insert(0, '.')
from modes import *

label, l, ftar, var, hfine, out = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]) * 1e-6, sys.argv[4], float(sys.argv[5]), sys.argv[6]
cow = (var == 'cowling')
CMB = 3480.0
SHELLS = {'h-100_0': (-100, 0), 'h0_50': (0, 50), 'h0_100': (0, 100), 'h100_391': (100, 391)}
PROF = [-100, -50, 0, 25, 50, 75, 100, 150, 200, 250, 300, 350, 391]
extra = [CMB + h for h in PROF]
mesh = Mesh(hfine=hfine, extra=extra)
EPS = 1e-3
t0 = time.time()

def pick(f, x, Mref, xref, ftar):
    """Mode in +-3% of ftar: with reference vector use max |overlap|, else max CMB energy fraction."""
    cand = [i for i in range(len(f)) if abs(f[i] / ftar - 1) < 0.03]
    if xref is None:
        sc = [energy_frac(mesh, l, x[:, i], 3080, 3880) for i in cand]
    else:
        sc = [abs(x[:, i] @ Mref @ xref) / np.sqrt((x[:, i] @ Mref @ x[:, i]) * (xref @ Mref @ xref)) for i in cand]
    j = int(np.argmax(sc))
    return cand[j], sc[j]

# dispersion iteration
fd = ftar
for it in range(3):
    f, x, K, M = solve(mesh, l, 0.97 * ftar, 1.03 * ftar, 2 * np.pi * fd, cowling=cow)
    i0, sc0 = pick(f, x, M, None, ftar)
    fd = f[i0]
wd = 2 * np.pi * fd
f, x, K0, M0 = solve(mesh, l, 0.97 * ftar, 1.03 * ftar, wd, cowling=cow)
i0, ef = pick(f, x, M0, None, ftar)
f0 = f[i0]; x0 = x[:, i0]
w0 = 2 * np.pi * f0
nrm = x0 @ M0 @ x0
res = {'label': label, 'l': l, 'variant': var, 'hfine': hfine, 'ndof': mesh.ndof, 'f_uHz': f0 * 1e6,
       'cmb_energy_frac': ef, 'others_in_window_uHz': [fi * 1e6 for fi in f], 'fd': {}, 'hf': {}, 'overlap_min': 1.0}

def shell_HF(h1, h2):
    pert_p = [(CMB + h1, CMB + h2, EPS)]; pert_m = [(CMB + h1, CMB + h2, -EPS)]
    Kp, Mp = assemble(mesh, l, wd, pert_p, cow); Km, Mm = assemble(mesh, l, wd, pert_m, cow)
    dK = (Kp - Km) / (2 * EPS); dM = (Mp - Mm) / (2 * EPS)
    dw2 = (x0 @ dK @ x0 - w0**2 * (x0 @ dM @ x0)) / nrm
    return dw2 / (2 * w0) / (2 * np.pi) * 1e6, (Kp, Mp, Km, Mm)

for name, (h1, h2) in SHELLS.items():
    hf, mats = shell_HF(h1, h2)
    res['hf'][name] = hf
    # finite difference of eigenfrequency
    fs = []
    for (Kx, Mx) in [(mats[0], mats[1]), (mats[2], mats[3])]:
        Keff, Mss, sidx, pidx, X = reduce(mesh, Kx, Mx)
        from scipy.linalg import eigh
        ev, vec = eigh(Keff, Mss, subset_by_value=((2 * np.pi * 0.97 * ftar)**2, (2 * np.pi * 1.03 * ftar)**2))
        full = np.zeros((mesh.ndof, len(ev))); full[sidx] = vec; full[pidx] = -X @ vec
        fr = np.sqrt(ev) / (2 * np.pi)
        j, ov = pick(fr, full, M0, x0, ftar)
        res['overlap_min'] = min(res['overlap_min'], ov)
        fs.append(fr[j])
    res['fd'][name] = (fs[0] - fs[1]) / (2 * EPS) * 1e6

prof = []
for h1, h2 in zip(PROF[:-1], PROF[1:]):
    hf, _ = shell_HF(h1, h2)
    prof.append([h1, h2, hf])
res['hf_profile'] = prof
for k in ('fd', 'hf'):
    d = res[k]
    d['h0_391'] = d['h0_100'] + d['h100_391']
    d['w100'] = d['h0_100'] / d['h0_391']
    d['w50'] = d['h0_50'] / d['h0_391']
res['seconds'] = time.time() - t0
json.dump(res, open(out, 'w'), indent=1)
print(json.dumps(res, indent=1))
