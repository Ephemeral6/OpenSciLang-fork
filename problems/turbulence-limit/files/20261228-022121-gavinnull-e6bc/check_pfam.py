# Independent re-check of the single-parameter-family profile chi^2 (turbulence-limit).
# usage: python -I check_pfam.py ROMA_DIR Y_DIR
import sys, os, hashlib
import numpy as np
from scipy.optimize import brentq

roma_dir, y_dir = sys.argv[1], sys.argv[2]

def sha(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()

def load(path):
    rows = []
    for l in open(path):
        s = l.strip()
        if not s or s[0] in '%#':
            continue
        rows.append([float(x) for x in s.split()])
    return np.array(rows)

def peak(y, v):
    # grid max in 5<=y+<=40, then 3-point parabola in y+ through max and neighbours
    idx = np.where((y >= 5) & (y <= 40))[0]
    i = idx[np.argmax(v[idx])]
    x0, x1, x2 = y[i-1], y[i], y[i+1]
    f0, f1, f2 = v[i-1], v[i], v[i+1]
    c = np.polyfit([x0, x1, x2], [f0, f1, f2], 2)
    xv = -c[1] / (2*c[0])
    return np.polyval(c, xv), xv, v[i], y[i], i

# Roma B-G: Re_tau and T u_tau/R from README case table (current release 2024-2025)
roma = [('B', 500, 495.6, 192.9), ('C', 1140, 1132.2, 50.4), ('D', 2000, 1972.0, 45.1),
        ('E', 3000, 3026.8, 26.9), ('F', 6000, 6006.4, 18.2), ('G', 12000, 12054.5, 6.99)]
R = {}
print('== Roma peaks (col1 y+, col4 <uz^2>+ variance)')
for name, tag, re_, T in roma:
    f = os.path.join(roma_dir, 'Pipe_profiles_Retau%d.dat' % tag)
    d = load(f)
    P, yp, gm, ygm, i = peak(d[:, 0], d[:, 3])
    R[name] = dict(Re=re_, T=T, P=P, gridmax=gm)
    print('%s %-30s sha256=%s Re=%.1f T=%.2f P=%.5f y+=%.2f gridmax=%.5f@%.2f' %
          (name, os.path.basename(f), sha(f)[:16], re_, T, P, yp, gm, ygm))

# Yao et al. series: Re_tau = paper table values
yser = [('Y549', '550', 549.0), ('Y998', '1K', 998.0), ('Y2001', '2K', 2001.0), ('Y5197', '5K', 5197.0)]
Y = {}
print('== Y peaks (RMS.dat col3 y+, col6 uzuz; RMS_stdev.dat col6)')
for name, tag, re_ in yser:
    f = os.path.join(y_dir, 'PIPE_Re%s_RMS.dat' % tag)
    fs = os.path.join(y_dir, 'PIPE_Re%s_RMS_stdev.dat' % tag)
    d, ds = load(f), load(fs)
    assert d.shape[0] == ds.shape[0], (d.shape, ds.shape)
    # rows are matched by r (column 1); the stdev files' y+ differs slightly (different uTau in header)
    assert np.allclose(d[:, 0], ds[:, 0], rtol=0, atol=1e-6)
    P, yp, gm, ygm, i = peak(d[:, 2], d[:, 5])
    s = ds[i, 5]
    Y[name] = dict(Re=re_, P=P, s=s)
    print('%s sha256(RMS)=%s sha256(stdev)=%s P=%.5f y+=%.2f gridmax=%.5f@%.2f s_file=%.5f' %
          (name, sha(f)[:16], sha(fs)[:16], P, yp, gm, ygm, s))

def g(p, Re, Re0=1000.0):
    x = np.log(np.asarray(Re) / Re0)
    if abs(p) < 1e-12:
        return x
    return -np.expm1(-p*x) / p

def sig_roma(names, s, e):
    return np.array([np.sqrt(s**2 / R[n]['T'] + 0.004**2 + e**2) for n in names])

def sig_y(names, e):
    return np.array([np.sqrt(Y[n]['s']**2 + 0.004**2 + e**2) for n in names])

def chi2(p, groups):
    # groups: list of (Re array, P array, sigma array); separate intercept per group, shared B
    ng = len(groups)
    rows, b, w = [], [], []
    for k, (Re, P, sg) in enumerate(groups):
        for r, y, s_ in zip(Re, P, sg):
            row = np.zeros(ng + 1); row[k] = 1.0; row[-1] = g(p, r)
            rows.append(row / s_); b.append(y / s_)
    A = np.array(rows); b = np.array(b)
    coef, *_ = np.linalg.lstsq(A, b, rcond=None)
    res = b - A @ coef
    return float(res @ res), coef

PG = np.round(np.arange(-1.0, 2.0 + 1e-9, 0.001), 3)

def profile(groups, label):
    c = np.array([chi2(p, groups)[0] for p in PG])
    k = int(np.argmin(c)); cmin = c[k]
    ok = np.where(c - cmin <= 3.841)[0]
    contiguous = (ok[-1] - ok[0] + 1) == len(ok)
    c0 = c[np.argmin(abs(PG - 0.0))]; cq = c[np.argmin(abs(PG - 0.25))]
    npts = sum(len(gr[0]) for gr in groups); dof = npts - (len(groups) + 2)
    Bbest = chi2(PG[k], groups)[1][-1]
    print('%-34s pbest=%.3f chi2min=%.2f/%d chi2(0)=%.2f chi2(1/4)=%.2f d0=%.2f dq=%.2f CI=[%.3f, %.3f]%s B=%.3f' %
          (label, PG[k], cmin, dof, c0, cq, c0 - cmin, cq - cmin, PG[ok[0]], PG[ok[-1]],
           '' if contiguous else ' NONCONTIG', Bbest))

def rg(names, s, e):
    return (np.array([R[n]['Re'] for n in names]), np.array([R[n]['P'] for n in names]), sig_roma(names, s, e))

def yg(names, e):
    return (np.array([Y[n]['Re'] for n in names]), np.array([Y[n]['P'] for n in names]), sig_y(names, e))

BG = list('BCDEFG'); CG = list('CDEFG'); DG = list('DEFG'); CF = list('CDEF'); BE = list('BCDE')
Yall = ['Y549', 'Y998', 'Y2001', 'Y5197']; Yhi = ['Y998', 'Y2001', 'Y5197']
for s2 in (0.125, 0.1246):
    sets = {'S1': (0.0625, 0.0), 'S2': (s2, 0.0), 'S2b': (s2, 0.025), 'S3': (s2, 0.077)}
    print('== profile chi2, s(S2,S2b,S3)=%g; p grid -1..2 step 0.001; CI: dchi2<=3.841' % s2)
    for lab, cases in (('B-G', BG), ('C-G', CG), ('D-G', DG)):
        for st, (s, e) in sets.items():
            profile([rg(cases, s, e)], '%s %s' % (lab, st))
    for st in ('S1', 'S2', 'S2b', 'S3'):
        s, e = sets[st]
        profile([rg(CG, s, e), yg(Yhi, e)], 'C-G+Y998-Y5197 %s' % st)
    for st in ('S1', 'S2'):
        s, e = sets[st]
        profile([rg(BG, s, e), yg(Yall, e)], 'B-G+Yall %s' % st)
    profile([rg(CF, *sets['S2'])], 'C-F S2')
    profile([rg(CF, *sets['S1'])], 'C-F S1')
    profile([rg(BE, *sets['S1'])], 'B-E S1')
    profile([rg(BE, *sets['S2'])], 'B-E S2')
profile([yg(Yall, 0.0)], 'Y only, file s')

print('== local exponents (exact 3-point solve)')
def local(r, P):
    lhs = (P[2] - P[1]) / (P[1] - P[0])
    f = lambda p: (g(p, r[2]) - g(p, r[1])) / (g(p, r[1]) - g(p, r[0])) - lhs
    return brentq(f, -5, 5, xtol=1e-12)
for tri in (('B', 'C', 'D'), ('C', 'D', 'E'), ('D', 'E', 'F'), ('E', 'F', 'G')):
    print('-'.join(tri), '%.3f' % local([R[n]['Re'] for n in tri], [R[n]['P'] for n in tri]))
for tri in (('Y549', 'Y998', 'Y2001'), ('Y998', 'Y2001', 'Y5197')):
    print('-'.join(tri), '%.3f' % local([Y[n]['Re'] for n in tri], [Y[n]['P'] for n in tri]))

print('== sensitivity: Re_tau from file headers (E 3027.3, F 6007.9, G 12054.6), S2 s=0.125')
R['E']['Re'], R['F']['Re'], R['G']['Re'] = 3027.3, 6007.9, 12054.6
profile([rg(CG, 0.125, 0.0)], 'C-G S2 (header Re)')
profile([rg(BG, 0.125, 0.0)], 'B-G S2 (header Re)')
profile([rg(CG, 0.125, 0.077)], 'C-G S3 (header Re)')
