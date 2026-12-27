#!/usr/bin/env python3
"""One-parameter Chen-Sreenivasan-form test on Rome pipe peaks B-G.
P = A - c * Re^(-1/4), A = 11.5 fixed (second-hand value, see criteria.md).
Usage: python -I cs_test.py PROFILE_DIR
Stage 1 (before reading peaks of F, G): fit c on B-E, write predictions to pred_FG.txt.
Stage 2: compare with F, G peaks; baselines; controls; Re_tau x2 sensitivity.
"""
import os, sys
import numpy as np

pdir = sys.argv[1]
A_CS = 11.5
NAME = dict(B=500, C=1140, D=2000, E=3000, F=6000, G=12000)
RET = dict(B=495.6, C=1132.2, D=1972.0, E=3026.8, F=6006.4, G=12054.5)   # README case table
S1 = dict(B=0.006, C=0.010, D=0.010, E=0.013, F=0.015, G=0.024)          # 793e sigma_P
S2 = dict(B=0.010, C=0.018, D=0.019, E=0.024, F=0.030, G=0.047)


def peak(c):
    a = np.loadtxt(os.path.join(pdir, 'Pipe_profiles_Retau%d.dat' % NAME[c]), comments=('#', '%'))
    y, v = a[:, 0], a[:, 3]                     # col 1 y+, col 4 axial variance
    w = np.where((y >= 5) & (y <= 40))[0]
    i = w[np.argmax(v[w])]
    assert w[0] < i < w[-1], 'peak at window edge'
    X = np.vander(y[i - 1:i + 2], 3)
    p2, p1, p0 = np.linalg.solve(X, v[i - 1:i + 2])
    assert p2 < 0
    yp = -p1 / (2 * p2)
    return yp, p0 + p1 * yp + p2 * yp * yp, y[i], v[i]


def fit_c(x, P, A=A_CS):
    g = x ** -0.25
    return float(np.sum((A - P) * g) / np.sum(g * g))   # LS for P = A - c g, A fixed


def fit_lin(f, P):
    M = np.vstack([np.ones_like(f), f]).T
    return np.linalg.lstsq(M, P, rcond=None)[0]


train, test = 'BCDE', 'FG'
pk = {c: peak(c) for c in train}
x = np.array([RET[c] for c in train]); P = np.array([pk[c][1] for c in train])
c1 = fit_c(x, P)
pred = {t: A_CS - c1 * RET[t] ** -0.25 for t in test}
with open('pred_FG.txt', 'w') as f:
    f.write('A=11.5 fixed, c fitted on B-E (equal weights): c=%.6f\n' % c1)
    for t in test:
        f.write('pred %s %.6f\n' % (t, pred[t]))
print(open('pred_FG.txt').read())
res1 = P - (A_CS - c1 * x ** -0.25)
print('training residuals (B-E):', ' '.join('%+.4f' % r for r in res1), ' rms %.4f' % np.sqrt(np.mean(res1 ** 2)))

# ---- stage 2
for t in test:
    pk[t] = peak(t)
print('\npeaks (quadratic y+, P | grid y+, P):')
for c in 'BCDEFG':
    print(' %s Re=%.1f  %.5f %.6f | %.5f %.6f' % ((c, RET[c]) + pk[c]))
models = {}
models['CS1 (A=11.5)'] = lambda r: A_CS - c1 * r ** -0.25
aL = fit_lin(np.log(x), P); models['log'] = lambda r: aL[0] + aL[1] * np.log(r)
aQ = fit_lin(x ** -0.25, P); models['-1/4 (2 free)'] = lambda r: aQ[0] + aQ[1] * r ** -0.25
print('\ncoefficients: log a=%.6f b=%.6f ; -1/4 c=%.6f d=%.6f (P=c+d*x^-1/4, so A=%.4f, c_cs=%.4f)'
      % (aL[0], aL[1], aQ[0], aQ[1], aQ[0], -aQ[1]))
print('\nmodel           train rms   e(F)=P-pred   e(G)     two-point MAE')
for k, m in models.items():
    tr = P - m(x)
    eF = pk['F'][1] - m(RET['F']); eG = pk['G'][1] - m(RET['G'])
    print('%-15s %8.4f   %+9.4f  %+9.4f   %.4f' % (k, np.sqrt(np.mean(tr ** 2)), eF, eG, (abs(eF) + abs(eG)) / 2))
print('error scenarios (793e sigma_P): F S1 %.3f S2 %.3f ; G S1 %.3f S2 %.3f ; C radial-grid sensitivity 0.077'
      % (S1['F'], S2['F'], S1['G'], S2['G']))
# weighted variant of the one-parameter fit (S2 weights) for sensitivity
w = np.array([1 / S2[c] ** 2 for c in train]); g = x ** -0.25
c1w = float(np.sum(w * (A_CS - P) * g) / np.sum(w * g * g))
print('S2-weighted one-parameter fit: c=%.4f  e(F)=%+.4f e(G)=%+.4f' %
      (c1w, pk['F'][1] - (A_CS - c1w * RET['F'] ** -0.25), pk['G'][1] - (A_CS - c1w * RET['G'] ** -0.25)))
# A-sensitivity: what A would the 1-parameter fit need to hit G exactly? scan
for A in (11.0, 11.3, 11.5, 12.1, 12.5):
    cc = fit_c(x, P, A)
    print(' A=%.1f: c=%.4f  train rms %.4f  e(F)=%+.4f  e(G)=%+.4f' %
          (A, cc, np.sqrt(np.mean((P - (A - cc * x ** -0.25)) ** 2)),
           pk['F'][1] - (A - cc * RET['F'] ** -0.25), pk['G'][1] - (A - cc * RET['G'] ** -0.25)))
# free A in the two-parameter fit (same as -1/4 baseline): A =
print('two-parameter fit implies A = %.4f' % aQ[0])

# ---- controls
print('\ncontrols:')
ctrue = 20.0
Psyn = A_CS - ctrue * x ** -0.25
print(' synthetic (A=11.5, c=20): recovered c = %.12f (rel err %.1e)' % (fit_c(x, Psyn), abs(fit_c(x, Psyn) - ctrue) / ctrue))
Psyn2 = aL[0] + aL[1] * np.log(x)
cbad = fit_c(x, Psyn2)
print(' synthetic log-law data fitted with CS1: c=%.4f train rms %.4f' % (cbad, np.sqrt(np.mean((Psyn2 - (A_CS - cbad * x ** -0.25)) ** 2))))
x2 = 2 * x
c2 = fit_c(x2, P)
for t in test:
    print(' Re_tau x2 (diameter misuse): c=%.4f  pred %s %.4f (was %.4f)  shift %+.2e'
          % (c2, t, A_CS - c2 * (2 * RET[t]) ** -0.25, pred[t], A_CS - c2 * (2 * RET[t]) ** -0.25 - pred[t]))
print(' (one-parameter fit: rescaling Re_tau by 2 only rescales c by 2^(1/4) = %.4f; c ratio %.4f)' % (2 ** 0.25, c2 / c1))
print(' external-constant case: if (A, c) were defined with the radius but applied with Re based on the diameter,')
for t in test:
    print('   prediction shift at %s = c (1 - 2^-1/4) Re^-1/4 = %.4f  (c = %.4f)' % (t, c1 * (1 - 2 ** -0.25) * RET[t] ** -0.25, c1))
