"""Analysis of the reduced shell sums. Usage: python -I analyze.py NPZ_DIR PROF_DIR"""
import sys, os
import numpy as np
from scipy import stats

npzdir, profdir = sys.argv[1], sys.argv[2]
# case table and shell radii from the database README (pipe/README.txt)
cases = [('B', 500, 495.6, 192.9, 0.98228586), ('C', 1140, 1132.2, 50.4, 0.9921616),
         ('D', 2000, 1972.0, 45.1, 0.9955005), ('E', 3000, 3026.8, 26.9, 0.99700695),
         ('F', 6000, 6006.4, 18.2, 0.9985032), ('G', 12000, 12054.5, 6.99, 0.9993553)]
Lz, Lt = 15.0, 2 * np.pi

def loadprof(fn):
    rows = []
    for line in open(fn):
        p = line.split()
        try:
            rows.append([float(x) for x in p])
        except ValueError:
            continue
    a = np.array([r for r in rows if len(r) >= 4])
    return a[np.argsort(a[:, 0])]

def pgram(x, L):
    """I_m = |dx sum (x - mean) e^{-i k_m s}|^2 / L, m = 0..N/2"""
    n = len(x); dx = L / n
    F = dx * np.fft.rfft(x - x.mean())
    return np.abs(F) ** 2 / L

res = {}
print('case  Re_tau   y+     v_prof    v1        d        d/v_prof   Ubar-Uprof   maxdup')
for name, tag, Re, T, r in cases:
    d = np.load(os.path.join(npzdir, name + '.npz'))
    nth, nz = int(d['nth']), int(d['nz'])
    N = nth * nz
    Ub = d['row_s1'].sum() / N
    v1 = d['row_s2'].sum() / N - Ub ** 2
    Q = d['row_s2'] / nth - 2 * Ub * d['row_s1'] / nth + Ub ** 2          # azimuthal mean of (U-Ub)^2, function of z
    Qt = d['col_s2'] / nz - 2 * Ub * d['col_s1'] / nz + Ub ** 2          # axial mean, function of theta
    pr = loadprof(os.path.join(profdir, 'Pipe_profiles_Retau%d.dat' % tag))
    yp = (1 - r) * Re
    vp = np.interp(yp, pr[:, 0], pr[:, 3]); Up = np.interp(yp, pr[:, 0], pr[:, 1])
    dd = v1 - vp
    Iz = pgram(Q, Lz); It = pgram(Qt, Lt)
    # block estimates
    nb = (nth // 32) * (nz // 32)
    bm = d['bs2'] / nb - 2 * Ub * d['bs1'] / nb + Ub ** 2
    blk = {}
    for nbk in (32, 16, 8, 4):
        f = 32 // nbk
        b = bm.reshape(nbk, f, nbk, f).mean(axis=(1, 3))
        blk[nbk] = np.sqrt(b.var(ddof=1) / b.size)
    res[name] = dict(Re=Re, T=T, yp=yp, vp=vp, v1=v1, d=dd, dU=Ub - Up, Iz=Iz, It=It, blk=blk,
                     mQ=Q.mean(), mQt=Qt.mean())
    print('%s  %7.1f  %5.2f  %.4f  %.4f  %+.4f  %+.2f%%  %+.4f  %.1e' % (name, Re, yp, vp, v1, dd, 100 * dd / vp, Ub - Up,
                                                                       float(d['maxdup'])))
    assert abs(Q.mean() - v1) < 1e-9 and abs(Qt.mean() - v1) < 1e-9

def sig_z(c, M):
    return np.sqrt(res[c]['Iz'][1:M + 1].mean() / Lz)

def sig_t(c, n0, n1):
    return np.sqrt(res[c]['It'][n0:n1 + 1].mean() / Lt)

C = [c[0] for c in cases]
rng = np.random.default_rng(12345)

def calib(sig, dof, label):
    z = np.array([res[c]['d'] / sig[c] for c in C])
    s = float((z ** 2).sum())
    sim = stats.f.rvs(1, dof, size=(400000, 6), random_state=rng).sum(1)
    p = float((sim >= s).mean())
    pchi = float(stats.chi2.sf(s, 6))
    print('  %-26s z: %s  sum z^2=%.2f  P(sum 6 F(1,%d) >= .)=%.3f  [chi2_6: %.3f]' %
          (label, ' '.join('%+.2f' % v for v in z), s, dof, p, pchi))
    return z

print('\nz-direction low-mode sigma1 (M modes, sigma1^2 = mean I_m / Lz), 95% chi2_{2M} interval')
for M in (1, 2, 4, 8, 16):
    out = []
    for c in C:
        s = sig_z(c, M)
        lo = s * np.sqrt(2 * M / stats.chi2.ppf(0.975, 2 * M)); hi = s * np.sqrt(2 * M / stats.chi2.ppf(0.025, 2 * M))
        out.append('%s %.4f [%.3f,%.3f]' % (c, s, lo, hi))
    print(' M=%2d  ' % M + '  '.join(out))
print('\nCalibration: sum of z^2 vs six independent F(1,2M) (Monte Carlo 400000)')
for M in (1, 2, 4, 8, 16):
    z = calib({c: sig_z(c, M) for c in C}, 2 * M, 'z-modes M=%d' % M)
    if M == 4:
        pE = 2 * stats.t.sf(abs(z[3]), 8)
        print('    E: z=%.2f, two-sided t_8 p=%.4f, P(at least one of 6)=%.3f' % (z[3], pE, 1 - (1 - pE) ** 6))

print('\nAzimuthal low modes of Q_theta (axial mean of (U-Ubar)^2), sigma^2 = mean I_n / (2 pi)')
print('case  sig_z(M=4)  sig_th(n=1..4)  ratio var th/z  P_F(8,8)>ratio | sig_th(n=2..4) sig_z(m=4..8) ratio  P_F(6,10) | combined(4+4) | blocks 32,16,8,4')
for c in C:
    sz, st = sig_z(c, 4), sig_t(c, 1, 4)
    rat = st ** 2 / sz ** 2
    st2 = sig_t(c, 2, 4); sz2 = np.sqrt(res[c]['Iz'][4:9].mean() / Lz)
    rat2 = st2 ** 2 / sz2 ** 2
    comb = np.sqrt((sz ** 2 + st ** 2) / 2)
    b = res[c]['blk']
    print('%s    %.4f      %.4f        %5.2f          %.4f        |  %.4f      %.4f     %5.2f  %.4f  |  %.4f  | %.4f %.4f %.4f %.4f' %
          (c, sz, st, rat, stats.f.sf(rat, 8, 8), st2, sz2, rat2, stats.f.sf(rat2, 6, 10), comb, b[32], b[16], b[8], b[4]))
    res[c]['st'] = st; res[c]['comb'] = comb
print('\nCalibration with other estimators')
z = calib({c: res[c]['st'] for c in C}, 8, 'azimuthal n=1..4')
pE = 2 * stats.t.sf(abs(z[3]), 8)
print('    E: z=%.2f, two-sided t_8 p=%.3f, P(at least one of 6)=%.3f' % (z[3], pE, 1 - (1 - pE) ** 6))
z = calib({c: res[c]['comb'] for c in C}, 16, 'combined z4+th4')
pE = 2 * stats.t.sf(abs(z[3]), 16)
print('    E: z=%.2f, two-sided t_16 p=%.3f, P(at least one of 6)=%.3f' % (z[3], pE, 1 - (1 - pE) ** 6))
for nbk in (32, 16, 8, 4):
    calib({c: res[c]['blk'][nbk] for c in C}, nbk * nbk - 1, 'blocks %dx%d' % (nbk, nbk))
drms = np.sqrt(np.mean([res[c]['d'] ** 2 for c in C]))
rel = np.sqrt(np.mean([(res[c]['d'] / res[c]['vp']) ** 2 for c in C]))
print('\nDirect: rms d = %.4f [%.3f, %.3f]; relative %.2f%% [%.2f%%, %.2f%%] (chi2_6 95%%)' %
      (drms, drms * np.sqrt(6 / stats.chi2.ppf(.975, 6)), drms * np.sqrt(6 / stats.chi2.ppf(.025, 6)),
       100 * rel, 100 * rel * np.sqrt(6 / stats.chi2.ppf(.975, 6)), 100 * rel * np.sqrt(6 / stats.chi2.ppf(.025, 6))))
print('\nComparison with 793e time-averaging terms s/sqrt(T u_tau/R): S2 s=0.125, S1 s=0.0625')
print('case  S2      S1      sig_z(M=4)  sig_th  min(all estimators)/S2')
for c in C:
    s2 = 0.125 / np.sqrt(res[c]['T']); s1 = 0.0625 / np.sqrt(res[c]['T'])
    allest = [sig_z(c, M) for M in (1, 2, 4, 8, 16)] + [res[c]['st'], res[c]['comb']] + list(res[c]['blk'].values())
    print('%s     %.4f  %.4f  %.4f      %.4f  %.2f' % (c, s2, s1, sig_z(c, 4), res[c]['st'], min(allest) / s2))
