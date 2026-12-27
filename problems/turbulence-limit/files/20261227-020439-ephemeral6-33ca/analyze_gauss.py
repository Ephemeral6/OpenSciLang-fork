#!/usr/bin/env python3
"""Summarise gauss_split.py / map_extract.py outputs.
Usage: python -I analyze_gauss.py RED_DIR PROFILE_DIR"""
import sys, os
import numpy as np
from scipy import stats

d0, pdir = sys.argv[1], sys.argv[2]
cases = [c for c in 'BCDEF' if os.path.exists(os.path.join(d0, c + '.npz'))]
RE = dict(B=500, C=1140, D=2000, E=3000, F=6000)
# shell height y+ = (1 - r/R) Re_tau with r/R from README file notes and Re_tau from the README case table
RR = dict(B=0.98228586, C=0.9921616, D=0.9955005, E=0.99700695, F=0.9985032)
RT = dict(B=495.6, C=1132.2, D=1972.0, E=3026.8, F=6006.4)
YP = {c: (1 - RR[c]) * RT[c] for c in RR}
ref27 = dict(B=(0.1037, 0.166), C=(0.0893, 0.200), D=(0.0822, 0.245),
             E=(0.0556, 0.121), F=(0.0766, 0.121))         # 27ed table
NMOD = 4


def p2(ratio, dof):
    c = stats.chi2.cdf(ratio * dof, dof)
    return 2 * min(c, 1 - c)


def prof(c):
    a = np.loadtxt(os.path.join(pdir, 'Pipe_profiles_Retau%d.dat' % RE[c]), comments=('#', '%'))
    y, U, v = a[:, 0], a[:, 1], a[:, 3]
    o = np.argsort(y)
    return np.interp(YP[c], y[o], U[o]), np.interp(YP[c], y[o], v[o])


def beta_fit(d, MZ, nmax=4, mmax=8, sel=None):
    U, Q, G = d['Ublk'], d['Qblk'], d['Gblk']
    if sel is None:
        sel = np.zeros(U.shape, bool)
        sel[MZ - mmax:MZ + mmax + 1, 0:nmax + 1] = True
        sel[MZ - mmax:MZ + 1, 0] = False          # n = 0 row: m > 0 only
    u, q, g = U[sel], Q[sel], G[sel]
    b = ((q * u.conj()).sum() / (np.abs(u) ** 2).sum()).real
    rho = np.corrcoef(np.r_[q.real, q.imag], np.r_[u.real, u.imag])[0, 1]
    return b, rho, (np.abs(q) ** 2).sum() / g.sum(), (np.abs(q - b * u) ** 2).sum() / g.sum()


rows = []
for c in cases:
    d = np.load(os.path.join(d0, c + '.npz'))
    M, G, MZ = d['Mblk'], d['Gblk'], int(d['MZ'])
    var, G0, P4 = float(d['var']), float(d['G0']), float(d['P4'])
    print('==', c, 'Re_tau~%d  Nz=Ntheta=%d  shell y+=%.4f  var=%.5f' % (RE[c], int(d['nz']), YP[c], var))
    mz = M[MZ + 1:MZ + 17, 0]; gz = G[MZ + 1:MZ + 17, 0]
    mt = M[MZ, 1:17]; gt = G[MZ, 1:17]
    sz, st = np.sqrt(mz[:NMOD].mean()), np.sqrt(mt[:NMOD].mean())
    print(' [1] measured sigma z(m1-4)=%.4f theta(n1-4)=%.4f   27ed: %.4f %.3f' % (sz, st, *ref27[c]))
    print(' [2] Gaussian sigma z(m1-4)=%.4f theta(n1-4)=%.4f  zero-k sqrt(G0)=%.4f' %
          (np.sqrt(gz[:NMOD].mean()), np.sqrt(gt[:NMOD].mean()), np.sqrt(G0)))
    print('     Gaussian shape G(k)/G0  z m=1,2,4,8,16:', ' '.join('%.3f' % (gz[i - 1] / G0) for i in (1, 2, 4, 8, 16)),
          '| theta n=1,2,4,8,16:', ' '.join('%.3f' % (gt[i - 1] / G0) for i in (1, 2, 4, 8, 16)))
    for lab, mm, gg in (('z', mz, gz), ('theta', mt, gt)):
        for K in (4, 8, 16):
            r = (mm[:K] / gg[:K]).mean()
            print('     R %-5s modes 1-%-2d: mean M/G = %.3f  (chi2_%d/%d two-sided p = %.3g)' % (lab, K, r, 2 * K, 2 * K, p2(r, 2 * K)))
    print('     per-mode R z m1-8  :', ' '.join('%.2f' % x for x in mz[:8] / gz[:8]))
    print('     per-mode R th n1-8 :', ' '.join('%.2f' % x for x in mt[:8] / gt[:8]))
    am = mt[:NMOD].mean() / mz[:NMOD].mean(); ag = gt[:NMOD].mean() / gz[:NMOD].mean()
    print('     anisotropy theta/z (modes 1-4): measured %.2f  Gaussian %.3f' % (am, ag))
    mix_m = np.concatenate([M[MZ + 1:MZ + 9, 1:5].ravel(), M[MZ - 8:MZ, 1:5].ravel()])
    mix_g = np.concatenate([G[MZ + 1:MZ + 9, 1:5].ravel(), G[MZ - 8:MZ, 1:5].ravel()])
    rm = (mix_m / mix_g).mean()
    print('     mixed modes 1<=n<=4, 1<=|m|<=8 (64): mean R = %.3f  (chi2_128 p = %.3g)' % (rm, p2(rm, 128)))
    # [3] composition of G0
    top = d['top']
    neff = G0 ** 2 / P4
    rse = np.sqrt(20.0 / 24.0 * P4) / G0
    print(' [3] G0: effective number of u modes (sum P^2)^2/sum P^4 = %.1f ; Gaussian rel. s.e. of G0 = %.2f' % (neff, rse))
    print('     top 5 u modes (m, n, share of G0):', '; '.join('(%d,%d) %.3f' % (int(a), int(b), s) for a, b, s in top[:5]),
          '| top-10 share %.3f' % top[:, 2].sum())
    # [4] snapshot azimuthal spectrum vs time-averaged map at the same y+
    mp = np.load(os.path.join(d0, 'map_%s.npz' % c))
    Es, Es0, Em = d['Eth'][1:65], d['Eth_m0'][1:65], mp['E']
    print(' [4] time-avg var without n=0: map %.4f ; snapshot %.4f' % (float(mp['tot']), float(d['Eth'][1:].sum())))
    print('     snapshot/time-avg E(n), n=1..8 :', ' '.join('%.2f' % x for x in Es[:8] / Em[:8]))
    print('     m=0 share of snapshot E(n), n=1..8:', ' '.join('%.2f' % x for x in Es0[:8] / Es[:8]))
    print('     sum n=1..8: snapshot/time-avg %.2f ; n=9..64: %.2f' % (Es[:8].sum() / Em[:8].sum(), Es[8:].sum() / Em[8:].sum()))
    # [5] linear modulation fit Qhat_k ~ beta uhat_k
    b, rho, mg, rg = beta_fit(d, MZ)
    th = np.zeros(d['Ublk'].shape, bool); th[MZ, 1:5] = True
    zz = np.zeros(d['Ublk'].shape, bool); zz[MZ + 1:MZ + 5, 0] = True
    bt, rt, mgt, rgt = beta_fit(d, MZ, sel=th)
    bz, rz, mgz, rgz = beta_fit(d, MZ, sel=zz)
    # residual using the common beta on the two directional sets
    def resid(sel):
        U, Q, Gb = d['Ublk'][sel], d['Qblk'][sel], d['Gblk'][sel]
        return (np.abs(Q - b * U) ** 2).sum() / Gb.sum()
    print(' [5] beta (0<=n<=4,|m|<=8, 72 modes) = %.3f  corr = %.2f  M/G = %.2f -> residual/G = %.2f' % (b, rho, mg, rg))
    print('     theta n1-4 only: beta %.3f corr %.2f ; z m1-4 only: beta %.3f corr %.2f' % (bt, rt, bz, rz))
    print('     with common beta: residual/G theta n1-4 = %.2f (was %.2f), z m1-4 = %.2f (was %.2f)' % (resid(th), mgt, resid(zz), mgz))
    # [6] snapshot vs profile
    Up, vp = prof(c)
    dd, dU = var - vp, float(d['Ubar']) - Up
    rows.append(dict(c=c, sz=sz, st=st, gz=np.sqrt(gz[:NMOD].mean()), gt=np.sqrt(gt[:NMOD].mean()),
                     g0=np.sqrt(G0), Rz=mz[:NMOD].mean() / gz[:NMOD].mean(), Rt=mt[:NMOD].mean() / gt[:NMOD].mean(),
                     am=am, ag=ag, rm=rm, b=b, rho=rho, d=dd, dU=dU, vp=vp, rse=rse, neff=neff, G0=G0))
    print(' [6] v_prof=%.5f d=v1-v_prof=%+.5f  Ubar-U+_prof=%+.4f  beta*dU=%+.4f' % (vp, dd, dU, b * dU))

print('\n== summary (sigma = sqrt of mean of modes 1-4; R = mean M / mean G, modes 1-4)')
print('case sig_z  sig_th Gsig_z Gsig_th sqrtG0  R_z   R_th  aniso_meas aniso_G R_mixed beta  corr')
for r in rows:
    print('%-3s %6.4f %6.4f %6.4f %6.4f  %6.4f %5.2f %5.2f    %5.2f     %5.2f   %5.2f  %5.2f %5.2f' %
          (r['c'], r['sz'], r['st'], r['gz'], r['gt'], r['g0'], r['Rz'], r['Rt'], r['am'], r['ag'], r['rm'], r['b'], r['rho']))
for lab in ('Rz', 'Rt', 'rm'):
    vals = np.array([r[lab] for r in rows]); dof = (128 if lab == 'rm' else 8) * len(rows)
    print('pooled %s over %d cases = %.3f  (chi2_%d two-sided p = %.3g)' % (lab, len(rows), vals.mean(), dof, p2(vals.mean(), dof)))

print('\n== z-scores of the snapshot-profile deviation d under different sigma_1 estimates')
dU = np.array([r['dU'] for r in rows])
dU_rms6 = np.sqrt(np.mean(np.r_[dU, -0.0220] ** 2))   # G value of Ubar-U_prof from 27ed/d1a0 table
print('rms(Ubar-U_prof) over B-F + G(27ed) = %.4f' % dU_rms6)
print('case   d        z(z-modes) z(theta) z(G0)  z(G0+lin)   corr. d vs beta*dU')
Z = {k: [] for k in ('z', 't', 'g', 'l')}
for r in rows:
    sl = np.sqrt(r['G0'] + r['b'] ** 2 * dU_rms6 ** 2)
    zz = (r['d'] / r['sz'], r['d'] / r['st'], r['d'] / r['g0'], r['d'] / sl)
    for k, v in zip('ztgl', zz):
        Z[k].append(v)
    print('%-3s %+8.4f   %6.2f   %6.2f   %6.2f   %6.2f   (sigma_lin=%.4f, G0 rel.se %.2f)' % ((r['c'], r['d']) + zz + (sl, r['rse'])))
for k, lab in zip('ztgl', ('z-modes', 'theta-modes', 'G0', 'G0+lin')):
    s = np.sum(np.array(Z[k]) ** 2)
    print('sum z^2 (%s) = %.2f ; chi2_%d upper tail p = %.3g ; largest |z| = %.2f' % (lab, s, len(rows), stats.chi2.sf(s, len(rows)), np.max(np.abs(Z[k]))))
dd = np.array([r['d'] for r in rows]); bd = np.array([r['b'] * r['dU'] for r in rows])
print('Pearson corr(d, beta*dU) over %d cases = %.2f ; sign agreement %d/%d' % (len(rows), np.corrcoef(dd, bd)[0, 1], int(np.sum(np.sign(dd) == np.sign(bd))), len(rows)))
print('rms d = %.4f ; rms(d - beta*dU) = %.4f' % (np.sqrt(np.mean(dd ** 2)), np.sqrt(np.mean((dd - bd) ** 2))))
