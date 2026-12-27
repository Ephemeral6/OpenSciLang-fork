"""Analyse shell_check.py outputs.  usage: python -I analyze_check.py OUTDIR"""
import sys, json
import numpy as np
from scipy import stats

D = sys.argv[1]
cases = ['B', 'C', 'D', 'E', 'F']
MM, NN = 16, 32
def ix(m, n):
    return (m if m >= 0 else 2 * MM + 1 + m, n if n >= 0 else 2 * NN + 1 + n)
def take(A, modes):
    return np.array([A[..., ix(m, n)[0], ix(m, n)[1]] for m, n in modes]).T  # works for 2-D and stacked 3-D
def p2(stat, dof):
    c = stats.chi2.cdf(stat, dof)
    return 2 * min(c, 1 - c)

Z4 = [(m, 0) for m in range(1, 5)]
A4 = [(0, n) for n in range(1, 5)]
MIX = [(m, n) for n in range(1, 5) for m in list(range(-8, 0)) + list(range(1, 9))]
FIT = [(m, 0) for m in range(1, 9)] + [(m, n) for n in range(1, 5) for m in range(-8, 9)]
DU_RMS = np.sqrt(np.mean(np.array([-0.0431, -0.0071, -0.0363, -0.0124, 0.0575, -0.0220]) ** 2))  # 27ed table, B-G
rows = {}
for c in cases:
    r = json.load(open(f'{D}/{c}.json'))
    z = np.load(f'{D}/{c}_main.npz')
    M, G, uh, Qh = z['M'], z['G'], z['uh'], z['Qh']
    o = dict(case=c, d=r['d'], dU=r['dU'], v1=r['v1'], vprof=r['vprof'], yplus=r['yplus'], dup=r['dupdiff'],
             sha=r['sha256'][:12])
    o['sig_z'] = np.sqrt(take(M, Z4).mean()); o['sig_az'] = np.sqrt(take(M, A4).mean())
    for name, S in (('z', Z4), ('az', A4), ('mix', MIX)):
        m_, g_ = take(M, S), take(G, S)
        o['R_' + name] = (m_ / g_).mean()            # mean of per-mode ratios
        o['Rm_' + name] = m_.mean() / g_.mean()      # ratio of means
        o['p_' + name] = p2(2 * (m_ / g_).sum(), 2 * len(S))
    o['aniso_meas'] = take(M, A4).mean() / take(M, Z4).mean()
    o['aniso_gauss'] = take(G, A4).mean() / take(G, Z4).mean()
    # linear coherence Qh ~ beta*uh
    def fit(S):
        a, b = take(uh, S), take(Qh, S)
        bc = (np.conj(a) * b).sum() / (np.abs(a) ** 2).sum()
        rho = abs((np.conj(a) * b).sum()) / np.sqrt((np.abs(a) ** 2).sum() * (np.abs(b) ** 2).sum())
        return bc, rho
    bc, rho = fit(FIT)
    o['beta76'] = bc; o['rho76'] = rho
    o['beta_az'], o['rho_az'] = fit(A4)
    o['beta_z'], o['rho_z'] = fit(Z4)
    br = bc.real
    for name, S in (('az', A4), ('z', Z4)):
        a, b, g = take(uh, S), take(Qh, S), take(G, S)
        o['resid_' + name] = (np.abs(b - br * a) ** 2).sum() / g.sum()
        o['coh_' + name] = (br ** 2 * np.abs(a) ** 2).sum() / g.sum()   # beta^2 P / G
        o['P_' + name] = (np.abs(a) ** 2).sum()
    # zero-wavenumber Gaussian term
    G0, P4 = r['G0'], r['P4']
    o['sqrtG0'] = np.sqrt(G0); o['Neff_full'] = G0 ** 2 / P4
    o['se_pairs'] = np.sqrt(5.0 / 3.0 * P4) / G0      # q and -q are the same mode
    o['se_indep'] = np.sqrt(5.0 / 6.0 * P4) / G0      # treating q, -q as independent
    top = z['top']
    o['top10_share'] = top[:20, 2].sum() / G0       # 10 modes = 20 full-plane entries
    o['top1'] = (int(top[0, 0]), int(top[0, 1])); o['top1_share'] = 2 * top[0, 2] / G0
    En, Em0 = z['En'], z['Em0']
    o['m0_frac_n1_8'] = Em0[:8] / En[:8]
    o['En'] = En
    sig_lin = np.sqrt(G0 + br ** 2 * DU_RMS ** 2)
    o['z_z'] = r['d'] / o['sig_z']; o['z_az'] = r['d'] / o['sig_az']; o['z_G0'] = r['d'] / np.sqrt(G0)
    o['z_G0lin'] = r['d'] / sig_lin
    try:
        s = np.load(f'{D}/{c}_sur.npz')
        Ms, Gs = s['M'], s['G']
        for name, S in (('z', Z4), ('az', A4), ('mix', MIX)):
            o['sur_Rm_' + name] = (take(Ms, S).mean(axis=1) / take(Gs, S).mean(axis=1))
        o['nsur'] = Ms.shape[0]
    except FileNotFoundError:
        o['nsur'] = 0
    rows[c] = o

f = lambda x: f'{x:.3g}' if isinstance(x, float) or isinstance(x, np.floating) else str(x)
print('DU_RMS', DU_RMS)
for c in cases:
    o = rows[c]
    print(f"\n== {c}  sha {o['sha']} y+ {o['yplus']:.3f} dup {o['dup']}  v1 {o['v1']:.5f} vprof {o['vprof']:.5f} d {o['d']:+.5f} dU {o['dU']:+.4f}")
    print(f"  sigma z(m1-4) {o['sig_z']:.4f}  az(n1-4) {o['sig_az']:.4f}")
    for nm in ('z', 'az', 'mix'):
        print(f"  R_{nm}: mean-of-ratios {o['R_'+nm]:.3f}  ratio-of-means {o['Rm_'+nm]:.3f}  p2 {o['p_'+nm]:.2g}")
    print(f"  anisotropy measured {o['aniso_meas']:.2f}  gaussian {o['aniso_gauss']:.2f}  meas/gauss {o['aniso_meas']/o['aniso_gauss']:.2f}")
    print(f"  beta76 {o['beta76']:.3f} rho76 {o['rho76']:.2f} | az-only beta {o['beta_az']:.3f} rho {o['rho_az']:.2f} | z-only beta {o['beta_z']:.3f} rho {o['rho_z']:.2f}")
    print(f"  resid/G az {o['resid_az']:.2f} z {o['resid_z']:.2f} | beta^2 P/G az {o['coh_az']:.2f} z {o['coh_z']:.2f} | P az {o['P_az']:.3g} P z {o['P_z']:.3g}")
    print(f"  sqrtG0 {o['sqrtG0']:.4f} Neff_full {o['Neff_full']:.1f} relSE pairs {o['se_pairs']:.2f} indep {o['se_indep']:.2f} top10 {o['top10_share']:.2f} top1 {o['top1']} {o['top1_share']:.2f}")
    print(f"  m=0 share of snapshot E(n), n=1..8: {np.round(o['m0_frac_n1_8'], 2)}")
    print(f"  z: z {o['z_z']:.2f} az {o['z_az']:.2f} G0 {o['z_G0']:.2f} G0+lin {o['z_G0lin']:.2f}")
    if o['nsur']:
        print(f"  surrogates n={o['nsur']}: ratio-of-means z {np.mean(o['sur_Rm_z']):.2f}+-{np.std(o['sur_Rm_z']):.2f}  az {np.mean(o['sur_Rm_az']):.2f}+-{np.std(o['sur_Rm_az']):.2f}  mix {np.mean(o['sur_Rm_mix']):.2f}+-{np.std(o['sur_Rm_mix']):.2f}")

print('\n== pooled')
for nm in ('z', 'az', 'mix'):
    vals = [rows[c]['Rm_' + nm] for c in cases]
    k = {'z': 4, 'az': 4, 'mix': 64}[nm]
    print(f"  {nm}: per-case ratio-of-means {np.round(vals, 2)} mean {np.mean(vals):.2f}; mean of per-mode ratios over cases {np.mean([rows[c]['R_'+nm] for c in cases]):.2f}")
    S = 2 * k * sum(rows[c]['R_' + nm] for c in cases)
    print(f"     chi2_{2*k*5} on per-mode ratios: two-sided p {p2(S, 2*k*5):.2g}")
for nm in ('z', 'az', 'G0', 'G0lin'):
    zz = np.array([rows[c]['z_' + nm] for c in cases])
    print(f"  sum z^2 [{nm}] {np.sum(zz**2):.2f}  chi2_5 upper tail {stats.chi2.sf(np.sum(zz**2), 5):.3f}")
d = np.array([rows[c]['d'] for c in cases]); lin = np.array([rows[c]['beta76'].real * rows[c]['dU'] for c in cases])
print(f"  linear extrapolation: corr(d, beta*dU) {np.corrcoef(d, lin)[0,1]:.2f}, sign agreement {int(np.sum(np.sign(d)==np.sign(lin)))}/5, rms d {np.sqrt(np.mean(d**2)):.3f} -> {np.sqrt(np.mean((d-lin)**2)):.3f}")
