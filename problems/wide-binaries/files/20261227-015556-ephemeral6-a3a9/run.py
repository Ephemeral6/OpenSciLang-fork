"""Run controls and the parallax-cut sweep. Usage: python run.py OUTDIR [NSYS]"""
import sys, os, math, json, csv
import numpy as np
from scipy.special import ndtr
import plxcut as P

outdir = sys.argv[1]
CTRL_N = int(float(os.environ.get("CTRL_N", "4e6")))
NSYS = int(float(sys.argv[2])) if len(sys.argv) > 2 else 10_000_000
os.makedirs(outdir, exist_ok=True)
log = open(os.path.join(outdir, 'output.txt'), 'w', encoding='utf-8')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s); log.write(s + '\n'); log.flush()


def expected_keep(dlin, sig, n):
    sd = sig * math.sqrt(2)
    a = n * sd
    p = ndtr((a - dlin) / sd) - ndtr((-a - dlin) / sd)
    return p.sum(), math.sqrt((p * (1 - p)).sum())


def noise_mask(o, sig, n, rng, shuffle=False):
    e1 = rng.normal(scale=sig, size=len(o['dplx']))
    e2 = rng.normal(scale=sig, size=len(o['dplx']))
    dp = o['dplx']
    if shuffle:
        dp = rng.permutation(dp)
    mask = np.abs(dp + e2 - e1) < n * sig * math.sqrt(2)
    return mask, e1, e2


say('# parallax-consistency cut vs depth term; NSYS per distance =', NSYS)
say('# seeds: sweep 20261230+d, controls 20261231..20261234, noise 7000+...')

# ---------------- controls ----------------
say('\n## 1. controls (d = 50 pc, 4e6 systems each)')
o, res, _ = P.simulate(50, CTRL_N, 20261231)
say('kepler max residual', f'{res:.2e}', 'kept systems', len(o['dplx']))
rng = np.random.default_rng(7001)
m, _, _ = noise_mask(o, 1e3, 3, rng)
s_all = P.stats(o, np.ones(len(m), bool)); s_m = P.stats(o, m)
say('C1 huge sigma (1e3 mas), n=3: keep fraction', f'{m.mean():.5f}', '; kZ_med all/kept',
    f"{s_all['kZ_med']:.4f}/{s_m['kZ_med']:.4f}", '; P(u>1) cd all/kept', f"{s_all['P1_cd']:.4f}/{s_m['P1_cd']:.4f}")
say('C3 P(u>sqrt2) none (no cut):', s_all['Pr2_none'], '; max u_none', f"{o['u_none'].max():.5f}")
for sig in (0.02, 0.05):
    for n in (2, 3):
        m, _, _ = noise_mask(o, sig, n, np.random.default_rng(7100 + int(sig * 1000) + n))
        ek, esd = expected_keep(o['dplx_lin'], sig, n)
        say(f'C4 sig={sig} n={n}: kept {m.sum()} expected(first-order) {ek:.1f} +- {esd:.1f}  z={(m.sum()-ek)/esd:+.2f}')
# exact vs first-order parallax difference
rel = np.abs(o['dplx'] - o['dplx_lin']) / np.maximum(np.abs(o['dplx']), 1e-30)
say('first-order dplx relative error median / 99%:', f'{np.median(rel):.2e} / {np.quantile(rel,0.99):.2e}')

of, _, _ = P.simulate(50, CTRL_N, 20261232, flat_z=True)
say('C2 flat z: max |dplx| (mas)', f"{np.abs(of['dplx']).max():.2e}")
for n in P.NS:
    m, _, _ = noise_mask(of, 0.02, n, np.random.default_rng(7200 + n))
    say(f'C2 flat z sig=0.02 n={n}: keep {m.mean():.5f}  erf(n/sqrt2) = {math.erf(n/math.sqrt(2)):.5f}  (N={len(m)})')
say('C2 flat z: kZ_med', f"{np.median(of['kZ']):.3e}", '(depth term should vanish)')

oa, _, _ = P.simulate(50, CTRL_N, 20261233, plx_unit=1.0)  # injected bug: parallax in arcsec
for sig in (0.02, 0.05):
    m, _, _ = noise_mask(oa, sig, 3, np.random.default_rng(7300 + int(sig * 1000)))
    ek, esd = expected_keep(oa['dplx_lin'], sig, 3)
    say(f'C5 INJECTED arcsec bug sig={sig} n=3: kept {m.sum()} expected {ek:.1f} +- {esd:.1f}  z={(m.sum()-ek)/esd:+.1f}')

for sig in (0.01, 0.02):
    m, _, _ = noise_mask(o, sig, 3, np.random.default_rng(7400 + int(sig * 1000)))
    ms, _, _ = noise_mask(o, sig, 3, np.random.default_rng(7500 + int(sig * 1000)), shuffle=True)
    say(f'C6 sig={sig} n=3: kZ_med all {s_all["kZ_med"]:.4f}  real cut {P.stats(o,m)["kZ_med"]:.4f} (keep {m.mean():.4f})'
        f'  shuffled cut {P.stats(o,ms)["kZ_med"]:.4f} (keep {ms.mean():.4f})')

# ---------------- sweep ----------------
say('\n## 2. sweep (sigma_v=25 km/s gaussian, beta=1.6 sma, thermal e, s_obs 18-22 kau, M=1)')
rows = []
for d in P.DISTS:
    o, res, _ = P.simulate(d, NSYS, 20261230 + d)
    N = len(o['dplx'])
    base = P.stats(o, np.ones(N, bool))
    exc0 = base['P1_cd'] - base['P1_none']; exc0v = base['P1_vr'] - base['P1_none']
    say(f'\n### d = {d} pc, N = {N}, kepler res {res:.1e}')
    say(f"no cut: kZ med/p90 {base['kZ_med']:.3f}/{base['kZ_p90']:.3f}  |z|/s med/p90 {base['xz_med']:.3f}/{base['xz_p90']:.3f}"
        f"  P(u>1) none/cd/vr {base['P1_none']:.4f}/{base['P1_cd']:.4f}/{base['P1_vr']:.4f}  P(u>sqrt2) cd {base['Pr2_cd']:.5f}")
    rows.append(dict(d=d, sig='none', n='none', keep=1.0, **base, exc_cd=exc0, exc_vr=exc0v))
    for sig in P.SIGS:
        for n in P.NS:
            rng = np.random.default_rng(int(9000 + d * 100 + sig * 1000 + n))
            m, e1, e2 = noise_mask(o, sig, n, rng)
            st = P.stats(o, m)
            exc = st['P1_cd'] - st['P1_none']; excv = st['P1_vr'] - st['P1_none']
            rows.append(dict(d=d, sig=sig, n=n, keep=float(m.mean()), **st, exc_cd=exc, exc_vr=excv))
            eta = 1000.0 * (20e3 / P.PC_AU) / d**2 / (sig * math.sqrt(2))
            rows[-1]['eta'] = eta
            say(f"sig={sig:<5} n={n} eta={eta:6.3f}: keep {m.mean():.4f}  kZ med {st['kZ_med']:.3f} ({100*(st['kZ_med']/base['kZ_med']-1):+.1f}%)"
                f"  p90 {st['kZ_p90']:.3f} ({100*(st['kZ_p90']/base['kZ_p90']-1):+.1f}%)  |z|/s med {st['xz_med']:.3f}"
                f"  P1 none {st['P1_none']:.4f} ({100*(st['P1_none']/base['P1_none']-1):+.1f}%)"
                f"  excess cd {exc:.4f} ({100*(exc/exc0-1):+.1f}%)  excess vr {excv:.4f} ({100*(excv/exc0v-1):+.1f}%)")
    # own-distance variant (each star its own noisy distance), no cut and n=3 cut
    for sig in P.SIGS:
        rng = np.random.default_rng(int(11000 + d * 100 + sig * 1000))
        e1 = rng.normal(scale=sig, size=N); e2 = rng.normal(scale=sig, size=N)
        p1m = o['plx1'] + e1; p2m = o['plx2'] + e2
        allm = np.ones(N, bool)
        uo = P.own_distance_u(o, allm, p1m, p2m)
        cut = np.abs(p2m - p1m) < 3 * sig * math.sqrt(2)
        uoc = P.own_distance_u(o, cut, p1m, p2m)
        uov = P.own_distance_u(o, allm, p1m, p2m, sub_vr=True)
        say(f"own-distance+exact Vr sig={sig}: P(u>1) {np.mean(uov>1):.4f} (excess {np.mean(uov>1)-base['P1_none']:+.4f}; common-distance+Vr excess {exc0v:+.4f}), u med {np.median(uov):.3f}")
        say(f"own-distance sig={sig}: P(u>1) {np.mean(uo>1):.4f} (excess {np.mean(uo>1)-base['P1_none']:+.4f}), u med {np.median(uo):.3f};"
            f" with n=3 cut P(u>1) {np.mean(uoc>1):.4f} (excess vs cut-none {np.mean(uoc>1)-np.mean(o['u_none'][cut]>1):+.4f})")
        rows.append(dict(d=d, sig=sig, n='own', keep=1.0, P1_cd=float(np.mean(uo > 1)), P1_vr=float(np.mean(uov > 1)), P1_none=base['P1_none']))

with open(os.path.join(outdir, 'sweep.csv'), 'w', newline='', encoding='utf-8') as f:
    keys = sorted({k for r in rows for k in r})
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
say('\ndone')
