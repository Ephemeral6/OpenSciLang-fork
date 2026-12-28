"""Independent check: flowprop_2025.dat rows vs profile files (Rome pipe DNS database).
Usage: python -I check.py DATA_DIR
DATA_DIR holds README.txt, stat_new/, stat_2025/ (flat), tke_2024/, stat/ as downloaded."""
import sys, os, re
import numpy as np
from scipy.interpolate import CubicSpline

D = sys.argv[1]
ROWS = ['B', 'C', 'C-FY', 'C-L', 'C-LL', 'D', 'E', 'F', 'G']
PROF = {'B': 'stat_new/Pipe_profiles_Retau500.dat', 'C': 'stat_new/Pipe_profiles_Retau1140.dat',
        'C-FY': 'stat_2025/Pipe_profile_Retau1140_FY.dat', 'C-L': 'stat_2025/Pipe_profile_Retau1140_L.dat',
        'C-LL': 'stat_2025/Pipe_profile_Retau1140_LL.dat', 'D': 'stat_new/Pipe_profiles_Retau2000.dat',
        'E': 'stat_new/Pipe_profiles_Retau3000.dat', 'F': 'stat_new/Pipe_profiles_Retau6000.dat',
        'G': 'stat_new/Pipe_profiles_Retau12000.dat'}
OLD = {'B': 'stat/Pipe_profiles_Retau500.dat', 'C': 'stat/Pipe_profiles_Retau1140.dat',
       'D': 'stat/Pipe_profiles_Retau2000.dat', 'E': 'stat/Pipe_profiles_Retau3000.dat',
       'F': 'stat/Pipe_profiles_Retau6000.dat'}
TKE = {'B': 'tke_2024/pipe_tke_budget_Retau500.dat', 'C': 'tke_2024/pipe_tke_budget_Retau1140.dat',
       'D': 'tke_2024/pipe_tke_budget_Retau2000.dat', 'E': 'tke_2024/pipe_tke_budget_Retau3000.dat',
       'F': 'tke_2024/pipe_tke_budget_Retau6000.dat', 'G': 'tke_2024/pipe_tke_budget_Retau12000.dat'}


def numeric(path):
    out = []
    for ln in open(os.path.join(D, path), encoding='utf-8', errors='replace'):
        t = ln.split()
        if not t:
            continue
        try:
            out.append([float(x) for x in t])
        except ValueError:
            pass
    return np.array(out)


def flowprop():
    rows = []
    for ln in open(os.path.join(D, 'stat_2025/flowprop_2025.dat'), encoding='utf-8'):
        if ln.startswith('#') or not ln.strip():
            continue
        rows.append([np.nan if x == '-' else float(x) for x in ln.split()])
    a = np.array(rows)
    assert a.shape == (9, 36), a.shape
    return a


def para3(x, f, i):
    """Vertex of the parabola through (x[i-1..i+1], f[i-1..i+1])."""
    c = np.polyfit(x[i - 1:i + 2], f[i - 1:i + 2], 2)
    xv = -c[1] / (2 * c[0])
    return np.polyval(c, xv), xv


def peak3(y, q, lo=None, hi=None, absval=False):
    m = np.ones_like(y, bool)
    if lo is not None:
        m &= y >= lo
    if hi is not None:
        m &= y <= hi
    idx = np.where(m)[0]
    qq = np.abs(q) if absval else q
    i = idx[np.argmax(qq[idx])]
    return para3(y, qq, i)


def wallquad(y, q):
    """Value at y=0 of the quadratic through the first three points."""
    return np.polyval(np.polyfit(y[:3], q[:3], 2), 0.0)


def d2_variants(y, q):
    y1, y2, q1, q2 = y[0], y[1], q[0], q[1]
    # q = a y^2 + b y through (0,0),(y1,q1),(y2,q2)
    A = np.array([[y1 ** 2, y1], [y2 ** 2, y2]])
    a, b = np.linalg.solve(A, [q1, q2])
    c3 = np.polyfit(y[:3], q[:3], 2)
    return {'a(0,1,2)': a, '2a(0,1,2)': 2 * a, 'q1/y1^2': q1 / y1 ** 2, '2q1/y1^2': 2 * q1 / y1 ** 2,
            'a(1,2,3)': c3[0], '2a(1,2,3)': 2 * c3[0]}


def header_retau(path):
    txt = open(os.path.join(D, path), encoding='utf-8', errors='replace').read()
    m = re.search(r'Friction Reynolds number\s*=\s*([0-9.]+)', txt) or re.search(r'Re_tau = u_tau R/nu = ([0-9.]+)', txt)
    return float(m.group(1)) if m else np.nan


fp = flowprop()
P = {k: numeric(v) for k, v in PROF.items()}
np.set_printoptions(linewidth=200)

print('=== Part A: summary-table columns vs 3-point parabola on profile (same rule as README) ===')
cols = [('6 uz pk', 6, 3, (5, 40)), ('7 y+ uz', 7, 3, (5, 40)), ('22 ur pk', 22, 4, None), ('24 ut pk', 24, 5, None),
        ('26 uzur pk', 26, 6, None), ('31 p pk', 31, 7, None)]
print('%-5s %-9s %-10s' % ('row', 'Re_tab', 'Re_hdr'), ' '.join('%-26s' % c[0] for c in cols))
res = {}
for r, k in enumerate(ROWS):
    a = P[k]; y = a[:, 0]
    line = []
    for name, tc, pc, win in cols:
        lo, hi = win if win else (None, None)
        v, yv = peak3(y, a[:, pc], lo, hi)
        mine = yv if name.startswith('7') else v
        tab = fp[r, tc - 1]
        res[(k, tc)] = (tab, mine)
        line.append('%11.6f %+.2e' % (mine, tab - mine))
    print('%-5s %-9.2f %-10.2f' % (k, fp[r, 1], header_retau(PROF[k])), '  '.join(line))

print('\n--- y+ of other peaks (cols 23,25,27,32): table - mine')
for r, k in enumerate(ROWS):
    a = P[k]; y = a[:, 0]
    out = []
    for tc, pc in [(23, 4), (25, 5), (27, 6), (32, 7)]:
        v, yv = peak3(y, a[:, pc])
        out.append('%+.2e' % (fp[r, tc - 1] - yv))
    print('%-5s' % k, ' '.join(out))

print('\n--- wall quantities: col 30 (p wall) vs quadratic extrapolation; col 12 vs d2 variants')
for r, k in enumerate(ROWS):
    a = P[k]; y = a[:, 0]
    pw = wallquad(y, a[:, 7])
    dv = d2_variants(y, a[:, 3])
    s = ' '.join('%s:%+.2e' % (n, fp[r, 11] - v) for n, v in dv.items())
    print('%-5s col30-mine %+.3e  col12=%.8f  %s' % (k, fp[r, 29] - pw, fp[r, 11], s))

print('\n--- col 13 (wall d2 of u_i u_i) vs variants on uz+ur+ut')
for r, k in enumerate(ROWS):
    a = P[k]; y = a[:, 0]
    q = a[:, 3] + a[:, 4] + a[:, 5]
    dv = d2_variants(y, q)
    print('%-5s col13=%.8f ' % (k, fp[r, 12]), ' '.join('%s:%+.2e' % (n, fp[r, 12] - v) for n, v in dv.items()))

print('\n=== Part B: single-u_tau renormalisation test (rows C, F; all rows shown) ===')
print('ratio table/profile: velocity-variance peaks (cols 6,22,24,26) and sqrt for pressure (31, 30)')
print('a pure u_tau change by factor s would give the same ratio 1/s^2 in all six entries')
for r, k in enumerate(ROWS):
    a = P[k]; y = a[:, 0]
    rr = []
    for tc in (6, 22, 24, 26, 31):
        tab, mine = res[(k, tc)]
        rr.append(np.sqrt(tab / mine) if tc == 31 else tab / mine)
    pw = wallquad(y, a[:, 7]); rr.append(np.sqrt(fp[r, 29] / pw))
    ReH = header_retau(PROF[k])
    print('%-5s ' % k + ' '.join('%.7f' % x for x in rr) + '   (Re_hdr/Re_tab)^2=%.7f' % ((ReH / fp[r, 1]) ** 2))

print('\n=== Part C: peak-extraction variants, uz in 5<=y+<=40: table col6 - variant ===')


def variants(y, q):
    m = (y >= 5) & (y <= 40)
    idx = np.where(m)[0]; i = idx[np.argmax(q[idx])]
    out = {'gridmax': q[i], '3pt-lin': para3(y, q, i)[0]}
    ly = np.log(y)
    out['3pt-lny'] = para3(ly, q, i)[0]
    out['3pt-index'] = para3(np.arange(len(y), dtype=float), q, i)[0]
    for npt, deg in [(5, 2), (5, 4), (7, 2)]:
        h = npt // 2
        c = np.polyfit(y[i - h:i + h + 1], q[i - h:i + h + 1], deg)
        xs = np.linspace(y[i - h], y[i + h], 20001)
        out['%dpt-deg%d' % (npt, deg)] = np.polyval(c, xs).max()
    cs = CubicSpline(y, q)
    xs = np.linspace(y[i - 1], y[i + 1], 20001)
    out['cubic-spline'] = cs(xs).max()
    cs2 = CubicSpline(y[1:], q[1:])
    out['spline-no-1st'] = cs2(xs).max()
    return out


names = None
for r, k in enumerate(ROWS):
    a = P[k]
    v = variants(a[:, 0], a[:, 3])
    if names is None:
        names = list(v); print('%-5s ' % 'row' + ' '.join('%-13s' % n for n in names))
    print('%-5s ' % k + ' '.join('%+.3e    ' % (fp[r, 5] - v[n]) for n in names))

print('\n=== Part D: other public profile sets ===')
print('2021 stat/ profiles, 3-point peak of uz in 5..40, vs table col6 of the same-name case')
for k, f in OLD.items():
    a = numeric(f); v, yv = peak3(a[:, 0], a[:, 3], 5, 40)
    r = ROWS.index(k)
    print('%-3s Re_hdr=%.2f  peak=%.6f y+=%.4f   table=%.6f  diff=%+.3e   (stat_new peak %.6f)' %
          (k, header_retau(f), v, yv, fp[r, 5], fp[r, 5] - v, res[(k, 6)][1]))
print('also check whether any 2021 or stat_2025 or stat_new profile peak equals table C or F col6 within 1e-6:')
allp = {}
for k, f in list(PROF.items()) + [('old-' + k, f) for k, f in OLD.items()] + [('old-A', 'stat/Pipe_profiles_Retau180.dat')]:
    a = numeric(f); allp[k] = peak3(a[:, 0], a[:, 3], 5, 40)[0]
for k in ('C', 'F'):
    t = fp[ROWS.index(k), 5]
    best = min(allp, key=lambda z: abs(allp[z] - t))
    print('  table %s=%.6f  closest profile peak: %s %.6f (diff %+.2e)' % (k, t, best, allp[best], t - allp[best]))

print('\nTKE budget k+ vs profile k+ = (uz+ur+ut)/2, and Re_tau ratio implied by y+ grids')
for k, f in TKE.items():
    t = numeric(f); a = P[k]
    y_t, k_t = t[:, 0], t[:, 5]
    y_p, k_p = a[:, 0], 0.5 * (a[:, 3] + a[:, 4] + a[:, 5])
    # TKE omits the wall cell: profile rows 1.. should align with budget rows 0..
    n = min(len(y_t), len(y_p) - 1)
    ratio_y = np.median(y_t[:n] / y_p[1:n + 1])
    kp_t, ykt = peak3(y_t, k_t, 5, 40)
    kp_p, ykp = peak3(y_p, k_p, 5, 40)
    print('%-2s hdr Re=%.1f  y-grid ratio=%.7f -> Re=%.2f | k+ peak budget=%.6f profile=%.6f diff=%+.2e | max|dk| rows=%.2e' %
          (k, header_retau(f), ratio_y, ratio_y * header_retau(PROF[k]), kp_t, kp_p, kp_t - kp_p,
           np.max(np.abs(k_t[:n] - k_p[1:n + 1]))))

print('\nIf C/F table differ from profile by a pure Re_tau (u_tau) change, implied s=sqrt(profile/table) for col6:')
for k in ('C', 'F'):
    tab, mine = res[(k, 6)]
    s = np.sqrt(mine / tab)
    print('  %s: s=%.7f -> Re_tau would be %.2f (header %.2f, table %.2f)' % (k, s, header_retau(PROF[k]) * s,
                                                                         header_retau(PROF[k]), fp[ROWS.index(k), 1]))

print('\n=== Part E: positive control (renormalise C-L profile by s=1.0003 and rerun ratio test) ===')
a = P['C-L'].copy(); s = 1.0003
b = a.copy(); b[:, 0] *= s; b[:, 3:7] /= s ** 2; b[:, 7] /= s ** 4
r = ROWS.index('C-L')
rr = []
for tc, pc in [(6, 3), (22, 4), (24, 5), (26, 6), (31, 7)]:
    lo, hi = ((5, 40) if tc == 6 else (None, None))
    v = peak3(b[:, 0], b[:, pc], lo, hi)[0]
    rr.append(np.sqrt(fp[r, tc - 1] / v) if tc == 31 else fp[r, tc - 1] / v)
rr.append(np.sqrt(fp[r, 29] / wallquad(b[:, 0], b[:, 7])))
print('C-L renormalised: ' + ' '.join('%.7f' % x for x in rr) + '  expected s^2=%.7f for all' % s ** 2)

print('\n=== Part F: TKE budget files vs table cols 8-11 (production / dissipation peaks), 3-point rule ===')
for k, f in TKE.items():
    t = numeric(f); r = ROWS.index(k)
    pv, py = peak3(t[:, 0], t[:, 1])
    ev, ey = peak3(t[:, 0], t[:, 2], 3, None)
    print('%-2s col8-mine %+.3e col9-mine %+.3e | col10-mine %+.3e col11-mine %+.3e' %
          (k, fp[r, 7] - pv, fp[r, 8] - py, fp[r, 9] - ev, fp[r, 10] - ey))

print('\n=== Part G: TKE k+ vs profile k+, relative difference (rows aligned: budget row i = profile row i+1) ===')
for k in ('B', 'C', 'G'):
    t = numeric(TKE[k]); a = P[k]; n = min(len(t), len(a) - 1)
    kp = 0.5 * (a[1:n + 1, 3] + a[1:n + 1, 4] + a[1:n + 1, 5]); kt = t[:n, 5]; y = t[:n, 0]
    d = kt - kp; rel = d / kp
    print('%-2s max|dk|=%.2e  max|rel|=%.2e  median rel=%+.2e' % (k, np.abs(d).max(), np.abs(rel).max(), np.median(rel)))
