"""Independent recheck of the machine-readable numbers in record pipe-experiment-peaks.

Standard library only. Usage: python -I recheck.py DATA_DIR
DATA_DIR holds the six Rome stat_new profiles, the six specth_Retau*_yp15 files,
and the unpacked Superpipe ('spr/') and Hi-Reff ('hi/') archives.
Written independently by Ephemeral6 with Claude Opus 5.5; no code from the record is used.
"""
import glob
import json
import math
import os
import sys

RE = {'B': 495.6, 'C': 1132.2, 'D': 1972.0, 'E': 3026.8, 'F': 6006.4, 'G': 12054.5}
FILE = {'B': 500, 'C': 1140, 'D': 2000, 'E': 3000, 'F': 6000, 'G': 12000}
LO, HI = 5.0, 40.0


def rome(d, k, col=3):
    xs, vs = [], []
    with open(os.path.join(d, f'Pipe_profiles_Retau{FILE[k]}.dat')) as f:
        for line in f:
            s = line.split()
            if not s or line.lstrip().startswith('%'):
                continue
            try:
                xs.append(float(s[0])); vs.append(float(s[col]))
            except ValueError:
                pass
    return xs, vs


def discrete_peak(xs, vs, lo=LO, hi=HI):
    idx = [i for i, x in enumerate(xs) if lo <= x <= hi]
    i = max(idx, key=lambda j: vs[j])
    return i, xs[i], vs[i], len(idx), (i - 1 in idx and i + 1 in idx)


def vertex(x0, x1, x2, y0, y1, y2):
    # Lagrange parabola through three points, maximum value and location
    d01 = (y1 - y0) / (x1 - x0)
    d12 = (y2 - y1) / (x2 - x1)
    a = (d12 - d01) / (x2 - x0)
    b = d01 - a * (x0 + x1)
    c = y0 - a * x0 * x0 - b * x0
    xv = -b / (2 * a)
    return xv, c - b * b / (4 * a)


def three_point(xs, vs):
    i, _, _, _, _ = discrete_peak(xs, vs)
    return vertex(xs[i - 1], xs[i], xs[i + 1], vs[i - 1], vs[i], vs[i + 1])


def lsq(f, rs, ps):
    # P = alpha + beta * f(r), equal weights
    xs = [f(r) for r in rs]
    n = len(xs)
    mx, my = sum(xs) / n, sum(ps) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ps))
    beta = sxy / sxx
    return my - beta * mx, beta


LN = math.log
Q = lambda r: r ** -0.25


def fits(rs, ps):
    a, b = lsq(LN, rs, ps)
    c, md = lsq(Q, rs, ps)  # P = c + md * r^-1/4, d = -md
    L = lambda r: a + b * LN(r)
    B = lambda r: c + md * Q(r)
    return (a, b, c, -md), L, B


def main(d):
    out = {}
    # ---------- positive controls ----------
    px = [10, 12, 14, 16, 18]
    pv = [9.0 - 0.01 * (x - 15.3) ** 2 for x in px]
    xv, yv = three_point(px, pv)
    out['ctrl_vertex'] = [xv, yv]
    assert abs(xv - 15.3) < 1e-9 and abs(yv - 9.0) < 1e-9
    rs = list(RE.values())
    genL = [3.5 + 0.63 * LN(r) for r in rs]
    genB = [11.0 - 17.3 * Q(r) for r in rs]
    cL, _, BL = fits(rs, genL)
    cB, LB, _ = fits(rs, genB)
    assert abs(cL[0] - 3.5) < 1e-9 and abs(cL[1] - 0.63) < 1e-9
    assert abs(cB[2] - 11.0) < 1e-9 and abs(cB[3] - 17.3) < 1e-9
    out['ctrl_cross_resid'] = [max(abs(BL(r) - p) for r, p in zip(rs, genL)),
                               max(abs(LB(r) - p) for r, p in zip(rs, genB))]

    # ---------- 1. Rome peaks ----------
    peaks = {}
    for k in RE:
        xs, vs = rome(d, k)
        i, xg, vg, n, ok = discrete_peak(xs, vs)
        xv, yv = three_point(xs, vs)
        peaks[k] = yv
        out.setdefault('rome', {})[k] = dict(grid=[xg, vg], n=n, bracketed=ok, vertex=[xv, yv])
    rec = dict(B=7.4234, C=7.9728, D=8.3867, E=8.6997, F=9.0920, G=9.4040)
    out['rome_maxdiff_vs_record'] = max(abs(peaks[k] - rec[k]) for k in rec)

    # ---------- 2. fits, gaps ----------
    sets = {'BG': 'BCDEFG', 'BF': 'BCDEF', 'BE': 'BCDE'}
    F = {}
    for name, ks in sets.items():
        coef, L, B = fits([RE[k] for k in ks], [peaks[k] for k in ks])
        F[name] = (L, B)
        out.setdefault('fits', {})[name] = dict(
            coef=coef,
            gap={str(r): abs(L(r) - B(r)) for r in (20750, 22892, 37558, 44700)},
            at20750=[L(20750), B(20750)])
    L, B = F['BE']
    out['BE_control'] = dict(log=[abs(L(RE[k]) - peaks[k]) for k in 'FG'],
                             pow=[abs(B(RE[k]) - peaks[k]) for k in 'FG'])
    # Hi-Reff 20750 grey-point weights: kept 9.992, three-probe mean 9.350 (record's figure reads)
    keep, mean3 = 9.992, 9.350
    grey = (3 * mean3 - keep) / 2
    flips = {}
    for name, (L, B) in F.items():
        mid = (L(20750) + B(20750)) / 2
        flips[name] = (keep - mid) / (keep - grey)
    out['hireff_flip_t'] = flips
    w = 6 / 8 * keep + 2 / 8 * grey
    out['hireff_668'] = dict(mean=w, closer={n: ('log' if abs(w - L(20750)) < abs(w - B(20750)) else 'pow')
                                             for n, (L, B) in F.items()})

    # ---------- 3. Superpipe ----------
    sp = []
    for i in range(1, 10):
        prop = {}
        with open(glob.glob(os.path.join(d, 'spr', '*', f'Properties__Case{i}.txt'))[0]) as f:
            for line in f:
                s = line.rsplit(None, 1)
                if len(s) == 2:
                    prop[s[0].strip()] = s[1]
        ut = float(prop['Friction velocity [m/s]']); nu = float(prop['Kinematic viscosity [m^2/s]'])
        R = float(prop['Pipe radius [mm]']) / 1000; ell = float(prop['Sensor length [um]']) * 1e-6
        xs, vs = [], []
        with open(glob.glob(os.path.join(d, 'spr', '*', f'Statistics_Case{i}.txt'))[0]) as f:
            for line in f:
                s = line.split()
                if len(s) == 5 and s[0].isdigit():
                    xs.append(float(s[2])); vs.append(float(s[4]))
        row = dict(case=i, r_head=float(prop['Friction Reynolds number']), r_calc=ut * R / nu,
                   lplus=ut * ell / nu, first=xs[0], nwin=sum(LO <= x <= HI for x in xs), rows=len(xs),
                   kplus=float(prop['Roughnes rms [um]']) * 1e-6 * ut / nu)
        if row['nwin']:
            j, xg, vg, n, ok = discrete_peak(xs, vs)
            row.update(peak=[vg, xg], bracketed=ok)
        sp.append(row)
    out['superpipe'] = sp

    # ---------- 4. Hi-Reff ----------
    def hi(folder, Dmm):
        res = {}
        for p in sorted(glob.glob(os.path.join(d, 'hi', folder, 'Ret*.txt'))):
            with open(p) as f:
                lines = [l.split() for l in f.read().splitlines()]
            ut, nu, rh = map(float, lines[1][:3])
            data = [list(map(float, l)) for l in lines[3:] if l]
            xs = [r[0] for r in data]; vs = [r[-1] for r in data]
            j, xg, vg, n, ok = discrete_peak(xs, vs)
            res[rh] = dict(file=os.path.basename(p), r_calc=ut * Dmm / 2000 / nu, peak=[vg, xg], nwin=n,
                           bracketed=ok, rows=len(data),
                           win=[(r[0], r[-1]) for r in data if LO <= r[0] <= HI])
        return res
    h22 = hi('Streamwise component 2022', 100.0)
    h23 = hi('Streamwise component 2023', 100.78)
    k22, k23 = sorted(h22), sorted(h23)
    pairs = same_peak = 0
    for a, b in zip(k22, k23):
        A, Bw = h22[a], h23[b]
        pairs += len(set(A['win']) & set(Bw['win']))
        same_peak += A['peak'][0] == Bw['peak'][0]
    a, b = h22[2952.0]['win'], h23[2959.0]['win']
    out['hireff'] = dict(
        y2022={str(k): {kk: v for kk, v in h22[k].items() if kk != 'win'} for k in k22},
        y2023={str(k): {kk: v for kk, v in h23[k].items() if kk != 'win'} for k in k23},
        nwin=[sum(h22[k]['nwin'] for k in k22), sum(h23[k]['nwin'] for k in k23)],
        rows=[sum(h22[k]['rows'] for k in k22), sum(h23[k]['rows'] for k in k23)],
        equal_pairs=pairs, same_peak=same_peak,
        r2952_same_var=len(set(v for _, v in a) & set(v for _, v in b)),
        r2952_same_pair=len(set(a) & set(b)))

    # negative control (d): change last digit of one 2023 window value
    b2 = dict(h23[8837.0]); w2 = list(b2['win']); x0, v0 = w2[3]; w2[3] = (x0, round(v0 + 0.001, 3))
    out['neg_d_pairs_8610'] = [len(set(h22[8610.0]['win']) & set(h23[8837.0]['win'])),
                               len(set(h22[8610.0]['win']) & set(w2))]

    # ---------- 5. printed arithmetic ----------
    cic = [(6699, 250), (6510, 500), (14768, 250), (14458, 500), (14369, 1000), (22892, 250),
           (22220, 1000), (23049, 1100), (30969, 250), (31086, 1100), (37558, 250)]
    out['ciclope_lplus'] = [[r, l, r * l / 450000] for r, l in cic]
    out['laufer'] = dict(r=[(50000 / 2) * math.sqrt(0.014260 / 8), (500000 / 2) * math.sqrt(0.009944 / 8)],
                         var=[2.618 ** 2, 2.646 ** 2])
    out['bellani'] = dict(turnovers=10.5 * 50 / 0.45, rel_sd=math.sqrt(2 / 1166))
    out['eq44_misprint'] = (15 + math.log(2)) / 16
    f = lambda x: (15 + math.log(2)) / math.log(math.exp(15) + math.exp(x))
    A = lambda l: 6.13 * math.tanh(0.056 * l) * math.tanh(0.0086 * l + 0.0126)
    out['smits_peak_approx'] = {str(r): [vm, vm * (1 + A(l) * f(x) / vm), vc] for r, l, vm, x, vc in [
        (6699, 3.72, 9.047, 14.90, 9.103), (22892, 12.72, 9.361, 14.63, 9.821),
        (37558, 20.87, 9.095, 15.00, 10.052), (23049, 56.34, 7.576, 18.64, 10.353),
        (31086, 75.99, 6.669, 14.57, 10.279)]}

    # ---------- 6. single-height spectra, azimuthal box filter ----------
    sinc = lambda z: 1.0 if z == 0 else math.sin(math.pi * z) / (math.pi * z)
    spec = {}
    for k in RE:
        rows = []
        with open(os.path.join(d, f'specth_Retau{FILE[k]}_yp15.dat')) as fh:
            for line in fh:
                if line.startswith('#') or not line.strip():
                    continue
                s = line.split(); rows.append((float(s[0]), float(s[4])))
        rs_ = rows[0][0] / (2 * math.pi)
        tot = sum(e / (i + 1) for i, (_, e) in enumerate(rows))
        D21 = sum(e / (i + 1) * (1 - sinc((i + 1) * 21 / (2 * math.pi * (rs_ - 15))) ** 2)
                  for i, (_, e) in enumerate(rows))
        xs, vs = rome(d, k)
        j = next(i for i, x in enumerate(xs) if x >= 15)
        # quadratic interpolation through j-1, j, j+1 to y+=15
        x0, x1, x2 = xs[j - 1:j + 2]; y0, y1, y2 = vs[j - 1:j + 2]
        v15 = (y0 * (15 - x1) * (15 - x2) / ((x0 - x1) * (x0 - x2)) + y1 * (15 - x0) * (15 - x2) / ((x1 - x0) * (x1 - x2))
               + y2 * (15 - x0) * (15 - x1) / ((x2 - x0) * (x2 - x1)))
        spec[k] = dict(sumEn=tot, V15=v15, V15_minus_sum=v15 - tot, D_15_21=D21, D0=sum(
            e / (i + 1) * (1 - sinc((i + 1) * 0 / (2 * math.pi * (rs_ - 15))) ** 2) for i, (_, e) in enumerate(rows)))
    out['spectra_yp15'] = spec

    # ---------- negative controls (a)(b)(c)(e) ----------
    s5 = sp[4]
    out['neg_a_diameter_r'] = 2 * s5['r_calc']
    xs, vs = [r for r in rome(d, 'G')]
    out['neg_b_rms_peak_G'] = three_point(xs, [math.sqrt(v) for v in vs])[1]
    xs3, vs3 = rome(d, 'G', col=2)
    out['neg_c_col3_peak_G'] = discrete_peak(xs3, vs3)[2]
    coef_e, L_e, B_e = fits([2 * RE[k] for k in 'BCDEFG'], [peaks[k] for k in 'BCDEFG'])
    out['neg_e_coef_ln2r'] = coef_e
    out['neg_e_gap22892'] = abs(L_e(2 * 22892) - B_e(2 * 22892))
    return out


if __name__ == '__main__':
    res = main(sys.argv[1])
    print(json.dumps(res, indent=1, ensure_ascii=False))
