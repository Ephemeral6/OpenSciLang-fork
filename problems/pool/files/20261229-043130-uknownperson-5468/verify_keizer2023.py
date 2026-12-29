"""Independent pure-stdlib verification for legacy-dc649a39965f (Keizer et al., 2023 Ocean Sci.).

Inspects pinned GitHub v1.1 (commit 33a93bce6cdfe54791f6c77a6e1b5cedd377ddce) notebooks and
Netherlands CSVs strictly read-only — zero execution of author code.
"""
import csv
import json
import math
import os
import statistics
import sys


def ols_slope(xs, ys):
    mx = statistics.mean(xs)
    my = statistics.mean(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    return num / den


def pearson_r(xs, ys):
    mx = statistics.mean(xs)
    my = statistics.mean(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    dx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    dy = math.sqrt(sum((y - my) ** 2 for y in ys))
    return num / (dx * dy)


def polyfit_cubic(xs, ys):
    """Exact 4x4 normal-equations cubic fit via Gaussian elimination (no numpy)."""
    mx = statistics.mean(xs)
    zs = [x - mx for x in xs]
    n = 4
    A = [[sum(z ** (i + j) for z in zs) for j in range(n)] for i in range(n)]
    b = [sum(y * (z ** i) for z, y in zip(zs, ys)) for i in range(n)]
    # Gauss-Jordan
    for i in range(n):
        piv = max(range(i, n), key=lambda r: abs(A[r][i]))
        A[i], A[piv] = A[piv], A[i]
        b[i], b[piv] = b[piv], b[i]
        f = A[i][i]
        A[i] = [v / f for v in A[i]]
        b[i] /= f
        for r in range(n):
            if r != i:
                g = A[r][i]
                A[r] = [A[r][c] - g * A[i][c] for c in range(n)]
                b[r] -= g * b[i]
    return mx, b  # y = sum b[i] * (x - mx)^i


def main():
    base = sys.argv[1]

    print('=== 1. NOTEBOOK CODE & DEFECT CHECK (READ-ONLY) ===')
    for fn, keys in [
        ('tables_and_numbers.ipynb', ['[93:-1]', '1953', '1900', 'quantile', 'mean()', '0.05', '0.95', '1890']),
        ('figures_MV.ipynb', ['wind_pd', 'amon.us.long.data', 'header=None', 'df.columns']),
        ('gam_model.ipynb', ['rates[i]=rate', 'rates[i] = rate', 'rates[i] +', '+ rates[i]']),
        ('obtain_pressure_gradient.ipynb', ['polyfit(', 'deg=3', ', 3)']),
    ]:
        nb = json.load(open(os.path.join(base, fn), encoding='utf-8'))
        print(f'  [{fn}]')
        hits = 0
        for i, c in enumerate(nb['cells']):
            src = ''.join(c.get('source', []))
            for line in src.splitlines():
                if any(k in line for k in keys) and hits < 14:
                    print(f'    Cell {i}: {line.strip()[:160]}')
                    hits += 1

    print('\n=== 2. WIND-TREND UNIT BUG (Sect. 4.2, WindInfluence.csv) ===')
    with open(os.path.join(base, 'WindInfluence.csv'), encoding='utf-8') as f:
        rows = list(csv.DictReader(f))
    print(f'  WindInfluence.csv rows={len(rows)}, cols={list(rows[0].keys())}')
    years = [int(float(r['time'])) for r in rows]
    w_raw = [float(r['NearestPointAverage2']) for r in rows]
    pd_raw = [float(r['PressureDifference']) for r in rows]
    w_tr = [float(r['NearestPointAverage2_trend']) for r in rows]
    pd_tr = [float(r['PressureDifference_trend']) for r in rows]
    w_dt = [float(r['NearestPointAverage2_dt']) for r in rows]
    pd_dt = [float(r['PressureDifference_dt']) for r in rows]
    print(f'  Year span: {years[0]}-{years[-1]}')

    # Mean-center the archived cubic height trajectories (in cm) over 1836-2022
    w_cub_c = [v - statistics.mean(w_tr) for v in w_tr]
    pd_cub_c = [v - statistics.mean(pd_tr) for v in pd_tr]

    for lbl, y0, y1 in [('1900-2011', 1900, 2011), ('1953-2003', 1953, 2003), ('1929-2022', 1929, 2022)]:
        idx = [i for i, y in enumerate(years) if y0 <= y <= y1]
        ys_w_c = [w_cub_c[i] for i in idx]
        ys_p_c = [pd_cub_c[i] for i in idx]
        xs = [years[i] for i in idx]
        # True OLS slope in mm/yr (cm -> mm is *10)
        sw_cub = ols_slope(xs, [v * 10.0 for v in ys_w_c])
        sp_cub = ols_slope(xs, [v * 10.0 for v in ys_p_c])
        sw_raw = ols_slope(xs, [w_raw[i] * 10.0 for i in idx])
        sp_raw = ols_slope(xs, [pd_raw[i] * 10.0 for i in idx])
        print(f'  {lbl}: buggy mean(cm) W={statistics.mean(ys_w_c):+.4f} Pd={statistics.mean(ys_p_c):+.4f} | '
              f'cubic OLS (mm/yr) W={sw_cub:.4f} Pd={sp_cub:.4f} | '
              f'raw OLS (mm/yr) W={sw_raw:.4f} Pd={sp_raw:.4f}')
    # Off-by-one [mid:-1] slice dropping 2022 for TrNtPd 1929-2022
    idx_drop = [i for i, y in enumerate(years) if 1929 <= y <= 2021]
    sp_drop = ols_slope([years[i] for i in idx_drop], [pd_cub_c[i] * 10.0 for i in idx_drop])
    print(f'  TrNtPd 1929-2021 (dropping 2022): {sp_drop:.4f} mm/yr (round {sp_drop:.2f})')

    print('\n=== 3. FIG. C2 W/Pd SWAP: PEARSON r WITH NAO & AMV ===')
    # Parse NAO (annual mean per year)
    nao = {}
    with open(os.path.join(base, 'nao.dat'), encoding='utf-8') as f:
        for line in f:
            ps = line.split()
            if len(ps) >= 13 and ps[0].isdigit():
                yr = int(ps[0])
                vals = [float(v) for v in ps[1:13] if float(v) > -90]
                if len(vals) == 12:
                    nao[yr] = statistics.mean(vals)
    # Parse AMV (amon.us.long.data)
    amv = {}
    with open(os.path.join(base, 'amon.us.long.data'), encoding='utf-8') as f:
        for line in f:
            ps = line.split()
            if len(ps) >= 13 and ps[0].isdigit() and len(ps[0]) == 4:
                yr = int(ps[0])
                vals = [float(v) for v in ps[1:13] if float(v) > -90]
                if len(vals) == 12:
                    amv[yr] = statistics.mean(vals)
    print(f'  NAO years: {min(nao)}-{max(nao)} (n={len(nao)}); AMV years: {min(amv)}-{max(amv)} (n={len(amv)})')
    w_by_y = dict(zip(years, w_dt))
    pd_by_y = dict(zip(years, pd_dt))
    common_nao = sorted(set(nao) & set(w_by_y))
    rw = pearson_r([w_by_y[y] for y in common_nao], [nao[y] for y in common_nao])
    rp = pearson_r([pd_by_y[y] for y in common_nao], [nao[y] for y in common_nao])
    print(f'  Detrended Pearson r vs NAO (n={len(common_nao)}): r(W, NAO)={rw:+.4f} (r^2={rw**2:.4f}) | r(Pd, NAO)={rp:+.4f} (r^2={rp**2:.4f})')

    print('\n=== 4. NODAL TIDE & LOCAL_FUNCTIONS CHECK ===')
    with open(os.path.join(base, 'NodalTide.csv'), encoding='utf-8') as f:
        nrows = list(csv.DictReader(f))
    print(f'  NodalTide.csv cols={list(nrows[0].keys())}')
    for c in nrows[0].keys():
        if c and 'year' not in c.lower():
            vals = [float(r[c]) for r in nrows if r[c] != '']
            amp = 0.5 * (max(vals) - min(vals))
            print(f'    {c:20s}: half-range amp={amp:.4f} (x100={amp*100:.4f})')

    print('  [local_functions.py]')
    for i, l in enumerate(open(os.path.join(base, 'local_functions.py'), encoding='utf-8').read().splitlines(), 1):
        print(f'    {i:2d}: {l}')


if __name__ == '__main__':
    main()
