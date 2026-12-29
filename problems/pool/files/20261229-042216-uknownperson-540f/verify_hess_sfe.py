"""Independent pure-stdlib verification for legacy-c250a0755591 (McCormick et al., 2026 HESS).

Strictly read-only inspection of pinned GitHub commit dce524d9cb134d86556758df1552a56a0801a8be,
Zenodo v1/v2 API JSONs, and HESS JATS XML — zero execution of author code.
"""
import json
import math
import os
import re
import sys


def main():
    base = sys.argv[1]

    print('=== 1. ZENODO v1 vs v2 METADATA ===')
    z1 = json.load(open(os.path.join(base, 'Z1.json'), encoding='utf-8'))
    z2 = json.load(open(os.path.join(base, 'Z2.json'), encoding='utf-8'))
    print('  Z1 (17903676): created=', z1.get('created'), 'pub=', z1.get('metadata', {}).get('publication_date'), 'n=', len(z1['files']))
    print('  Z2 (21049346): created=', z2.get('created'), 'pub=', z2.get('metadata', {}).get('publication_date'), 'n=', len(z2['files']))
    print('  Z2 desc snippet:', re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', z2.get('metadata', {}).get('description', '')))[:220])

    print('\n=== 2. READ-ONLY CODE LINES (commit dce524d9cb13) ===')
    def show(fn, ranges):
        lines = open(os.path.join(base, fn), encoding='utf-8').read().splitlines()
        for a, b in ranges:
            print(f'  [{fn}:{a}-{b}]')
            for i in range(max(1, a), min(len(lines), b) + 1):
                print(f'    {i:3d}: {lines[i-1]}')
    show('tc.py', [(138, 143), (319, 323)])
    show('sfe.py', [(36, 43), (52, 56)])
    show('era5land_process_LE.py', [(72, 76)])
    show('era5land_utils.py', [(88, 91), (101, 103)])

    print('\n=== 3. SAVED NOTEBOOK CELLS (READ-ONLY) ===')
    nb = json.load(open(os.path.join(base, 'fig_outline_for_github.ipynb'), encoding='utf-8'))
    cells = nb['cells']
    print(f'  Total notebook cells: {len(cells)}')
    for idx, cell in enumerate(cells):
        src = ''.join(cell.get('source', []))
        if any(k in src for k in (
            'sfe_corr_rank', 'sfe_rmse_rank', 'conus.buffer(-0.4)', '4*40',
            'lakes.head(4)', 'Best dataset by RMSE'
        )):
            print(f'  -- Cell {idx} ({cell.get("cell_type")}) --')
            for line in src.splitlines():
                if any(k in line for k in ('sfe_corr_rank', 'sfe_rmse_rank', 'buffer(-0.4)', '4*40', 'lakes.head', 'print(', 'labels=')):
                    print('    SRC:', line[:160])
            for out in cell.get('outputs', []):
                txt = ''.join(out.get('text', []))
                if txt and any(k in txt for k in ('sfe_corr_rank', 'sfe_rmse_rank', 'Best', '156', '111', '164', '115', 'UserWarning')):
                    for ol in txt.splitlines()[:14]:
                        if 'anaconda3' in ol or 'ipykernel_' in ol:
                            continue
                        print('    OUT:', ol[:160])

    print('\n=== 4. TABLE 1 ARITHMETIC & NaN-RANKING CHECK ===')
    t1_sig_top = [164, 17, 2537, 314]
    t1_rt_top = [115, 159, 33, 2725]
    t1_sig_bot_pr = [111, 1286, 1397, 238]
    t1_rt_bot_pr = [156, 2206, 646, 24]
    N = 3032
    assert sum(t1_sig_top) == N and sum(t1_rt_top) == N and sum(t1_sig_bot_pr) == N and sum(t1_rt_bot_pr) == N
    print(f'  All 4 Table 1 columns sum to N={N}')
    print(f'  Printed gap (Top SFE - Bot 1st): sigma_eps={t1_sig_top[0]-t1_sig_bot_pr[0]:+d}, R_T={t1_rt_top[0]-t1_rt_bot_pr[0]:+d}')
    print(f'  Unswapped gap:                   sigma_eps={t1_sig_top[0]-t1_rt_bot_pr[0]:+d}, R_T={t1_rt_top[0]-t1_sig_bot_pr[0]:+d}')
    print(f'  True SFE 1st+2nd share: sigma_eps={(156+2206)/N*100:.2f}%, R_T={(111+1286)/N*100:.2f}% (<50%!)')
    print(f'  True SFE 3rd+4th share: sigma_eps={(646+24)/N*100:.2f}%, R_T={(1397+238)/N*100:.2f}%')

    # NaN corruption mechanism proof
    vals = [float('nan'), 1.0, 2.0, 3.0]
    first_nan = next(i for i, v in enumerate(vals) if math.isnan(v))
    order = sorted(range(4), key=lambda i: (1 if math.isnan(vals[i]) else 0, 0.0 if math.isnan(vals[i]) else vals[i], i))
    print(f'  NaN demo [NaN, 1, 2, 3]: argmin=argmax={first_nan} (SFE Best AND Worst), argsort ranks={[order.index(i)+1 for i in range(4)]} (SFE=4th)')

    print('\n=== 5. tc.py:321 FORMULA & THERMODYNAMIC CHECKS ===')
    # Equal-variance triplet beta=(1,1.4,0.9), sig_eps=(0.3,0.5,0.25), var(theta)=1.0
    vt = 1.0
    b = (1.0, 1.4, 0.9)
    se = (0.30, 0.50, 0.25)
    q11, q22, q33 = b[0]**2 * vt + se[0]**2, b[1]**2 * vt + se[1]**2, b[2]**2 * vt + se[2]**2
    q12, q13, q23 = b[0] * b[1] * vt, b[0] * b[2] * vt, b[1] * b[2] * vt
    rt2_eq7 = math.sqrt((q12 * q23) / (q22 * q13))
    rt2_bug = math.sqrt((q12 * q23) / (q22 * q22))
    print(f'  tc.py:321 at beta=(1,1.4,0.9): Eq7 R_T2={rt2_eq7:.4f}, code R_T2={rt2_bug:.4f} ({100*(rt2_bug/rt2_eq7-1):+.2f}%)')

    # Latent heat ratios
    print(f'  lambda ratios: 2.5008/2.26={2.5008/2.26:.5f} ({100*(2.5008/2.26-1):+.2f}%), '
          f'2.45/2.26={2.45/2.26:.5f} ({100*(2.45/2.26-1):+.2f}%), '
          f'2.56/2.26={2.56/2.26:.5f} ({100*(2.56/2.26-1):+.2f}%)')

    # SFE domain probe at T=293.15 K, p=101325 Pa, Rn-G=135 W/m^2, lambda=2.45e6
    T, p, RnG, lam = 293.15, 101325.0, 135.0, 2.45e6
    Rv, cp = 461.5, 1004.0
    es = 610.94 * math.exp(17.625 * (T - 273.15) / (T - 273.15 + 243.04))
    qs = 0.622 * es / (p - 0.378 * es)
    qa = 0.50 * qs
    B_qa = Rv * cp * T * T / (lam * lam * qa)
    B_rh = Rv * cp * T * T / (lam * lam * 0.50)
    LE_qa = RnG / (1.0 + B_qa)
    LE_rh = RnG / (1.0 + B_rh)
    B_sat = Rv * cp * T * T / (lam * lam * qs)
    E_eq = RnG / (1.0 + B_sat)
    PET_pt = 1.26 * E_eq
    print(f'  SFE probe (20 C, RH=50%, Rn-G=135 W/m^2): B(q_a)={B_qa:.4f} (LE={LE_qa:.1f}), B(RH=0.5)={B_rh:.4f} (LE={LE_rh:.1f}, {100*LE_rh/RnG:.1f}% of Rn-G), '
          f'ratio={B_qa/B_rh:.1f}x, E_eq={E_eq:.1f}, PET_PT={PET_pt:.1f} W/m^2')
    # Spatial buffer 0.4 deg at 40 N
    km_ns = 0.4 * 111.32
    km_ew = 0.4 * 111.32 * math.cos(math.radians(40.0))
    print(f'  buffer(-0.4) in EPSG:4326 at 40 N: N-S={km_ns:.1f} km, E-W={km_ew:.1f} km (vs 4 km = {km_ew/4:.1f}-{km_ns/4:.1f}x)')
    print(f'  Coastal bin edge 4*40 = {4*40} km (labeled 80-120)')
    print(f'  T_max-T_mean=+7 K at 293.15 K: B factor = {(300.15/293.15)**2:.4f} ({100*((300.15/293.15)**2-1):+.2f}%)')
    print(f'  Fig. 7 vs Fig. 8 GLEAM-only count check: 2914 vs 2904 (diff=10); 46/47 = {46/47:.4f} ({100*(46/47-1):+.2f}%)')


if __name__ == '__main__':
    main()
