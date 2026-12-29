"""Independent pure-stdlib verification of turbulence-limit/20261226-084215-gavinnull-793e.
Reads Sapienza pipe DNS .dat files (paths mapped with '/' -> '__') from a supplied directory.
"""
import hashlib
import math
from pathlib import Path
import random
import sys

DATA = Path(sys.argv[1])

CASES = {
    "B":    (495.6,   192.9, 15.0,  768,   96,   768, "stat_new/Pipe_profiles_Retau500.dat"),
    "C":    (1132.2,   50.4, 15.0, 1792,  164,  1792, "stat_new/Pipe_profiles_Retau1140.dat"),
    "C-FY": (1132.2,   46.1, 15.0, 1792,  328,  1792, "stat_2025/Retau1140_FY/Pipe_profile_Retau1140_FY.dat"),
    "C-L":  (1132.3,   52.8, 30.0, 1792,  164,  3584, "stat_2025/Retau1140_L/Pipe_profile_Retau1140_L.dat"),
    "C-LL": (1131.0,   45.3, 45.0, 1792,  164,  5376, "stat_2025/Retau1140_LL/Pipe_profile_Retau1140_LL.dat"),
    "D":    (1972.0,   45.1, 15.0, 3072,  243,  3072, "stat_new/Pipe_profiles_Retau2000.dat"),
    "E":    (3026.8,   26.9, 15.0, 4608,  327,  4608, "stat_new/Pipe_profiles_Retau3000.dat"),
    "F":    (6006.4,   18.2, 15.0, 9216,  546,  9216, "stat_new/Pipe_profiles_Retau6000.dat"),
    "G":    (12054.5,  6.99, 15.0, 18432, 1024, 18432, "stat_new/Pipe_profiles_Retau12000.dat"),
}
OLD = {
    "B": (495.3,  87.4, "stat/Pipe_profiles_Retau500.dat"),
    "C": (1136.6, 25.9, "stat/Pipe_profiles_Retau1140.dat"),
    "D": (1976.0, 22.4, "stat/Pipe_profiles_Retau2000.dat"),
    "E": (3028.1, 16.6, "stat/Pipe_profiles_Retau3000.dat"),
    "F": (6019.4, 8.32, "stat/Pipe_profiles_Retau6000.dat"),
}

def load_table(rel):
    p = DATA / rel.replace("/", "__")
    rows = []
    for line in p.read_text(encoding="utf-8", errors="replace").splitlines():
        s = line.strip()
        if not s or s[0] in "%#":
            continue
        rows.append([float(x) for x in s.split()])
    return rows

def quad_peak(xs, ys, lo=5.0, hi=40.0):
    idxs = [i for i, x in enumerate(xs) if lo <= x <= hi]
    im = max(idxs, key=lambda i: ys[i])
    x1, x2, x3 = xs[im - 1], xs[im], xs[im + 1]
    y1, y2, y3 = ys[im - 1], ys[im], ys[im + 1]
    # Lagrange quadratic through 3 points -> vertex
    denom = (x1 - x2) * (x1 - x3) * (x2 - x3)
    a = (x3 * (y2 - y1) + x2 * (y1 - y3) + x1 * (y3 - y2)) / denom
    b = (x3**2 * (y1 - y2) + x2**2 * (y3 - y1) + x1**2 * (y2 - y3)) / denom
    c = (x2 * x3 * (x2 - x3) * y1 + x3 * x1 * (x3 - x1) * y2 + x1 * x2 * (x1 - x2) * y3) / denom
    xv = -b / (2.0 * a)
    yv = a * xv**2 + b * xv + c
    return xv, yv, xs[im], 0.5 * (xs[im + 1] - xs[im - 1])

# 1. Peaks and grid spacings
peaks = {}
print("=== 1. Peaks & wall-unit grids ===")
for name, (ret, T, Lz, nth, nr, nz, rel) in CASES.items():
    rows = load_table(rel)
    yp = [r[0] for r in rows]
    uz2 = [r[3] for r in rows]
    xv, yv, xg, dy = quad_peak(yp, uz2)
    peaks[name] = yv
    dth = 2.0 * math.pi * ret / nth
    dz = Lz * ret / nz
    print(f"  {name:5s}: P={yv:.5f} at y+={xv:.3f}, y1+={yp[0]:.4f}, dy_pk+={dy:.3f}, Rdth+={dth:.3f}, dz+={dz:.3f}")

print(f"  C-FY - C = {peaks['C-FY']-peaks['C']:+.5f} ({(peaks['C-FY']-peaks['C'])/peaks['C']*100:+.3f}%)")
print(f"  C-L  - C = {peaks['C-L']-peaks['C']:+.5f}")
print(f"  C-LL - C = {peaks['C-LL']-peaks['C']:+.5f}")
print(f"  C-LL-C-L = {peaks['C-LL']-peaks['C-L']:+.5f}")

# 2. Old 2021 diffs
print("\n=== 2. Current vs 2021 legacy ===")
old_peaks = {}
for name, (ret, T, rel) in OLD.items():
    rows = load_table(rel)
    # legacy files: check column count (col 0 = y/R, col 1 = y+, col 3 = u'z^2+)
    yp = [r[0] for r in rows]
    uz2 = [r[3] for r in rows]
    _, yv, _, _ = quad_peak(yp, uz2)
    old_peaks[name] = yv
    print(f"  {name}: new={peaks[name]:.5f}, old={yv:.5f}, new-old={peaks[name]-yv:+.5f}")

# 3. Indirect time-averaging error budget (6 1-dof estimates)
print("\n=== 3. Indirect time-averaging error ===")
tke_sub = {"D": (10.6, 45.1), "E": (10.7, 26.9), "F": (3.7, 18.2)}
s_vals = []
for name in ("C", "D", "E", "F"):
    rows_p = load_table(CASES[name][6])
    yp_p = [r[0] for r in rows_p]
    k2_p = [r[3] + r[4] + r[5] for r in rows_p]
    _, pk_p, _, _ = quad_peak(yp_p, k2_p)
    ret_num = {"C": 1140, "D": 2000, "E": 3000, "F": 6000}[name]
    rows_t = load_table(f"tke_2024/pipe_tke_budget_Retau{ret_num}.dat")
    yp_t = [r[0] for r in rows_t]
    # Header: col 1 y+, 2 P+, 3 eps+, 4 V+, 5 Dnu+, 6 k+ (index 5)
    k2_t = [2.0 * r[5] for r in rows_t]
    _, pk_t, _, _ = quad_peak(yp_t, k2_t)
    delta = pk_t - pk_p
    if name in tke_sub:
        ts, tf = tke_sub[name]
        f = ts / tf
        sig = abs(delta) * math.sqrt(f / (1.0 - f))
        s_est = sig * math.sqrt(tf)
        s_vals.append(s_est)
        print(f"  TKE {name}: 2k+_tke={pk_t:.5f}, 2k+_prof={pk_p:.5f}, delta={delta:+.5f}, f={f:.4f}, s={s_est:.5f}")
    else:
        print(f"  TKE {name} (same window): delta={delta:+.5f}")

# G non-overlapping spectra (fields 1379..1564 -> 186) vs cospectra (1581..1611 -> 31)
sp = load_table("spectra_1d/Retau12000/specth_Retau12000_yp15.dat")
cs = load_table("cospectra_1d/Retau12000/cospec_Retau12000_yp15.dat")
var_sp = sum(r[4] / (n + 1) for n, r in enumerate(sp))
var_cs = sum(r[4] / (n + 1) for n, r in enumerate(cs))
diff_g = abs(var_sp - var_cs)
n1, n2, ntot = 186, 31, 1611 - 1379 + 1
# Case 1: full profile T=6.99 spans 1379..1611; Case 2: T=6.99 equals spectra window 186 fields
T1 = 6.99 * n1 / ntot
T2 = 6.99 * n2 / ntot
s_g1 = diff_g / math.sqrt(1.0 / T1 + 1.0 / T2)
T2b = 6.99 * n2 / n1
s_g2 = diff_g / math.sqrt(1.0 / 6.99 + 1.0 / T2b)
s_vals.append(s_g1)
print(f"  G spectra: sp={var_sp:.5f}, cs={var_cs:.5f}, diff={diff_g:.5f}, s(span)={s_g1:.5f}, s(sp)={s_g2:.5f}")

# C-L - C and C-LL - C (effective T_eff = T * Lz / 15R)
tC = CASES["C"][1]
tL = CASES["C-L"][1] * CASES["C-L"][2] / 15.0
tLL = CASES["C-LL"][1] * CASES["C-LL"][2] / 15.0
s_L = abs(peaks["C-L"] - peaks["C"]) / math.sqrt(1.0 / tC + 1.0 / tL)
s_LL = abs(peaks["C-LL"] - peaks["C"]) / math.sqrt(1.0 / tC + 1.0 / tLL)
s_vals.extend([s_L, s_LL])
rho = 1.0 / math.sqrt((1.0 + tC / tL) * (1.0 + tC / tLL))
print(f"  C-L - C: s={s_L:.5f}; C-LL - C: s={s_LL:.5f}; rho={rho:.5f}")
s_pool = math.sqrt(sum(x * x for x in s_vals) / len(s_vals))
# 5% quantile of chi2_4 + (1+rho) chi2_1 + (1-rho) chi2_1 via fixed-seed MC
rng = random.Random(20261229)
draws = []
for _ in range(50000):
    c4 = sum(rng.gauss(0, 1) ** 2 for _ in range(4))
    a = rng.gauss(0, 1) ** 2
    b = rng.gauss(0, 1) ** 2
    draws.append(c4 + (1.0 + rho) * a + (1.0 - rho) * b)
draws.sort()
q05 = draws[int(0.05 * len(draws))]
s_95 = s_pool * math.sqrt(6.0 / q05)
print(f"  s_pool={s_pool:.5f}, q05={q05:.4f}, s_95={s_95:.5f}")

# 4. WLS fits (2-parameter linear models: y = a + b * h(Re))
def wls(hs, ys, sigs):
    ws = [1.0 / (s * s) for s in sigs]
    S = sum(ws)
    Sh = sum(w * h for w, h in zip(ws, hs))
    Sy = sum(w * y for w, y in zip(ws, ys))
    Shh = sum(w * h * h for w, h in zip(ws, hs))
    Shy = sum(w * h * y for w, h, y in zip(ws, hs, ys))
    det = S * Shh - Sh * Sh
    a = (Shh * Sy - Sh * Shy) / det
    b = (S * Shy - Sh * Sy) / det
    cov = [[Shh / det, -Sh / det], [-Sh / det, S / det]]
    chi2 = sum(w * (y - (a + b * h)) ** 2 for w, h, y in zip(ws, hs, ys))
    return (a, b), cov, chi2

def pred_var(h, cov):
    return cov[0][0] + 2.0 * h * cov[0][1] + h * h * cov[1][1]

names = ["B", "C", "D", "E", "F", "G"]
re_t = [CASES[n][0] for n in names]
Ts = [CASES[n][1] for n in names]
ys = [peaks[n] for n in names]
h_log = [math.log(r) for r in re_t]
h_inv4 = [-r ** (-0.25) for r in re_t]

print("\n=== 4. WLS Extrapolation (B-E -> F,G), full B-G chi2, and F->G increment ===")
for sname, s_val, extra in [("S1", s_pool, 0.0), ("S2", s_95, 0.0), ("S2b", s_95, 0.025), ("S3", s_95, 0.0767)]:
    sigs = [math.sqrt(s_val**2 / T + 0.004**2 + extra**2) for T in Ts]
    if sname in ("S1", "S2"):
        print(f"  {sname} sigs: " + ", ".join(f"{n}={sg:.4f}" for n, sg in zip(names, sigs)))
    res = {}
    for mname, hs in [("log", h_log), ("inv4", h_inv4)]:
        (a4, b4), cov4, _ = wls(hs[:4], ys[:4], sigs[:4])
        zF = (ys[4] - (a4 + b4 * hs[4])) / math.sqrt(sigs[4]**2 + pred_var(hs[4], cov4))
        zG = (ys[5] - (a4 + b4 * hs[5])) / math.sqrt(sigs[5]**2 + pred_var(hs[5], cov4))
        # F->G increment under B-E fit
        dh = hs[5] - hs[4]
        inc_obs = ys[5] - ys[4]
        inc_pred = b4 * dh
        z_inc = (inc_obs - inc_pred) / math.sqrt(sigs[4]**2 + sigs[5]**2 + dh**2 * cov4[1][1])
        (_, b6), cov6, chi2 = wls(hs, ys, sigs)
        res[mname] = (zF, zG, chi2, inc_pred, z_inc)
    print(f"  {sname:3s}: log zF/zG={res['log'][0]:+.2f}/{res['log'][1]:+.2f} chi2={res['log'][2]:.2f} inc={res['log'][3]:.3f} (z={res['log'][4]:+.2f})"
          f" | inv4 zF/zG={res['inv4'][0]:+.2f}/{res['inv4'][1]:+.2f} chi2={res['inv4'][2]:.2f} inc={res['inv4'][3]:.3f} (z={res['inv4'][4]:+.2f})")

print(f"\n  Observed P_G - P_F = {ys[5]-ys[4]:.5f}")
print("  Local slopes dP/dlnRe:", [round((ys[i+1]-ys[i])/(h_log[i+1]-h_log[i]), 3) for i in range(5)])
# Leave-one-out under S2
sigs2 = [math.sqrt(s_95**2 / T + 0.004**2) for T in Ts]
for drop in (0, 5):
    idx = [i for i in range(6) if i != drop]
    for mname, hs in [("log", h_log), ("inv4", h_inv4)]:
        (a, b), _, chi2 = wls([hs[i] for i in idx], [ys[i] for i in idx], [sigs2[i] for i in idx])
        print(f"  LOO drop {names[drop]} ({mname}): chi2={chi2:.3f}, pred({names[drop]})={a + b*hs[drop]:.4f} vs obs={ys[drop]:.4f}")

# Future Re_tau predictions (B-G fit)
print("\n=== 5. Next-case predictions (B-G fit) ===")
for sname, s_val in [("S1", s_pool), ("S2", s_95)]:
    sigs = [math.sqrt(s_val**2 / T + 0.004**2) for T in Ts]
    (al, bl), _, _ = wls(h_log, ys, sigs)
    (ai, bi), _, _ = wls(h_inv4, ys, sigs)
    for rt in (20000.0, 24000.0):
        pl = al + bl * math.log(rt)
        pi = ai + bi * (-rt ** (-0.25))
        il = bl * (math.log(rt) - h_log[5])
        ii = bi * (-rt ** (-0.25) - h_inv4[5])
        print(f"  {sname} Re={int(rt)}: abs log={pl:.4f}, inv4={pi:.4f}, diff={pl-pi:.4f} | inc(G) log={il:.4f}, inv4={ii:.4f}, diff={il-ii:.4f}")
