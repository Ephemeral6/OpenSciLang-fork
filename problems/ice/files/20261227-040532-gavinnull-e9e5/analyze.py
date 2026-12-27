"""Classical anharmonic free energy of rigid water clusters from Monte Carlo <U>(T).
usage: python analyze.py RUNDIR
For each structure: dU(T) = <U> - E0 - (6N-6)/2 R T (zero for a harmonic basin), and
F_anh(T) = -T * integral_0^T dU(T')/T'^2 dT'  (classical; g = dU/T^2 extrapolated linearly to T = 0 from 5-20 K).
Errors: the larger of the standard error of block means (100 blocks of 3000 sweeps per seed, 2 seeds) and half the
difference between the two seeds, propagated by resampling (independent between temperatures)."""
import glob, os, re, sys
import numpy as np
from scipy.interpolate import CubicSpline

R = 0.00831446262
trap = getattr(np, "trapezoid", None) or np.trapz
run = sys.argv[1]
data = {}
for path in glob.glob(os.path.join(run, "*.out")):
    name = os.path.basename(path)[:-4]
    m = re.match(r"(.+)-T([0-9.]+)-s(\d+)$", name)
    struct, T, seed = m.group(1), float(m.group(2)), int(m.group(3))
    text = open(path).read().split()
    if "final_E" not in text:
        continue
    E0, N = float(text[text.index("E0") + 1]), int(text[text.index("N") + 1])
    acc, drift = float(text[text.index("acceptance") + 1]), float(text[text.index("max_drift") + 1])
    b = np.loadtxt(os.path.join(run, name + ".blocks"))
    data.setdefault(struct, {}).setdefault(T, []).append((seed, E0, N, b, acc, drift))

out = {}
for struct in sorted(data):
    rows = []
    print(f"\n## {struct}")
    print("T  N_seeds  <U>-E0  harmonic  dU  SE  seed_diff  Hb_kept  Hb_new  rmax  acc  drift")
    for T in sorted(data[struct]):
        runs = data[struct][T]
        E0, N = runs[0][1], runs[0][2]
        blocks = np.concatenate([r[3][:, 0] for r in runs])
        u = blocks.mean() - E0
        se = blocks.std(ddof=1) / np.sqrt(len(blocks))
        seedm = [r[3][:, 0].mean() for r in runs]
        harm = (6 * N - 6) / 2 * R * T
        kept = np.mean([r[3][:, 1].mean() for r in runs])
        new = np.max([r[3][:, 2].max() for r in runs])
        rmax = np.max([r[3][:, 3].max() for r in runs])
        print(f"{T:5.0f} {len(runs)} {u:9.3f} {harm:8.3f} {u - harm:8.3f} {se:6.3f} {max(seedm) - min(seedm):6.3f} {kept:7.1f} {new:6.2f} {rmax:6.2f} {min(r[4] for r in runs):.3f} {max(r[5] for r in runs):.1e}")
        # error used below: the larger of the block standard error and half the difference of the two seed means
        rows.append((T, u - harm, max(se, (max(seedm) - min(seedm)) / 2), len(runs)))
    out[struct] = (np.array(rows), N)


def fanh(rows, Tmax, rng=None, spline=False):
    T, du, se = rows[:, 0], rows[:, 1], rows[:, 2]
    if rng is not None:
        du = du + rng.standard_normal(len(du)) * se
    g = du / T ** 2
    low = T <= 20
    b, a = np.polyfit(T[low], g[low], 1)
    TT, gg = np.concatenate([[0.0], T]), np.concatenate([[a], g])
    res = {}
    for t in Tmax:
        k = TT <= t + 1e-9
        res[t] = -t * trap(gg[k], TT[k])
        if spline:
            res[t] = -t * CubicSpline(TT[k], gg[k]).integrate(0, t)
    return res


temps = [50, 100, 150]
rng = np.random.default_rng(0)
print("\n## Classical anharmonic free energy F_anh(T) (kJ/mol), +- 1 sigma (larger of block error and seed difference / 2)")
best = {}
for struct, (rows, N) in out.items():
    if len(rows) < 5 or rows[:, 0].max() < 150:
        continue
    base = fanh(rows, temps)
    sam = [fanh(rows, temps, rng) for _ in range(2000)]
    best[struct] = (base, {t: np.std([s[t] for s in sam]) for t in temps}, sam)
    spl = fanh(rows, temps, spline=True)
    print(struct, "  ".join(f"T={t}: {base[t]:+.2f} +- {best[struct][1][t]:.2f} (spline {spl[t]:+.2f})" for t in temps))

pairs = [("tip4p-n90-ice", "tip4p-n90"), ("tip4p-n90-ice-baseline", "tip4p-n90"), ("tip4p-ice-n90-ice", "tip4p-ice-n90")]
print("\n## Difference ice - no ice of F_anh (kJ/mol)")
for a, b in pairs:
    if a in best and b in best:
        print(f"{a} - {b}: " + "  ".join(f"T={t}: {best[a][0][t] - best[b][0][t]:+.2f} +- {np.hypot(best[a][1][t], best[b][1][t]):.2f}" for t in temps))

# optional: quantum harmonic E + F(T) from harmonic.py outputs (later files override earlier ones with the same name)
harm = {}
for path in sys.argv[2:]:
    for line in open(path):
        w = line.split()
        if w and w[0].endswith(".xyz"):
            harm[w[0][:-4]] = {"E": float(w[4]), 50: float(w[11]), 100: float(w[12]), 150: float(w[13])}
if harm:
    print("\n## ice - no ice: quantum harmonic dF_h, and dF_h + classical anharmonic correction (kJ/mol)")
    for a, b in pairs:
        if a in best and b in best and a in harm and b in harm:
            dE = harm[a]["E"] - harm[b]["E"]
            cells = []
            for t in temps:
                dh = dE + harm[a][t] - harm[b][t]
                da = best[a][0][t] - best[b][0][t]
                cells.append(f"T={t}: {dh:+.2f} -> {dh + da:+.2f}")
            print(f"{a} - {b}: dE {dE:+.2f}  " + "  ".join(cells))
