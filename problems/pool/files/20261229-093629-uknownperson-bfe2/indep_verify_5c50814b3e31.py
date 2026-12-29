"""Independent verification of legacy-5c50814b3e31 (Moomkesh et al. 2026, JPCS 3224 052029).

Pure Python standard library; single-threaded; no author code executed.
Uses independent random seeds for Monte Carlo checks [E]/[F] and exact Fractions for [A]-[C].
"""
from fractions import Fraction
import math
import random

def lstar_closed(tau_f: float, tc: float) -> float:
    a, b = 1.0 / tau_f, 1.0 / tc
    if abs(a - b) < 1e-12:
        return tau_f / 2.0
    return math.log(2.0 * a / (a + b)) / (a - b)

def R_ou_lpf(lag: float, a: float, b: float) -> float:
    return (a / (a - b)) * (math.exp(-b * lag) - math.exp(-a * lag)) + (a / (a + b)) * math.exp(-a * lag)

def ou_sim(n: int, dt: float, tc: float, rng: random.Random):
    x = [0.0] * n
    rho = math.exp(-dt / tc)
    sigma = math.sqrt(1.0 - rho * rho)
    for i in range(1, n):
        x[i] = rho * x[i - 1] + sigma * rng.gauss(0.0, 1.0)
    return x

def ncc_argmax_lag(x, y, dt: float, max_lag: int, allow_neg: bool = False):
    n = len(x)
    mx = sum(x) / n
    my = sum(y) / n
    nx = math.sqrt(sum((u - mx) ** 2 for u in x))
    ny = math.sqrt(sum((v - my) ** 2 for v in y))
    if nx == 0.0 or ny == 0.0:
        raise ZeroDivisionError("constant signal: NCC undefined")
    best_c, best_k = -2.0, None
    start = -max_lag if allow_neg else 0
    for k in range(start, max_lag + 1):
        if k >= 0:
            num = sum((x[i] - mx) * (y[i + k] - my) for i in range(n - k))
        else:
            num = sum((x[i - k] - mx) * (y[i] - my) for i in range(n + k))
        c = num / (nx * ny)
        if c > best_c:
            best_c, best_k = c, k
    return best_k * dt, best_c

def main():
    ekf = {5: 3380, 7: 3080, 9: 2700, 11: 2290, 13: 2160, 15: 1880, 17: 1720, 19: 1600, 21: 1600}
    lstm = {5: 620, 7: 780, 9: 780, 11: 700, 13: 680, 15: 610, 17: 600, 19: 600, 21: 600}

    print("=== [A] Grid vs Table 2 ===")
    full_grid = list(range(5, 26, 2))
    missing = [u for u in full_grid if u not in ekf]
    print(f"full grid ({len(full_grid)}): {full_grid}; Table 2 ({len(ekf)}): {sorted(ekf)}; missing: {missing}")

    print("\n=== [B] Exact averages & reduction metrics ===")
    mean_e = Fraction(sum(ekf.values()), len(ekf))
    mean_l = Fraction(sum(lstm.values()), len(lstm))
    red_ratio = 1 - mean_l / mean_e
    per_reds = sorted(1 - Fraction(lstm[u], ekf[u]) for u in sorted(ekf))
    mean_per_red = sum(per_reds) / len(per_reds)
    median_per_red = per_reds[len(per_reds) // 2]
    print(f"mean EKF = {mean_e} ms = {float(mean_e):.4f} ms")
    print(f"mean LSTM = {mean_l} ms = {float(mean_l):.4f} ms")
    print(f"1 - mean_L/mean_E = {float(red_ratio):.6f} (using 0.66/2.27: {1-0.66/2.27:.6f})")
    print(f"mean per-speed reduction = {float(mean_per_red):.6f}")
    print(f"median per-speed reduction = {median_per_red} = {float(median_per_red):.6f}")
    print(f"EKF max/min = {float(Fraction(3380,1600)):.4f}; LSTM max/min = {float(Fraction(780,600)):.4f}")
    below_e = Fraction(sum(ekf[u] for u in (5, 7, 9, 11)), 4)
    above_e = Fraction(sum(ekf[u] for u in (13, 15, 17, 19, 21)), 5)
    print(f"EKF below-rated mean = {float(below_e):.1f} ms; above-rated mean = {float(above_e):.1f} ms")
    me_pad = Fraction(sum(ekf.values()) + 3200, 11)
    ml_pad = Fraction(sum(lstm.values()) + 1200, 11)
    print(f"if 23,25 added (1600,600): meanE={float(me_pad):.1f}, meanL={float(ml_pad):.1f}, 1-L/E={float(1-ml_pad/me_pad):.4f}")

    print("\n=== [C] Split & clock arithmetic ===")
    print(f"20 seeds x (0.70,0.15,0.15) = {[int(20*p) for p in (Fraction(7,10), Fraction(3,20), Fraction(3,20))]}")
    print(f"11 bins x (0.70,0.15,0.15) = {[float(11*p) for p in (Fraction(7,10), Fraction(3,20), Fraction(3,20))]}")
    print(f"dt=0.0125 s => {1/0.0125:.1f} Hz (note text says downsampled from 100 Hz to 10 Hz)")
    print(f"600 s @ 10 Hz = {600*10} samples; 1115/0.95 = {1115/0.95:.4f} rpm")

    print("\n=== [D] First-order filter delay on OU wind (closed form & numeric) ===")
    tau_f = 1.0
    for tc in (1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 1e6):
        print(f"tau_f=1, Tc={tc:g}: l*={lstar_closed(tau_f, tc):.4f} s")
    print(f"ln(2)={math.log(2):.6f}, 2*ln(2)={2*math.log(2):.6f}")
    for tc in (0.05, 0.2, 0.5, 2.0):
        a, b = 1.0 / tau_f, 1.0 / tc
        # Coarse-to-fine numeric argmax
        best_l = max((i * 1e-4 for i in range(1, 20000)), key=lambda l: R_ou_lpf(l, a, b))
        cl = lstar_closed(tau_f, tc)
        print(f"Tc={tc:g}: closed={cl:.4f} s, numeric={best_l:.4f} s, ln2/l*={math.log(2)/cl:.3f}")

    print("\n=== [D3] Assumed IEC Kaimal L/U (L=8.1*42 m) ===")
    for u in (5, 11, 13, 25):
        print(f"U={u:2d} m/s: L/U={8.1*42/u:.1f} s")

    print("\n=== [E] Independent MC (seed=20261229, dt=0.0125s -> 10 Hz) ===")
    rng = random.Random(20261229)
    dt_fine = 0.0125
    for tc in (2.0, 20.0):
        lags_lpf, lags_ma = [], []
        for _ in range(5):
            n = int(1200 / dt_fine)
            x = ou_sim(n, dt_fine, tc, rng)
            alpha = dt_fine / tau_f
            y = [0.0] * n
            for i in range(1, n):
                y[i] = y[i - 1] + alpha * (x[i] - y[i - 1])
            xs, ys = x[::8], y[::8]
            lag_l, _ = ncc_argmax_lag(xs, ys, 0.1, 25)
            w = 20
            ma = [sum(xs[i - w + 1:i + 1]) / w if i >= w - 1 else xs[i] for i in range(len(xs))]
            lag_m, _ = ncc_argmax_lag(xs[w:], ma[w:], 0.1, 25)
            lags_lpf.append(lag_l)
            lags_ma.append(lag_m)
        print(f"Tc={tc:g}: theory={lstar_closed(tau_f, tc):.3f} s, 5-seed LPF lags={lags_lpf}, 2s-MA lags={lags_ma}")

    print("\n=== [F] NCC affine invariance, constant-estimator error & causal negative-lag counterexample ===")
    rng_f = random.Random(20261230)
    x = [9.0 + 1.5 * v for v in ou_sim(6000, 0.1, 10.0, rng_f)]
    yhat = [x[max(i - 6, 0)] for i in range(len(x))]
    ybad = [0.3 * v + 8.0 for v in yhat]
    l1, c1 = ncc_argmax_lag(x, yhat, 0.1, 20)
    l2, c2 = ncc_argmax_lag(x, ybad, 0.1, 20)
    rmse1 = math.sqrt(sum((a - b) ** 2 for a, b in zip(x, yhat)) / len(x))
    rmse2 = math.sqrt(sum((a - b) ** 2 for a, b in zip(x, ybad)) / len(x))
    print(f"pure 0.6s shift: lag={l1:.1f}s rho={c1:.4f} RMSE={rmse1:.3f} m/s")
    print(f"0.3*shift+8:     lag={l2:.1f}s rho={c2:.4f} RMSE={rmse2:.3f} m/s")
    assert abs(l1 - l2) < 1e-12 and abs(c1 - c2) < 1e-12 and rmse2 > rmse1
    try:
        ncc_argmax_lag(x, [9.0] * len(x), 0.1, 5)
        raise AssertionError("constant estimator should raise ZeroDivisionError")
    except ZeroDivisionError:
        print("constant estimator: ZeroDivisionError (PASS)")
    # Maintainer causal negative-lag counterexample: x=[1,0,-1,0]*2, y=[0,-1,0,1]*2
    xp = [1.0, 0.0, -1.0, 0.0] * 2
    yp = [0.0, -1.0, 0.0, 1.0] * 2
    corrs = {}
    nx = math.sqrt(sum(v * v for v in xp))
    ny = math.sqrt(sum(v * v for v in yp))
    for k in (-1, 0, 1):
        if k >= 0:
            corrs[k] = sum(xp[i] * yp[i + k] for i in range(len(xp) - k)) / (nx * ny)
        else:
            corrs[k] = sum(xp[i - k] * yp[i] for i in range(len(xp) + k)) / (nx * ny)
    print(f"causal negative-lag counterexample corrs(-1,0,1): {corrs} (peak at -1!)")

    print("\n=== [G] Assumed IEC Class B Gaussian threshold crossing ===")
    for u in (9, 11, 13, 15):
        sig = 0.14 * (0.75 * u + 5.6)
        p = 0.5 * (1.0 - math.erf((11.4 - u) / (sig * math.sqrt(2.0))))
        print(f"U={u:2d}: sigma={sig:.3f}, P(u>11.4)={p:.3f}")

if __name__ == "__main__":
    main()
