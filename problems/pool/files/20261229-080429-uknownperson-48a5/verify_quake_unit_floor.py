"""Independent verification of synthetic power-law unit floor, distance bins,
Arias ratio invariance, curve ordering, and Eq. 18 ensemble non-identifiability.

Checks Entropy 2026, 28(9), 972 (DOI: 10.3390/e28090972) claims in legacy-4c1f0f4b1fb7.
No author code is executed; all computations are standalone Python 3 stdlib.
"""

import math
import random


def make_log_lags(tmin, tmax, per_decade=20, min_points=30):
    n = max(min_points, int(round(per_decade * math.log10(tmax / tmin))) + 1)
    return [tmin * (tmax / tmin) ** (i / (n - 1)) for i in range(n)]


def ols_slope(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    return sxy / sxx if sxx > 0 else None


def fit_zeta(taus, mq, floor=1e-15, relative=False):
    if relative:
        finite_pos = [m for m in mq if math.isfinite(m) and m > 0]
        if not finite_pos:
            return None, 0
        mmax = max(finite_pos)
        valid = [(math.log10(t), math.log10(m)) for t, m in zip(taus, mq)
                 if math.isfinite(m) and m > 0 and (m / mmax) >= floor]
    else:
        valid = [(math.log10(t), math.log10(m)) for t, m in zip(taus, mq)
                 if math.isfinite(m) and m > 0 and m >= floor]
    if len(valid) < 3:
        return None, len(valid)
    return ols_slope([p[0] for p in valid], [p[1] for p in valid]), len(valid)


def main():
    print("== 1. Analytical and numerical Eq. 19 absolute floor (1e-15) ==")
    A_m = 1e-3
    H = 0.5
    q_grid = [0.25 * k for k in range(1, 41)]  # 0.25..10.0

    # Analytical cutoff for tau in [0.5, 2.2] s in meters:
    q_all_05 = -15.0 / math.log10(A_m * (0.5 ** H))
    q_max_22 = -15.0 / math.log10(A_m * (2.2 ** H))
    print(f"  Analytical m (A=1e-3 m, H=0.5): all valid up to q={q_all_05:.4f}, any valid up to q={q_max_22:.4f}")

    taus = make_log_lags(0.5, 2.2)
    print(f"  tau grid [0.5, 2.2] s: n={len(taus)}, t[0]={taus[0]:.4f}, t[-1]={taus[-1]:.4f}")

    for unit, scale in (("m", 1.0), ("cm", 100.0), ("mm", 1000.0)):
        A = A_m * scale
        undef_qs = []
        max_err = 0.0
        vals = {}
        for q in q_grid:
            mq = [(A * (t ** H)) ** q for t in taus]
            z, kept = fit_zeta(taus, mq, floor=1e-15, relative=False)
            if z is None:
                undef_qs.append(q)
            else:
                max_err = max(max_err, abs(z - q * H))
            if q in (1.0, 2.0, 4.0, 5.0, 5.25, 5.5, 6.0, 8.0, 10.0):
                vals[q] = (z, kept)
        print(f"  unit={unit:2s} A={A:g}: undef_from={undef_qs[0] if undef_qs else 'none'}, "
              f"n_undef={len(undef_qs)}/{len(q_grid)}, max|zeta-q/2|={max_err:.2e}")
        for q in (5.0, 5.25, 5.5, 6.0, 8.0, 10.0):
            z, kept = vals[q]
            zs = "undef" if z is None else f"{z:.12f}"
            print(f"    q={q:4.2f}: kept={kept:2d}/{len(taus)}, zeta={zs}")

    print("\n  Sweep tau_max across P-window range [2.1, 2.4] s and wider [5, 10] s (unit=m):")
    for tmax in (2.1, 2.2, 2.4, 5.0, 10.0):
        ts = make_log_lags(0.5, tmax)
        first_undef = None
        for q in q_grid:
            mq = [(A_m * (t ** H)) ** q for t in ts]
            z, _ = fit_zeta(ts, mq, floor=1e-15)
            if z is None:
                first_undef = q
                break
        q_any = -15.0 / math.log10(A_m * (tmax ** H))
        print(f"    tau_max={tmax:4.1f} s (n={len(ts):2d}): q_any={q_any:.3f}, first_undef_q={first_undef}")

    print("\n  Control: relative floor M_q(tau)/max(M_q) >= 1e-15:")
    for unit, scale in (("m", 1.0), ("cm", 100.0)):
        A = A_m * scale
        n_undef = 0
        max_err = 0.0
        for q in q_grid:
            mq = [(A * (t ** H)) ** q for t in taus]
            z, _ = fit_zeta(taus, mq, floor=1e-15, relative=True)
            if z is None:
                n_undef += 1
            else:
                max_err = max(max_err, abs(z - q * H))
        print(f"    relative unit={unit:2s}: n_undef={n_undef}/{len(q_grid)}, max|zeta-q/2|={max_err:.2e}")

    print("\n  Stochastic control: 186 Brownian paths (200 Hz, sigma=1e-3 m/sqrt(s), tau in [0.5, 2.2] s):")
    rng = random.Random(20260406)
    dt = 1.0 / 200.0
    n_steps = int(round(2.2 / dt)) + 1
    lag_idx = sorted(set(int(round(t / dt)) for t in taus))
    lag_t = [idx * dt for idx in lag_idx]
    # Precompute |Delta x(tau)| at lag_idx for 186 paths from origin (non-overlapping single sample per lag)
    n_paths = 186
    sigma = 1e-3
    # Using independent Gaussian increments: Delta x_i(tau) ~ N(0, sigma^2 * tau)
    abs_dx = [[abs(rng.gauss(0.0, sigma * math.sqrt(t))) for t in lag_t] for _ in range(n_paths)]
    for unit, scale in (("m", 1.0), ("cm", 100.0)):
        row = []
        for q in (1.0, 2.0, 4.0, 5.0, 5.5, 6.0, 8.0, 10.0):
            mq = [sum((scale * dx[j]) ** q for dx in abs_dx) / n_paths for j in range(len(lag_t))]
            z, kept = fit_zeta(lag_t, mq, floor=1e-15)
            row.append(f"q={q:g}:{'undef' if z is None else f'{z:.3f}'}({kept})")
        print(f"    brownian {unit:2s}: " + "  ".join(row))

    print("\n== 2. Distance definitions, Table A1 boundaries, and u32/floor checks ==")
    h = 8.3
    for de in (1.8, 68.2, 421.4):
        dh = math.hypot(de, h)
        print(f"  d_epi={de:6.1f} km -> d_hypo={dh:8.4f} km, diff={dh - de:.4f} km")
    for b in (82.62, 175.66):
        de = math.sqrt(b * b - h * h)
        print(f"  Table A1 bound d_hypo={b:6.2f} km -> d_epi={de:8.4f} km, gap={b - de:.4f} km")

    print(f"  u32 overflow check: 68200^2={68200**2} vs 2^32-1={2**32 - 1}")
    print(f"  SPO integer sq: 68200^2 + 8300^2 = {68200**2 + 8300**2}, isqrt={math.isqrt(68200**2 + 8300**2)}")
    print(f"  max domain isqrt(500000^2 + 50000^2) = {math.isqrt(500000**2 + 50000**2)}")
    for epi, bound in ((82203, 82620), (175464, 175660)):
        s = epi * epi + 8300 * 8300
        dh = math.sqrt(s)
        print(f"  boundary counterexample epi={epi} m, h=8300 m: s-bound^2={s - bound**2}, "
              f"d_hypo={dh:.3f} m, isqrt={math.isqrt(s)} m")

    print("\n== 3. Arias normalized cumulative ratio invariance (Eq. 4-5) ==")
    dt = 0.005
    acc = [math.sin(0.3 * k) * math.exp(-0.01 * (k - 200) ** 2 / 50.0) for k in range(600)]

    def arias_frac(sig):
        g = 9.81
        c = math.pi / (2.0 * g)
        tot = 0.0
        cum = []
        for a in sig:
            tot += c * a * a * dt
            cum.append(tot)
        return [x / tot for x in cum]

    fm = arias_frac(acc)
    fc = arias_frac([100.0 * a for a in acc])
    i95m = next(i for i, v in enumerate(fm) if v >= 0.95)
    i95c = next(i for i, v in enumerate(fc) if v >= 0.95)
    max_diff = max(abs(x - y) for x, y in zip(fm, fc))
    print(f"  D95 index m/s^2={i95m}, cm/s^2={i95c}, max|diff|={max_diff:.3e}")

    print("\n== 4. Sec 3.2 curve ordering flip (5 mm = 0.5 cm) ==")
    for unit, val in (("cm", 0.5), ("mm", 5.0)):
        m1, m4 = val ** 1, val ** 4
        rel = "M_1 > M_4" if m1 > m4 else "M_4 > M_1"
        print(f"  unit={unit}: |dx|={val}, M_1={m1}, M_4={m4} -> {rel}")

    print("\n== 5. Eq. 18 ensemble amplitude/H-exponent & non-identifiability ==")

    def ens_zeta(stations, q):
        mq = [sum((a * (t ** hh)) ** q for a, hh in stations) / len(stations) for t in taus]
        z, _ = fit_zeta(taus, mq, floor=0.0)
        return z

    same_h = [(1.0 / 10.0, 0.5), (1.0 / 100.0, 0.5), (1.0 / 400.0, 0.5)]
    print("  same H=0.5 (r=10,100,400): " + "  ".join(f"q={q:g}:{ens_zeta(same_h, q):.6f}" for q in (1, 2, 5, 10)))

    mixed = [(1.0 / 10.0, 0.8), (1.0 / 100.0, 0.2)]
    mixed_flip = [(1.0 / 10.0, 0.2), (1.0 / 100.0, 0.8)]
    print("  mixed (10,0.8)+(100,0.2):  " + "  ".join(f"q={q:g}:{ens_zeta(mixed, q):.4f}" for q in (0.25, 1, 2, 5, 10)))
    print("  swap  (10,0.2)+(100,0.8):  " + "  ".join(f"q={q:g}:{ens_zeta(mixed_flip, q):.4f}" for q in (0.25, 1, 2, 5, 10)))

    print("  site 4x at r=100 vs 1x at r=25:")
    for q in (1, 2, 5, 10):
        z_site = ens_zeta([(1.0 / 10.0, 0.8), ((1.0 / 100.0) * 4.0, 0.2)], q)
        z_dist = ens_zeta([(1.0 / 10.0, 0.8), (1.0 / 25.0, 0.2)], q)
        print(f"    q={q:2d}: site={z_site:.12f}, dist={z_dist:.12f}, |diff|={abs(z_site - z_dist):.1e}")


if __name__ == "__main__":
    main()
