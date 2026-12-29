#!/usr/bin/env python3
"""Independent verification of Lyu & Yong (2026), Earth Syst. Sci. Data 18, 9095-9122
(doi:10.5194/essd-18-9095-2026) and archived CRISP_UP.py (Zenodo 19567996 / 22045710,
SHA-256 fbb10e9a8bddd5b01f96b49bf4e6240d79e122eab872d446d78eb672ed901f4d).

Pure Python stdlib (zero third-party dependencies). Author code is never executed.
"""

from fractions import Fraction
import math
import random


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def pct_linear(vals, pct):
    n = len(vals)
    pos = (pct / 100.0) * (n - 1)
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return vals[lo]
    w = pos - lo
    return vals[lo] * (1.0 - w) + vals[hi] * w


def conf_q(vals, level):
    n = len(vals)
    idx = min(max(math.ceil((n + 1) * level) - 1, 0), n - 1)
    return vals[idx]


def catch_ratio(temp_c, ws10_ms):
    wsg = max(0.7 * ws10_ms, 0.1)
    cr_r = math.exp(-0.03 * wsg)
    cr_s = math.exp(-0.20 * wsg)
    if temp_c > 2.0:
        cr = cr_r
    elif temp_c < -2.0:
        cr = cr_s
    else:
        cr = cr_s + ((temp_c + 2.0) / 4.0) * (cr_r - cr_s)
    return max(0.2, cr)


def phase_code_mirror(precip, t_air, imerg_prob, elev):
    if precip < 0.1:
        return 0
    t_lim = -1.0 if elev > 4000.0 else -2.0
    t_s = t_air < t_lim
    t_m = (t_air >= t_lim) and (t_air <= 2.0)
    t_r = t_air > 2.0
    if imerg_prob is not None:
        fr = (imerg_prob > 90.0) and (t_air > -1.0)
        t_r = t_r or fr
        t_m = t_m and (not fr)
        fs = (imerg_prob < 10.0) and (t_air < 1.0)
        t_s = t_s or fs
        t_m = t_m and (not fs)
    p = 0
    if t_s:
        p = 1
    if t_m:
        p = 2
    if t_r:
        p = 3
    return p


def phase_paper_linear(precip, t_air, imerg_prob, elev, elev_lo=0.0):
    if precip < 0.1:
        return 0
    if elev >= 4000.0:
        t_lim = -1.0
    elif elev <= elev_lo:
        t_lim = -2.0
    else:
        t_lim = -2.0 + (elev - elev_lo) / (4000.0 - elev_lo)
    if imerg_prob is not None:
        if imerg_prob > 90.0:
            return 3
        if imerg_prob < 10.0:
            return 1
    if t_air < t_lim:
        return 1
    if t_air > 2.0:
        return 3
    return 2


def main():
    print("=== 1. Asymmetric CQR 90th-vs-95th Coverage Bug ===")
    rate = 0.2
    q05, q10 = -math.log(0.95) / rate, -math.log(0.90) / rate
    q90, q95 = -math.log(0.10) / rate, -math.log(0.05) / rate
    ql_ex, qh_ex = q05 - q10, q90 - q95
    cov_ex = (1.0 - math.exp(-rate * (q95 + qh_ex))) - (1.0 - math.exp(-rate * (q05 - ql_ex)))
    check(abs(cov_ex - 0.80) < 1e-12, "Exp exact 80% check")
    print(f"  Exact Exp(0.2): [q05,q95]=[{q05:.3f},{q95:.3f}] -> qhat=({ql_ex:+.3f},{qh_ex:+.3f}) -> [{q05-ql_ex:.3f},{q95+qh_ex:.3f}] (cov={100*cov_ex:.1f}%)")

    rng = random.Random(42)
    n_cal, n_tst = 10000, 50000
    for nm, fn in [
        ("Exp(0.2)", lambda r: r.expovariate(0.2)),
        ("Gamma(2,5)", lambda r: r.gammavariate(2.0, 5.0)),
        ("LogNorm(1,0.9)", lambda r: r.lognormvariate(1.0, 0.9)),
    ]:
        ref = sorted(fn(rng) for _ in range(40000))
        b05, b95 = pct_linear(ref, 5.0), pct_linear(ref, 95.0)
        yc = [fn(rng) for _ in range(n_cal)]
        yt = [fn(rng) for _ in range(n_tst)]
        sl = sorted(b05 - y for y in yc)
        sh = sorted(y - b95 for y in yc)
        qlb, qhb = pct_linear(sl, 90.0), pct_linear(sh, 90.0)
        qlf, qhf = conf_q(sl, 0.95), conf_q(sh, 0.95)
        cb = sum(1 for y in yt if b05 - qlb <= y <= b95 + qhb) / n_tst
        cf = sum(1 for y in yt if b05 - qlf <= y <= b95 + qhf) / n_tst
        check(0.79 <= cb <= 0.81 and 0.89 <= cf <= 0.91, f"{nm} MC bounds")
        print(f"  MC {nm:14s}: 90th-pct={100*cb:5.2f}% | 95th-pct={100*cf:5.2f}%")

    print("\n=== 2. Table A1 Contingency Theorem & Digitized Boxplots (from original.json) ===")
    for H, M, F in [(10, 5, 0), (10, 5, 3), (100, 60, 4)]:
        pod, far, csi = Fraction(H, H + M), Fraction(F, H + F), Fraction(H, H + F + M)
        check(csi <= pod and csi <= 1 - far, "exact fraction bound")
        check(Fraction(1, Fraction(1, pod) + Fraction(1, 1 - far) - 1) == csi, "harmonic identity")
    print("  Exact Fraction theorem CSI <= POD and CSI <= 1-FAR verified.")

    boxes = [
        ("Fig 10(a) Rain  (ctrl)", (0.398, 0.576, 0.682, 0.786, 0.999), (0.398, 0.567, 0.675, 0.775, 0.999), 0),
        ("Fig 10(b) Mixed (FAIL)", (0.016, 0.254, 0.500, 0.699, 0.928), (0.213, 0.392, 0.451, 0.508, 0.651), 2),
        ("Fig 10(c) Snow  (FAIL)", (0.083, 0.415, 0.547, 0.746, 0.988), (0.322, 0.419, 0.522, 0.577, 0.766), 1),
        ("Fig B1(a) Rain  (ctrl)", (0.475, 0.748, 0.908, 0.977, 1.005), (0.193, 0.519, 0.643, 0.742, 0.881), 0),
        ("Fig B1(b) Mixed (FAIL)", (0.015, 0.251, 0.416, 0.565, 0.999), (-0.001, 0.220, 0.412, 0.590, 0.857), 1),
        ("Fig B1(c) Snow  (5/5) ", (0.265, 0.554, 0.638, 0.739, 0.899), (0.767, 0.848, 0.885, 0.919, 0.986), 5),
    ]
    qnames = ("w_lo", "Q25", "med", "Q75", "w_hi")
    for nm, pq, cq, exp in boxes:
        v = [(k, round(c - p, 3)) for k, p, c in zip(qnames, pq, cq) if c > p + 0.006]
        check(len(v) == exp, f"{nm} violation count")
        print(f"  {nm}: {len(v)}/5 violations -> {v}")

    print("\n=== 3. Phase Step vs Linear Ramp, IMERG Caps & Undercatch ===")
    p_c, p_p = phase_code_mirror(5.0, -1.5, 50.0, 3500.0), phase_paper_linear(5.0, -1.5, 50.0, 3500.0)
    print(f"  3500 m, T=-1.5 C: code={p_c} (Mixed) vs linear={p_p} (Snow)")
    print(f"  IMERG guard (0%, +1.5 C): code={phase_code_mirror(5.0,1.5,0.0,3000.0)} vs paper={phase_paper_linear(5.0,1.5,0.0,3000.0)}")
    print(f"  IMERG guard (100%, -1.5 C): code={phase_code_mirror(5.0,-1.5,100.0,3000.0)} vs paper={phase_paper_linear(5.0,-1.5,100.0,3000.0)}")
    cr_s = math.exp(-0.20 * 5.0)
    cr_m1, cr_m2 = catch_ratio(-1.5, 5.0 / 0.7), catch_ratio(-1.01, 5.0 / 0.7)
    print(f"  4500 m, WSg=5 m/s: CR_snow={cr_s:.4f} vs Eq7(-1.5C)={cr_m1:.4f} (+{(cr_m1/cr_s-1)*100:.1f}%) to Eq7(-1.01C)={cr_m2:.4f} (+{(cr_m2/cr_s-1)*100:.1f}%)")

    print("\n=== 4. Eq. (3) Aspect Reflection, Circular Mean & Zonal Scale ===")
    for nm, zx, zy, true_az in [("N", 0.0, -1.0, 0.0), ("E", -1.0, 0.0, 90.0), ("S", 0.0, 1.0, 180.0), ("W", 1.0, 0.0, -90.0)]:
        eq3 = math.degrees(math.atan2(zx, -zy))
        print(f"  {nm}-facing (dz/dx={zx:+.0f}, dz/dy={zy:+.0f}): Eq.(3)={eq3:+6.1f} deg vs true={true_az:+6.1f} deg")
    print(f"  Mean(-179,+179): arithmetic={(-179+179)/2:.1f} vs circular={math.degrees(math.atan2(math.sin(math.radians(-179))+math.sin(math.radians(179)), math.cos(math.radians(-179))+math.cos(math.radians(179)))):.1f} deg")
    print(f"  cos(40)/cos(20) = {math.cos(math.radians(40))/math.cos(math.radians(20)):.4f} ({(1-math.cos(math.radians(40))/math.cos(math.radians(20)))*100:.1f}% shrinkage)")

    print("\n=== 5. Table 4 Half-ULP & RMSE Convexity & Duration Probe ===")
    for nm, p, f, c in [("CRISP", 0.90, 0.36, 0.60), ("AIMERG", 0.78, 0.40, 0.51),
                        ("AERA5-Asia", 0.86, 0.49, 0.46), ("GMCP", 0.89, 0.45, 0.52), ("TPHiPr", 0.79, 0.50, 0.43)]:
        cid = 1.0 / (1.0 / p + 1.0 / (1.0 - f) - 1.0)
        clo = 1.0 / (1.0 / (p - 0.005) + 1.0 / (1.0 - (f + 0.005)) - 1.0) - 0.005
        chi = 1.0 / (1.0 / (p + 0.005) + 1.0 / (1.0 - (f - 0.005)) - 1.0) + 0.005
        print(f"  Table 4 {nm:10s}: pooled CSI={cid:.4f} [{clo:.4f},{chi:.4f}] vs {c:.2f} (in={clo<=c<=chi})")
    print(f"  Fig.7c vs Fig.5c convexity (original.json digits): max_bin=6.76 vs overall=8.405 (+{(8.405/6.76-1)*100:.1f}%)")
    cr_d, cr_e = catch_ratio(1.0, 4.0), catch_ratio(-4.0, 10.0)
    pc_d, pc_e = 20.0 / cr_d, 20.0 / cr_e
    print(f"  Duration probe (20 mm, 4500 m): 24h Pc={pc_d:.2f} mm (phase={phase_code_mirror(20,1,None,4500)}) vs 2h squall Pc={pc_e:.2f} mm (phase={phase_code_mirror(20,-4,None,4500)}), bias={(pc_d/pc_e-1)*100:+.1f}%")
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
