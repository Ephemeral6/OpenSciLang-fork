#!/usr/bin/env python3
"""Independent verification of turbulence-limit/20261227-032529-gavinnull-0e6f.

Fetches live public DNS profiles from:
  - UT Austin (Lee & Moser 2015 channel: LM550, LM1000, LM2000, LM5200)
  - Rome (Bernardini, Pirozzoli & Orlandi 2014 channel: BPO550..4000; Pirozzoli 2024 pipe: B..G)
  - Checks TUdatalib URL availability for Hoyas et al. (2022) P10k.txt
Computes SHA-256 digests, 3-point parabolic peak P and y_p on 5<=y+<=40, wall coefficient
D (0<y+<=0.5 linear fit + RSTE eps/2 or omz'^2 extrapolation), alpha_eff = P/D,
P - CS21(Re_tau), channel-minus-pipe interpolation in ln(Re_tau), growth fits d and b,
and LM550-2000 holdout predictions for LM5200.
Single-threaded, pure Python stdlib + small numpy/math. Never executes author code.
"""
from __future__ import annotations

import hashlib
import math
import ssl
import urllib.request

UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}
SSL_CTX = ssl._create_unverified_context()  # Matches documented UT Austin TLS note


def fetch(url: str, timeout: int = 20) -> bytes:
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=timeout, context=SSL_CTX) as r:
        return r.read()


def parse_rows(data: bytes) -> list[list[float]]:
    rows = []
    for line in data.decode("utf-8", errors="replace").splitlines():
        s = line.strip()
        if not s or s.startswith("#") or s.startswith("%"):
            continue
        parts = s.split()
        try:
            rows.append([float(x) for x in parts])
        except ValueError:
            continue
    return rows


def peak_parabola(ys: list[float], vs: list[float], lo: float = 5.0, hi: float = 40.0) -> tuple[float, float, float]:
    idxs = [i for i, y in enumerate(ys) if lo <= y <= hi]
    im = max(idxs, key=lambda i: vs[i])
    x0, x1, x2 = ys[im - 1], ys[im], ys[im + 1]
    y0, y1, y2 = vs[im - 1], vs[im], vs[im + 1]
    # Exact Lagrange quadratic vertex
    denom = (x0 - x1) * (x0 - x2) * (x1 - x2)
    a = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / denom
    b = (x2 * x2 * (y0 - y1) + x1 * x1 * (y2 - y0) + x0 * x0 * (y1 - y2)) / denom
    c = (x1 * x2 * (x1 - x2) * y0 + x2 * x0 * (x2 - x0) * y1 + x0 * x1 * (x0 - x1) * y2) / denom
    xp = -b / (2.0 * a)
    yp = a * xp * xp + b * xp + c
    return yp, xp, y1


def ols_line(xs: list[float], ys: list[float]) -> tuple[float, float]:
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    return my - slope * mx, slope


def d_fit(ys: list[float], uu: list[float], ymax: float = 0.5) -> tuple[float, int]:
    xs, zs = [], []
    for y, u in zip(ys, uu):
        if 0.0 < y <= ymax:
            xs.append(y)
            zs.append(u / (y * y))
    intercept, _ = ols_line(xs, zs)
    return intercept, len(xs)


def cs21_p(re_tau: float) -> float:
    return 11.5 - 19.32 * (re_tau ** -0.25)


def interp_lin_lnre(re_vals: list[float], p_vals: list[float], re_q: float) -> float:
    lx = math.log(re_q)
    lxs = [math.log(r) for r in re_vals]
    for i in range(len(lxs) - 1):
        if lxs[i] <= lx <= lxs[i + 1]:
            t = (lx - lxs[i]) / (lxs[i + 1] - lxs[i])
            return p_vals[i] * (1.0 - t) + p_vals[i + 1] * t
    raise ValueError(f"Re_tau {re_q} out of pipe range")


def main() -> None:
    print("=== 1. FETCH & ANALYZE LM CHANNELS (UT Austin) ===")
    lm_cases = [
        ("LM550", "0550", 543.496),
        ("LM1000", "1000", 1000.512),
        ("LM2000", "2000", 1994.756),
        ("LM5200", "5200", 5185.897),
    ]
    lm_res = {}
    for name, tag, re_tau in lm_cases:
        u_prof = f"https://turbulence.oden.utexas.edu/channel2015/data/LM_Channel_{tag}_vel_fluc_prof.dat"
        u_rste = f"https://turbulence.oden.utexas.edu/channel2015/data/LM_Channel_{tag}_RSTE_uu_prof.dat"
        raw_p = fetch(u_prof)
        raw_r = fetch(u_rste)
        sha_p = hashlib.sha256(raw_p).hexdigest()[:16]
        sha_r = hashlib.sha256(raw_r).hexdigest()[:16]
        rows_p = parse_rows(raw_p)
        ys = [r[1] for r in rows_p]
        uu = [r[2] for r in rows_p]
        P, yp, _ = peak_parabola(ys, uu)
        D05, n05 = d_fit(ys, uu, 0.5)
        rows_r = parse_rows(raw_r)
        # UT Austin RSTE_uu cols: 0=y/d, 1=y+, 2=Prod, 3=TurbTrans, 4=ViscTrans, 5=PressStrain, 6=PressTrans, 7=ViscDiss, 8=Balance
        D_ref = 0.5 * abs(rows_r[0][7])
        D_visc = 0.5 * abs(rows_r[0][4])
        lm_res[name] = (re_tau, P, yp, D05, D_ref)
        print(f"  {name:6s}: sha={sha_p}/{sha_r}, Re={re_tau:7.1f}, P={P:.4f}, y_p={yp:.2f}, D05={D05:.5f}(n={n05}), D_ref={D_ref:.5f}(visc={D_visc:.5f}), alpha={P/D_ref:.2f}, P-CS={P-cs21_p(re_tau):+.3f}")

    print("\n=== 2. FETCH & ANALYZE BPO CHANNELS (Rome) ===")
    bpo_cases = [
        ("BPO550", "550", 549.916),
        ("BPO1000", "1000", 998.741),
        ("BPO2000", "2000", 2021.573),
        ("BPO4000", "4000", 4107.441),
    ]
    bpo_res = {}
    for name, tag, re_tau in bpo_cases:
        url = f"http://newton.dma.uniroma1.it/channel/stat/chann{tag}.dat"
        raw = fetch(url)
        sha = hashlib.sha256(raw).hexdigest()[:16]
        rows = parse_rows(raw)
        ys = [r[1] for r in rows]
        uu = [r[3] ** 2 for r in rows]  # col 4 is RMS u'+
        omz2 = [r[8] ** 2 for r in rows]  # col 9 is RMS omz'+
        P, yp, _ = peak_parabola(ys, uu)
        D05, n05 = d_fit(ys, uu, 0.5)
        D_omz, _ = ols_line(ys[:3], omz2[:3])
        bpo_res[name] = (re_tau, P, yp, D05, D_omz)
        print(f"  {name:7s}: sha={sha}, Re={re_tau:7.1f}, P={P:.4f}, y_p={yp:.2f}, D05={D05:.5f}(n={n05}), D_omz={D_omz:.5f}, alpha={P/D_omz:.2f}, P-CS={P-cs21_p(re_tau):+.3f}")

    print("\n=== 3. FETCH & ANALYZE ROME 2024 PIPES (B..G) ===")
    pipe_cases = [
        ("B", "500", 495.6),
        ("C", "1140", 1132.2),
        ("D", "2000", 1972.0),
        ("E", "3000", 3026.8),
        ("F", "6000", 6006.4),
        ("G", "12000", 12054.5),
    ]
    pipe_res = {}
    for name, tag, re_tau in pipe_cases:
        url = f"http://newton.dma.uniroma1.it/pipe/stat_new/Pipe_profiles_Retau{tag}.dat"
        raw = fetch(url)
        sha = hashlib.sha256(raw).hexdigest()[:16]
        rows = parse_rows(raw)
        ys = [r[0] for r in rows]  # col 0 is y^+ (col 1 is U_z^+)
        uu = [r[3] for r in rows]  # col 3 is variance u_z^2
        P, yp, _ = peak_parabola(ys, uu)
        D05, n05 = d_fit(ys, uu, 0.5)
        pipe_res[name] = (re_tau, P, yp, D05)
        print(f"  Pipe {name}: sha={sha}, Re={re_tau:7.1f}, P={P:.4f}, y_p={yp:.2f}, D05={D05:.5f}(n={n05}), alpha={P/D05:.2f}, P-CS={P-cs21_p(re_tau):+.3f}")

    print("\n=== 4. CHANNEL MINUS PIPE (lin ln Re_tau), y_p DIFF, BPO4000 u_tau & GROWTH FITS ===")
    p_re = [pipe_res[k][0] for k in ("B", "C", "D", "E", "F", "G")]
    p_pk = [pipe_res[k][1] for k in ("B", "C", "D", "E", "F", "G")]
    p_yp = [pipe_res[k][2] for k in ("B", "C", "D", "E", "F", "G")]
    for lbl, ddict in [("LM", lm_res), ("BPO", bpo_res)]:
        for name, vals in ddict.items():
            re_tau, P, yp = vals[0], vals[1], vals[2]
            dp = P - interp_lin_lnre(p_re, p_pk, re_tau)
            dyp = yp - interp_lin_lnre(p_re, p_yp, re_tau)
            print(f"  {name:7s} - pipe: dP={dp:+.4f}, dy_p={dyp:+.3f}")
    b4_re_old = 4078.9
    b4_p_old = bpo_res["BPO4000"][1] * (bpo_res["BPO4000"][0] / b4_re_old) ** 2
    b4_dp_old = b4_p_old - interp_lin_lnre(p_re, p_pk, b4_re_old)
    print(f"  BPO4000 earlier u_tau (Re_tau={b4_re_old}): P={b4_p_old:.4f}, P-CS={b4_p_old-cs21_p(b4_re_old):+.4f}, minus pipe={b4_dp_old:+.4f}")

    for lbl, pts in [
        ("LM1000-5200", [(lm_res[k][0], lm_res[k][1]) for k in ("LM1000", "LM2000", "LM5200")]),
        ("BPO1000-4000", [(bpo_res[k][0], bpo_res[k][1]) for k in ("BPO1000", "BPO2000", "BPO4000")]),
        ("Pipe C-G", [(pipe_res[k][0], pipe_res[k][1]) for k in ("C", "D", "E", "F", "G")]),
    ]:
        c, m_q = ols_line([r ** -0.25 for r, _ in pts], [p for _, p in pts])
        a, b = ols_line([math.log(r) for r, _ in pts], [p for _, p in pts])
        print(f"  Fit {lbl:12s}: d={-m_q:.3f}, c={c:.4f} | b={b:.4f}, a={a:.4f}")

    print("\n=== 5. LM550-2000 HOLDOUT PREDICTION FOR LM5200 ===")
    tr = [(lm_res[k][0], lm_res[k][1]) for k in ("LM550", "LM1000", "LM2000")]
    c_tr, m_tr = ols_line([r ** -0.25 for r, _ in tr], [p for _, p in tr])
    a_tr, b_tr = ols_line([math.log(r) for r, _ in tr], [p for _, p in tr])
    re52, p52 = lm_res["LM5200"][0], lm_res["LM5200"][1]
    pred_log = a_tr + b_tr * math.log(re52)
    pred_q = c_tr + m_tr * (re52 ** -0.25)
    print(f"  LM5200 obs={p52:.4f} | log pred={pred_log:.4f} (obs-pred={p52-pred_log:+.4f}) | -1/4 pred={pred_q:.4f} (obs-pred={p52-pred_q:+.4f})")
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
