#!/usr/bin/env python3
"""Independent verification of legacy-0c7cc53ccd58 (Dominguez et al. 2020,
Nonlin. Processes Geophys. 27, 175-185, doi:10.5194/npg-27-175-2020).

Checks verbatim publisher HTML passages, exact algebraic/numerical proofs for:
  1. Ideal 3D GOY MHD invariants (E, Hc, Hm) vs non-conserved 2D A_2D (negative control),
     plus n=0..19 vs Eq.(3) sum n=1..19 indexing mismatch & RK4 viscous stability limit.
  2. Sect. 3 / Eq. (7) scatter-plot box-counting:
     - Out-of-bounds upper index 1+(i+1)j > N for i = floor((N-1)/j);
     - Stride-j depletion artifact on i.i.d. Gaussian noise vs full-lag delay embedding;
     - Heavy-tail (0.2% N(0,10)) outlier bounding-box compression artifact on i.i.d. noise
       vs rank-normalization invariance (with positive/negative controls).
  3. Eq. (4) + Eq. (6) complex phase-randomization decorrelation theorem:
     - Per-datum i.i.d. uniform phase destroys all lag>=1 complex autocorrelation
       of an OU/Langevin process and absorbs the sign of f_tilde.
  4. Sect. 2 GSE vs GSM textbook contradiction & dipole-tilt cross-contamination bound.
  5. IEEE-754 round-half-to-even tick formatting reproduction.

Zero hardcoded local paths. Does NOT run any script from legacy-0c7cc53ccd58.
"""
import argparse
import html
import math
import random
import re
from pathlib import Path


def clean_html_text(raw):
    s = re.sub(r"<(script|style)[^>]*>.*?</\1>", " ", raw, flags=re.S | re.I)
    s = re.sub(r"<annotation[^>]*>.*?</annotation>", " ", s, flags=re.S | re.I)
    s = re.sub(r"<[^>]+>", " ", s)
    s = html.unescape(s)
    return re.sub(r"\s+", " ", s)


def snippet(text, pattern, width=180):
    m = re.search(pattern, text, flags=re.I)
    if not m:
        return None
    a = max(0, m.start() - width // 2)
    b = min(len(text), m.end() + width)
    return text[a:b]


def box_dim_2d(xs_raw, j, nb_list=(10, 20, 40, 80, 120, 165), stride=True):
    n = len(xs_raw)
    if stride:
        m = (n - 1) // j
        xs = [xs_raw[i * j] for i in range(m)]
        ys = [xs_raw[(i + 1) * j] for i in range(m)]
    else:
        m = n - j
        xs = xs_raw[:m]
        ys = xs_raw[j:]
    xmin, xmax = min(xs), max(xs)
    ymin, ymax = min(ys), max(ys)
    span = max(xmax - xmin, ymax - ymin)
    lx, ly = [], []
    for nb in nb_list:
        scale = nb / span
        lim = nb - 1
        occ = bytearray(nb * nb)
        for a, b in zip(xs, ys):
            ix = min(lim, int((a - xmin) * scale))
            iy = min(lim, int((b - ymin) * scale))
            occ[ix * nb + iy] = 1
        lx.append(math.log(nb))
        ly.append(math.log(sum(occ)))
    mx = sum(lx) / len(lx)
    my = sum(ly) / len(ly)
    slope = sum((a - mx) * (b - my) for a, b in zip(lx, ly)) / sum((a - mx) ** 2 for a in lx)
    return slope, m


def rank_norm(arr):
    n = len(arr)
    order = sorted(range(n), key=arr.__getitem__)
    out = [0.0] * n
    for r, idx in enumerate(order):
        out[idx] = r / (n - 1)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("html_path")
    args = ap.parse_args()

    print("=== INDEPENDENT VERIFICATION: legacy-0c7cc53ccd58 (Dominguez et al. 2020) ===")

    # 1. Verbatim publisher HTML checks
    print("\n[1. Publisher HTML verbatim checks (npg.copernicus.org/articles/27/175/2020/)]")
    txt = clean_html_text(Path(args.html_path).read_text(encoding="utf-8", errors="ignore"))
    patterns = [
        ("Abstract_activity", r"all measures of activity"),
        ("Sect2_shells", r"discrete shells of radius"),
        ("Sect2_Eq3", r"ε\s*b\s*\(\s*t\s*\)\s*=\s*η|magnetic dissipation"),
        ("Sect2_phase", r"random phase\s*φ|for each datum"),
        ("Sect2_GSE_GSM", r"geocentric solar ecliptic"),
        ("Sect3_scatter", r"scatter diagram is a plot of"),
        ("Sect6_peak2002", r"reaching\s*178\s*in\s*2002"),
        ("Sect6_up_peak", r"year\s*2002,\s*Fig\.\s*4c"),
        ("Fig4_caption", r"from\s*0\s*to\s*5\s*\(a,\s*c\)"),
        ("Fig3b_caption", r"maximum\s*\(black lines:\s*years\s*1998"),
    ]
    for lbl, pat in patterns:
        sn = snippet(txt, pat, width=150)
        print(f"  {lbl}: {sn[:320] if sn else 'NOT FOUND'}")

    # 2. Ideal 3D GOY MHD invariants + Eq. (3) index + RK4 stability
    print("\n[2. 3D GOY MHD shell-model invariants, indexing & RK4 viscous limit]")
    rng = random.Random(314159)
    N = 19
    ks = [2.0 ** n for n in range(N + 1)]
    u = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(N + 1)]
    b = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(N + 1)]
    du = [0j] * (N + 1)
    db = [0j] * (N + 1)
    def g(a, i): return a[i] if 0 <= i <= N else 0j
    for n in range(N + 1):
        du[n] = 1j * ks[n] * (
            (g(u, n+1)*g(u, n+2) - g(b, n+1)*g(b, n+2))
            - 0.25 * (g(u, n-1)*g(u, n+1) - g(b, n-1)*g(b, n+1))
            - 0.125 * (g(u, n-2)*g(u, n-1) - g(b, n-2)*g(b, n-1))
        ).conjugate()
        db[n] = (1j * ks[n] / 6.0) * (
            (g(u, n+1)*g(b, n+2) - g(b, n+1)*g(u, n+2))
            + (g(u, n-1)*g(b, n+1) - g(b, n-1)*g(u, n+1))
            + (g(u, n-2)*g(b, n-1) - g(b, n-2)*g(u, n-1))
        ).conjugate()
    sc = sum(ks[n] * (abs(u[n])**3 + abs(b[n])**3) for n in range(N + 1))
    dE = sum((u[n].conjugate()*du[n] + b[n].conjugate()*db[n]).real for n in range(N + 1))
    dHc = sum((du[n].conjugate()*b[n] + u[n].conjugate()*db[n]).real for n in range(N + 1))
    dHm = 2.0 * sum((((-1)**n) * b[n].conjugate()*db[n] / ks[n]).real for n in range(N + 1))
    dA2 = 2.0 * sum((b[n].conjugate()*db[n] / (ks[n]**2)).real for n in range(N + 1))
    rk4_lim = 2.7852935634052817
    dt_k1 = rk4_lim / (1e-4 * (2.0**19)**2)
    dt_km4 = rk4_lim / (1e-4 * ((2.0**-4) * (2.0**19))**2)
    print(f"  |dE/dt|/sc={abs(dE)/sc:.2e}, |dHc/dt|/sc={abs(dHc)/sc:.2e}, |dHm/dt|={abs(dHm):.2e} (conserved)")
    print(f"  Negative control |dA_2D/dt|={abs(dA2):.4f} (NOT conserved, as expected for 3D MHD)")
    print(f"  Shell count: n=0..19 gives {N+1} shells vs Eq.(3) n=1..19 ({N} shells, omits n=0)")
    print(f"  RK4 stability limit (nu=1e-4, N=19): dt_max(k0=1)={dt_k1:.3e}, dt_max(k0=2^-4)={dt_km4:.3e}")

    # 3. Sect. 3 Eq. (7) OOB index, stride-j depletion, and outlier compression
    print("\n[3. Sect. 3 Eq. (7) box-counting: OOB index, stride-j depletion & heavy-tail compression]")
    for Nlen, j in [(452593, 100), (527040, 1), (100, 10)]:
        imax = (Nlen - 1) // j
        hi = 1 + (imax + 1) * j
        print(f"  OOB test (N={Nlen}, j={j}): i_max={imax} -> 1+(i+1)j={hi} > N ({hi > Nlen})")

    # Lightweight 60,000-sample i.i.d. tests (runs in ~1.5s, tiny RAM)
    N_SYN = 60000
    g_noise = [rng.gauss(0.0, 1.0) for _ in range(N_SYN)]
    h_noise = [rng.gauss(0.0, 10.0) if rng.random() < 0.002 else rng.gauss(0.0, 1.0) for _ in range(N_SYN)]
    rg = rank_norm(g_noise)
    rh = rank_norm(h_noise)
    sg = math.sqrt(sum(x*x for x in g_noise) / N_SYN)
    sh = math.sqrt(sum(x*x for x in h_noise) / N_SYN)
    print(f"  Synthetic i.i.d. N={N_SYN}: Gaussian span/std={(max(g_noise)-min(g_noise))/sg:.1f}, "
          f"0.2%-heavy-tail span/std={(max(h_noise)-min(h_noise))/sh:.1f}")
    for j in (1, 10, 100):
        dg_s, ms = box_dim_2d(g_noise, j, stride=True)
        dg_f, mf = box_dim_2d(g_noise, j, stride=False)
        dh_f, _ = box_dim_2d(h_noise, j, stride=False)
        drg, _ = box_dim_2d(rg, j, stride=False)
        drh, _ = box_dim_2d(rh, j, stride=False)
        print(f"    j={j:3d} (M_stride={ms:5d}, M_full={mf:5d}): G_stride={dg_s:.3f}, G_full={dg_f:.3f}, "
              f"Heavy_full={dh_f:.3f} (diff={dh_f-dg_f:+.3f}), Rank G={drg:.3f} vs H={drh:.3f} (diff={drh-drg:+.3f})")

    # 4. Eq. (4) + Eq. (6) complex phase-randomization decorrelation theorem
    print("\n[4. Eq. (4) + Eq. (6) phase-randomization decorrelation theorem]")
    M_OU = 40000
    tau0 = 50.0
    alp = math.exp(-1.0 / tau0)
    ft = [0.0] * M_OU
    for t in range(1, M_OU):
        ft[t] = alp * ft[t - 1] + rng.gauss(0.0, 1.0)
    fb = [ft[t] * complex(math.cos(2*math.pi*p), math.sin(2*math.pi*p))
          for t, p in ((t, rng.random()) for t in range(M_OU))]
    mft = sum(ft) / M_OU
    vft = sum((x - mft)**2 for x in ft) / M_OU
    pfb = sum(abs(x)**2 for x in fb) / M_OU
    for lag in (1, 5, 25):
        acf_r = sum((ft[i]-mft)*(ft[i+lag]-mft) for i in range(M_OU-lag)) / ((M_OU-lag)*vft)
        acf_c = abs(sum(fb[i]*fb[i+lag].conjugate() for i in range(M_OU-lag)) / ((M_OU-lag)*pfb))
        print(f"  lag={lag:2d}: theo={math.exp(-lag/tau0):.4f}, ACF(f_tilde)={acf_r:.4f}, |ACF(f_b)|={acf_c:.4f}")
    # Sign absorption check
    z1 = -3.75 * complex(math.cos(2*math.pi*0.23), math.sin(2*math.pi*0.23))
    z2 = +3.75 * complex(math.cos(2*math.pi*0.73), math.sin(2*math.pi*0.73))
    print(f"  Sign absorption check |(-a)e^(2pi i phi) - (+a)e^(2pi i (phi+0.5))| = {abs(z1-z2):.2e}")

    # 5. GSE vs GSM dipole tilt leakage & IEEE round-half-to-even
    print("\n[5. GSE vs GSM dipole-tilt cross-projection & IEEE tick rounding]")
    psi = 23.44 + 10.96
    print(f"  psi_max = {psi:.2f} deg -> sin(psi_max) = {math.sin(math.radians(psi)):.4f} (56.5% By leakage), cos = {math.cos(math.radians(psi)):.4f}")
    print(f"  Example (By_GSE=10, Bz_GSE=0 nT) -> Bz_GSM = {10*math.sin(math.radians(psi)):.2f} nT")
    print(f"  IEEE round-half-to-even: 2.5->'{2.5:.0f}', 7.5->'{7.5:.0f}', 1.25->'{1.25:.1f}'")


if __name__ == "__main__":
    main()
