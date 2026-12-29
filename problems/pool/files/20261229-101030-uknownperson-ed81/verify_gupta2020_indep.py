"""Independent verification of Gupta et al., Front. Phys. 8:2 (2020)
against record pool/20261226-065549-gavinnull-2e1e.

Usage:
    python verify_gupta2020_indep.py PAPER.pdf

Requires: numpy, scipy, pillow. Extracts native embedded JPEG figures directly
from the PDF binary without PyMuPDF and does not import or execute any author code.
"""

from fractions import Fraction
import io
import re
import sys
import numpy as np
from PIL import Image
from scipy.integrate import quad
from scipy.optimize import brentq, root

KB_MEV_PER_K = 0.08617333262  # meV / K


def extract_jpegs(pdf_bytes):
    images = {}
    for onum, body in re.findall(rb"(\d+)\s+0\s+obj\s*(.*?)\s*endobj", pdf_bytes, re.S):
        if b"/Subtype /Image" not in body and b"/Subtype/Image" not in body:
            continue
        m = re.search(rb"stream\r?\n(.*?)\r?\nendstream", body, re.S)
        if not m:
            continue
        hdr = body[: m.start()]
        if b"DCTDecode" not in hdr or b"FlateDecode" in hdr:
            continue
        wm = re.search(rb"/Width\s+(\d+)", hdr)
        hm = re.search(rb"/Height\s+(\d+)", hdr)
        if not wm or not hm:
            continue
        w, h = int(wm.group(1)), int(hm.group(1))
        if w < 500 or h < 500:
            continue
        images[(w, h)] = np.array(Image.open(io.BytesIO(m.group(1))))
    return images


def I_lin(T, wD):
    return quad(lambda E: np.tanh(E / (2.0 * KB_MEV_PER_K * T)) / E,
                0.0, wD, epsabs=1e-12, epsrel=1e-11, limit=200)[0]


def lam_max_eig(L11, L22, L12):
    tr = L11 + L22
    det = L11 * L22 - L12 * L12
    return 0.5 * (tr + np.sqrt(tr * tr - 4.0 * det))


def find_Tc(L11, L22, L12, wD):
    lm = lam_max_eig(L11, L22, L12)
    return brentq(lambda T: lm * I_lin(T, wD) - 1.0, 1.0, 100.0, xtol=1e-11)


def gap_int(Delta, T, wD):
    if Delta <= 0.0:
        return I_lin(T, wD)
    umax = np.arcsinh(wD / Delta)
    return quad(lambda u: np.tanh(Delta * np.cosh(u) / (2.0 * KB_MEV_PER_K * T)),
                0.0, umax, epsabs=1e-12, epsrel=1e-11, limit=200)[0]


def solve_gaps(T, L11, L22, L12, wD):
    def res(x):
        d1, d2 = abs(x[0]), abs(x[1])
        i1 = gap_int(d1, T, wD)
        i2 = gap_int(d2, T, wD)
        return [d1 - (L11 * d1 * i1 + L12 * d2 * i2),
                d2 - (L12 * d1 * i1 + L22 * d2 * i2)]
    sol = root(res, [4.5, 2.5], tol=1e-12)
    return abs(sol.x[0]), abs(sol.x[1])


def rho_clean(Delta, T):
    if Delta <= 0.0:
        return 0.0
    def integrand(t):
        x = (Delta * np.cosh(t)) / (KB_MEV_PER_K * T)
        if x > 700.0:
            return 0.0
        return np.cosh(t) * Delta / (2.0 * KB_MEV_PER_K * T * (np.cosh(0.5 * x) ** 2))
    t_max = np.arccosh(max(1.0001, 40.0 * KB_MEV_PER_K * T / Delta))
    return 1.0 - quad(integrand, 0.0, t_max, epsabs=1e-12, epsrel=1e-11, limit=200)[0]


def find_boxes(arr):
    dark = arr.mean(axis=2) < 60
    _, w = dark.shape
    hlines = np.where(dark.sum(axis=1) > 0.5 * w)[0]
    gs = []
    for y in hlines:
        if not gs or y > gs[-1][-1] + 5:
            gs.append([y])
        else:
            gs[-1].append(y)
    hy = [int(np.mean(g)) for g in gs]
    boxes = []
    for i in range(0, len(hy) - 1, 2):
        y0, y1 = hy[i], hy[i + 1]
        vcols = np.where(dark[y0:y1 + 1].sum(axis=0) > 0.8 * (y1 - y0))[0]
        vgs = []
        for x in vcols:
            if not vgs or x > vgs[-1][-1] + 5:
                vgs.append([x])
            else:
                vgs[-1].append(x)
        xs = [int(np.mean(g)) for g in vgs]
        if len(xs) >= 2:
            boxes.append((xs[0], xs[-1], y0, y1))
    return boxes


def find_ticks_1d(profile, thresh=4, min_gap=6):
    idxs = np.where(profile >= thresh)[0]
    gs = []
    for k in idxs:
        if not gs or k > gs[-1][-1] + min_gap:
            gs.append([k])
        else:
            gs[-1].append(k)
    return [float(np.mean(g)) for g in gs]


def main():
    if len(sys.argv) < 2:
        raise SystemExit("Usage: python verify_gupta2020_indep.py PAPER.pdf")
    pdf_bytes = open(sys.argv[1], "rb").read()
    print(f"PDF bytes: {len(pdf_bytes)}")

    # 1. Analytic lower bound
    g0 = Fraction(189, 10) / Fraction(30, 10)
    w_ab, w_abc = Fraction(42, 100), Fraction(85, 100)
    lb = g0 * w_ab / w_abc
    print("\n[1] Analytic bound (Eq. 9 + Eq. 14)")
    print(f"g0 = {g0} = {float(g0):.6f}")
    print(f"lower bound = {lb} = {float(lb):.8f}")
    print(f"d/dr numerator (w_abc - w_ab) = {float(w_abc - w_ab):+.2f} (>0: increasing in r=rho2/rho1)")
    print(f"swapped numerator (w_ab - w_abc) = {float(w_ab - w_abc):+.2f} (<0: opposite to Fig. 8A)")

    # 2. Self-consistent two-gap model
    L11, L22, L12, wD = 0.368, 0.315, 0.01, 37.0
    Tc = find_Tc(L11, L22, L12, wD)
    Tc_up = find_Tc(0.3685, 0.3155, 0.015, 37.5)
    Tc_dn = find_Tc(0.3675, 0.3145, 0.005, 36.5)
    d1_0, d2_0 = solve_gaps(0.5, L11, L22, L12, wD)
    lm = lam_max_eig(L11, L22, L12)
    r_gap_Tc = (lm - L11) / L12
    r_rho_Tc = r_gap_Tc ** 2
    g_Tc_printed = 6.3 * (0.42 + 0.58 * r_rho_Tc) / (0.85 + 0.15 * r_rho_Tc)
    d1_32, d2_32 = solve_gaps(32.0, L11, L22, L12, wD)
    r1_32, r2_32 = rho_clean(d1_32, 32.0), rho_clean(d2_32, 32.0)
    g_32 = 6.3 * (0.42 * r1_32 + 0.58 * r2_32) / (0.85 * r1_32 + 0.15 * r2_32)
    d1_325, d2_325 = solve_gaps(32.5, L11, L22, L12, wD)
    r1_325, r2_325 = rho_clean(d1_325, 32.5), rho_clean(d2_325, 32.5)
    g_325 = 6.3 * (0.42 * r1_325 + 0.58 * r2_325) / (0.85 * r1_325 + 0.15 * r2_325)

    print("\n[2] Two-gap model (Eq. 8 + Eq. 10, clean limit)")
    print(f"Tc (printed)      = {Tc:.6f} K")
    print(f"Tc (half-digit +) = {Tc_up:.6f} K")
    print(f"Tc (half-digit -) = {Tc_dn:.6f} K")
    print(f"Delta1(0.5 K) = {d1_0:.6f} meV, Delta2(0.5 K) = {d2_0:.6f} meV")
    print(f"Delta2/Delta1(Tc-) = {r_gap_Tc:.6f}, rho2/rho1(Tc-) = {r_rho_Tc:.6f}")
    print(f"gamma_lambda(Tc-) printed = {g_Tc_printed:.6f}")
    print(f"gamma_lambda(32.0 K) printed = {g_32:.6f}")
    print(f"gamma_lambda(32.5 K) printed = {g_325:.6f}")
    print(f"2*Delta1/(kB*33.7 K) = {2.0*d1_0/(KB_MEV_PER_K*33.7):.4f}, 2*Delta2/(kB*33.7 K) = {2.0*d2_0/(KB_MEV_PER_K*33.7):.4f}")
    print(f"2*Delta1/(kB*Tc)     = {2.0*d1_0/(KB_MEV_PER_K*Tc):.4f}, 2*Delta2/(kB*Tc)     = {2.0*d2_0/(KB_MEV_PER_K*Tc):.4f}")
    print(f"lambda_c^-2(0) = 3.0^2/18.9 = {9.0/18.9:.6f} um^-2")

    # 3. Embedded figure pixel measurements
    imgs = extract_jpegs(pdf_bytes)
    a5 = imgs[(1224, 1984)]
    a6 = imgs[(1248, 2008)]
    a8 = imgs[(1192, 2080)]

    print("\n[3] Fig. 5 dashed-line intercepts (T -> 0)")
    b5 = find_boxes(a5)
    dark5 = a5.mean(axis=2) < 60
    # 5A
    x0, x1, y0, y1 = b5[0]
    rt5a = [y0 + 3 + v for v in find_ticks_1d(dark5[y0 + 3:y1 - 2, x1 - 13:x1 - 6].sum(axis=1), 4)]
    my5a, by5a = np.polyfit(rt5a, [20.0, 15.0, 10.0, 5.0, 0.0], 1)
    sub5a = a5[y0 + 5:y1 - 5, x0 + 10:x0 + 60].astype(int)
    p5a = my5a * (np.median(np.where((sub5a[:, :, 0] > 180) & (sub5a[:, :, 2] > 150) & (sub5a[:, :, 1] < 100))[0]) + y0 + 5) + by5a
    b5a = my5a * (np.median(np.where((sub5a[:, :, 2] > 180) & (sub5a[:, :, 0] < 100) & (sub5a[:, :, 1] < 100))[0]) + y0 + 5) + by5a
    w5a = p5a / (p5a + b5a)
    print(f"5A: D1={p5a:.4f}, D2={b5a:.4f}, sum={p5a+b5a:.4f} um^-2, w_ab={w5a:.4f}")
    # 5B
    x0, x1, y0, y1 = b5[1]
    lt5b = [y0 + 3 + v for v in find_ticks_1d(dark5[y0 + 3:y1 - 2, x0 + 6:x0 + 13].sum(axis=1), 4)]
    my5b, by5b = np.polyfit(lt5b, [3.0, 2.0, 1.0, 0.0], 1)
    sub5b = a5[y0 + 5:y1 - 5, x0 + 10:x0 + 60].astype(int)
    p5b = my5b * (np.median(np.where((sub5b[:, :, 0] > 180) & (sub5b[:, :, 2] > 150) & (sub5b[:, :, 1] < 100))[0]) + y0 + 5) + by5b
    b5b = my5b * (np.median(np.where((sub5b[:, :, 2] > 180) & (sub5b[:, :, 0] < 100) & (sub5b[:, :, 1] < 100))[0]) + y0 + 5) + by5b
    w5b = p5b / (p5b + b5b)
    print(f"5B: D1={p5b:.4f}, D2={b5b:.4f}, sum={p5b+b5b:.4f} um^-2, w_ab,c={w5b:.4f}")

    print("\n[4] Fig. 6A gap curve (11-31 K)")
    x0, x1, y0, y1 = find_boxes(a6)[0]
    dark6 = a6.mean(axis=2) < 60
    rt6 = [y0 + 3 + v for v in find_ticks_1d(dark6[y0 + 3:y1 - 2, x1 - 13:x1 - 6].sum(axis=1), 4)]
    xt6 = [x0 + 3 + v for v in find_ticks_1d(dark6[y1 - 13:y1 - 6, x0 + 3:x1 - 2].sum(axis=0), 4)][:3]
    my6, by6 = np.polyfit(rt6, [4.0, 2.0], 1)
    mx6, bx6 = np.polyfit([float(x0)] + xt6, [0.0, 10.0, 20.0, 30.0], 1)
    diffs = []
    for T in range(11, 32):
        px = int(round((T - bx6) / mx6))
        col = a6[y0 + 5:y1 - 2, px, :].astype(int)
        ys = np.where((col[:, 0] > 180) & (col[:, 1] < 80) & (col[:, 2] < 80))[0] + y0 + 5
        d1_img = my6 * float(np.mean(ys)) + by6
        d1_mod = solve_gaps(T, L11, L22, L12, wD)[0]
        diffs.append((T, d1_mod, d1_img, d1_mod - d1_img))
    worst = max(diffs, key=lambda z: abs(z[3]))
    print(f"max |model-img| on 11-31 K: T={worst[0]} K, model={worst[1]:.4f}, img={worst[2]:.4f}, diff={worst[3]:+.4f} meV")
    print(f"T=31 K: model={diffs[-1][1]:.4f}, img={diffs[-1][2]:.4f} meV")
    last_red = None
    for px in range(int((32.0 - bx6) / mx6), int((34.5 - bx6) / mx6)):
        col = a6[y1 - 40:y1 - 5, px, :].astype(int)
        rm = (col[:, 0] > 150) & (col[:, 1] < 90) & (col[:, 2] < 90)
        if rm.any():
            last_red = (mx6 * px + bx6, my6 * (np.where(rm)[0].max() + y1 - 40) + by6)
    print(f"last red pixel above axis: T={last_red[0]:.3f} K, Delta1={last_red[1]:.4f} meV")

    print("\n[5] Fig. 8A anisotropy curve and rightmost red point")
    x0, x1, y0, y1 = find_boxes(a8)[0]
    dark8 = a8.mean(axis=2) < 60
    xt8 = [x0 + 3 + v for v in find_ticks_1d(dark8[y1 - 15:y1 - 5, x0 + 3:x1 - 2].sum(axis=0), 4)]
    yt8 = [y0 + 3 + v for v in find_ticks_1d(dark8[y0 + 3:y1 - 2, x0 + 5:x0 + 14].sum(axis=1), 4)]
    mx8, bx8 = np.polyfit([float(x0)] + xt8, [0.0, 10.0, 20.0, 30.0], 1)
    my8, by8 = np.polyfit(yt8, [6.0, 4.0, 2.0], 1)
    print(f"box=({x0},{x1},{y0},{y1}), y_top={my8*y0+by8:.4f}, y_bot={my8*y1+by8:.4f}")
    xr_min = int((32.5 - bx8) / mx8)
    sub8 = a8[y0 + 5:y1 - 5, xr_min:x1 - 5].astype(int)
    ry, rx = np.where((sub8[:, :, 0] > 180) & (sub8[:, :, 1] < 60) & (sub8[:, :, 2] < 60))
    cx = float(np.median(rx)) + xr_min
    cy = float(np.median(ry)) + y0 + 5
    print(f"rightmost red point center: px=({cx:.1f},{cy:.1f}) -> T={mx8*cx+bx8:.3f} K, gamma={my8*cy+by8:.4f}")
    for c in [1151, 1152, 1153, 1154]:
        col = a8[y0 + 1:y1, c, :].astype(int)
        nw = col.min(axis=1) < 235
        segs, in_s, s0 = [], False, 0
        for i, v in enumerate(nw):
            if v and not in_s:
                s0, in_s = i, True
            elif not v and in_s:
                segs.append((y0 + 1 + s0, y0 + i))
                in_s = False
        if in_s:
            segs.append((y0 + 1 + s0, y1 - 1))
        print(f"col {c}: {len(segs)} nonwhite segs -> {segs}")
    for gv in [3.237, 3.527]:
        row_y = int(round((gv - by8) / my8))
        print(f"gamma={gv} (row {row_y}): col 1152 RGB={tuple(int(v) for v in a8[row_y, 1152])}")

    curve_pts = []
    for px in range(x0 + 20, x1 - 20):
        T = mx8 * px + bx8
        col = a8[y0 + 20:y1 - 20, px, :].astype(int)
        bm = (col[:, 0] < 50) & (col[:, 1] < 50) & (col[:, 2] < 50)
        if bm.any():
            ys = np.where(bm)[0] + y0 + 20
            curve_pts.append((T, my8 * float(np.median(ys)) + by8))
    print(f"black curve endpoint: T={curve_pts[-1][0]:.3f} K, gamma={curve_pts[-1][1]:.4f}")
    print(f"black curve min gamma: {min(g for _, g in curve_pts):.4f}")

    res_print, res_norm, res_raw = [], [], []
    for T in range(11, 33):
        pts = [g for t, g in curve_pts if abs(t - T) < 0.08]
        if not pts:
            continue
        g_img = float(np.median(pts))
        d1, d2 = solve_gaps(T, L11, L22, L12, wD)
        r1, r2 = rho_clean(d1, T), rho_clean(d2, T)
        res_print.append(6.3 * (0.42 * r1 + 0.58 * r2) / (0.85 * r1 + 0.15 * r2) - g_img)
        res_norm.append(6.3 * (w5a * r1 + (1.0 - w5a) * r2) / (w5b * r1 + (1.0 - w5b) * r2) - g_img)
        res_raw.append((p5a * r1 + b5a * r2) / (p5b * r1 + b5b * r2) - g_img)
    print(f"RMS (n={len(res_print)}, 11-32 K):")
    print(f"  printed (0.42, 0.85; g0=6.3):       {np.sqrt(np.mean(np.square(res_print))):.5f}")
    print(f"  Fig. 5 norm ({w5a:.4f}, {w5b:.4f}; g0=6.3): {np.sqrt(np.mean(np.square(res_norm))):.5f}")
    print(f"  Fig. 5 raw intercepts:              {np.sqrt(np.mean(np.square(res_raw))):.5f}")
    print(f"gamma(Tc-) Fig. 5 norm: {6.3*(w5a+(1-w5a)*r_rho_Tc)/(w5b+(1-w5b)*r_rho_Tc):.4f}, lower bound: {6.3*w5a/w5b:.4f}")
    print(f"gamma(Tc-) Fig. 5 raw:  {(p5a+b5a*r_rho_Tc)/(p5b+b5b*r_rho_Tc):.4f}, lower bound: {p5a/p5b:.4f}")


if __name__ == "__main__":
    main()
