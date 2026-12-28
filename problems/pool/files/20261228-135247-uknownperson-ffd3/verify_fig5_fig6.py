#!/usr/bin/env python3
"""Independent verification of Fig. 5b, Fig. 6a/6b/6c, and Eq. (4) in:
Gardiya Weligamage et al. (2026), Hydrol. Earth Syst. Sci. 30, 4057-4074,
https://doi.org/10.5194/hess-30-4057-2026

Usage: python3 verify_fig5_fig6.py path/to/hess-30-4057-2026.pdf
Dependencies: Python stdlib + numpy + Pillow. Zero bare assert statements.
"""
from collections import deque
from fractions import Fraction as F
import hashlib
import math
from pathlib import Path
import re
import statistics
import sys
import zlib
import numpy as np
from PIL import Image

SITES = [
    ("CapeTribulation",       np.array([27, 22, 151])),
    ("CowBay",                np.array([0, 0, 255])),
    ("Tumbarumba",            np.array([26, 128, 224])),
    ("RobsonCreek",           np.array([134, 206, 250])),
    ("Litchfield",            np.array([0, 179, 179])),
    ("HowardSprings",         np.array([44, 139, 85])),
    ("WombatStateForest",     np.array([0, 255, 0])),
    ("Samford",               np.array([50, 204, 50])),
    ("CumberlandPlain",       np.array([152, 204, 50])),
    ("DalyUncleared",         np.array([255, 255, 0])),
    ("DryRiver",              np.array([255, 214, 0])),
    ("Gingin",                np.array([204, 140, 0])),
    ("Ridgefield",            np.array([255, 139, 0])),
    ("Yanco",                 np.array([255, 128, 153])),
    ("SturtPlains",           np.array([240, 51, 102])),
    ("GreatWesternWoodlands", np.array([255, 0, 0])),
    ("Calperum",              np.array([204, 0, 0])),
]


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def unfilter_png(dec, w, h, bpp=3):
    stride = w * bpp
    out = np.zeros((h, stride), dtype=np.uint8)
    raw = np.frombuffer(dec, dtype=np.uint8).reshape(h, stride + 1)
    for y in range(h):
        ft = raw[y, 0]
        row = raw[y, 1:].astype(np.int32)
        prev = out[y - 1].astype(np.int32) if y > 0 else np.zeros(stride, dtype=np.int32)
        if ft == 0:
            res = row
        elif ft == 1:
            res = np.zeros(stride, dtype=np.int32)
            for i in range(stride):
                res[i] = (row[i] + (res[i - bpp] if i >= bpp else 0)) & 255
        elif ft == 2:
            res = (row + prev) & 255
        elif ft == 3:
            res = np.zeros(stride, dtype=np.int32)
            for i in range(stride):
                a = res[i - bpp] if i >= bpp else 0
                res[i] = (row[i] + ((a + prev[i]) >> 1)) & 255
        elif ft == 4:
            res = np.zeros(stride, dtype=np.int32)
            for i in range(stride):
                a = res[i - bpp] if i >= bpp else 0
                b = prev[i]
                c = prev[i - bpp] if i >= bpp else 0
                p = a + b - c
                pa, pb, pc = abs(p - a), abs(p - b), abs(p - c)
                pr = a if (pa <= pb and pa <= pc) else (b if pb <= pc else c)
                res[i] = (row[i] + pr) & 255
        else:
            raise ValueError(f"Unknown PNG filter {ft}")
        out[y] = res.astype(np.uint8)
    return out.reshape(h, w, bpp)


def extract_pdf_rgb(pdf_bytes, oid, w, h):
    pat = rf"\b{oid}\s+0\s+obj\s*<<(.*?)>>\s*stream\r?\n".encode()
    m = re.search(pat, pdf_bytes, re.S)
    check(m is not None, f"PDF object {oid} not found")
    end = pdf_bytes.find(b"endstream", m.end())
    dec = zlib.decompress(pdf_bytes[m.end():end].strip(b"\r\n"))
    arr = unfilter_png(dec, w, h, 3)
    return arr


def dilate_bool(mask, r=1):
    H, W = mask.shape
    out = np.zeros_like(mask)
    for dy in range(-r, r + 1):
        for dx in range(-r, r + 1):
            ys0, ys1 = max(0, -dy), min(H, H - dy)
            xs0, xs1 = max(0, -dx), min(W, W - dx)
            out[ys0 + dy:ys1 + dy, xs0 + dx:xs1 + dx] |= mask[ys0:ys1, xs0:xs1]
    return out


def connected_boxes(raw_mask, dilate_r, y0, x0, min_raw_area=40):
    merged = dilate_bool(raw_mask, r=dilate_r)
    H, W = merged.shape
    vis = np.zeros_like(merged, dtype=bool)
    comps = []
    for r in range(H):
        for c in range(W):
            if merged[r, c] and not vis[r, c]:
                q = deque([(r, c)])
                vis[r, c] = True
                pts = []
                while q:
                    cr, cc = q.popleft()
                    if raw_mask[cr, cc]:
                        pts.append((cr, cc))
                    for dr in (-1, 0, 1):
                        for dc in (-1, 0, 1):
                            nr, nc = cr + dr, cc + dc
                            if 0 <= nr < H and 0 <= nc < W and merged[nr, nc] and not vis[nr, nc]:
                                vis[nr, nc] = True
                                q.append((nr, nc))
                if len(pts) >= min_raw_area:
                    arr = np.array(pts)
                    rmin, rmax = int(y0 + arr[:, 0].min()), int(y0 + arr[:, 0].max())
                    cmin, cmax = int(x0 + arr[:, 1].min()), int(x0 + arr[:, 1].max())
                    bw, bh = cmax - cmin + 1, rmax - rmin + 1
                    top_n = int((y0 + arr[:, 0] < rmin + 0.4 * bh).sum())
                    bot_n = int((y0 + arr[:, 0] > rmin + 0.6 * bh).sum())
                    comps.append({
                        "bw": bw, "bh": bh,
                        "cx": 0.5 * (cmin + cmax), "cy": 0.5 * (rmin + rmax),
                        "ratio": top_n / max(bot_n, 1),
                    })
    return comps


def make_templates(bw_sq, bw_tri, bh_tri):
    sq = np.zeros((bw_sq, bw_sq), dtype=np.float32)
    sq[:3, :] = 1; sq[-3:, :] = 1; sq[:, :3] = 1; sq[:, -3:] = 1
    tri = np.zeros((bh_tri, bw_tri), dtype=np.float32)
    tri[-3:, :] = 1
    for y in range(bh_tri):
        half = (y / (bh_tri - 1)) * ((bw_tri - 1) / 2.0)
        cx = (bw_tri - 1) / 2.0
        xl, xr = int(round(cx - half)), int(round(cx + half))
        for dx in range(-1, 2):
            if 0 <= xl + dx < bw_tri:
                tri[y, xl + dx] = 1
            if 0 <= xr + dx < bw_tri:
                tri[y, xr + dx] = 1
    return tri, sq


def match_best(mf, tmpl, y0, x0, xl, xr, yt, yb, vmax, exclude=None):
    th, tw = tmpl.shape
    H, W = mf.shape
    ys, xs = np.where(mf > 0.5)
    rlo, rhi = max(0, int(ys.min()) - 4), min(H - th, int(ys.max()) - th + 5)
    clo, chi = max(0, int(xs.min()) - 4), min(W - tw, int(xs.max()) - tw + 5)
    best_sc, best_pos = -1.0, (0, 0)
    tsum = float(tmpl.sum())
    for r in range(rlo, rhi + 1):
        for c in range(clo, chi + 1):
            if exclude is not None and abs(r - exclude[0]) < 8 and abs(c - exclude[1]) < 8:
                continue
            sc = float((mf[r:r + th, c:c + tw] * tmpl).sum()) / tsum
            if sc > best_sc:
                best_sc, best_pos = sc, (r, c)
    cy = y0 + best_pos[0] + (th - 1) / 2.0
    cx = x0 + best_pos[1] + (tw - 1) / 2.0
    return (cx - xl) / (xr - xl) * vmax, (yb - cy) / (yb - yt) * vmax, best_sc, best_pos


def extract_panel(img, xl, xr, yt, yb, vmax, leg_box, tri_sz, sq_sz, tol=30.0):
    x0, x1 = int(xl) + 2, int(xr) + 16
    y0, y1 = int(yt) - 16, int(yb) - 2
    sub = img[y0:y1, x0:x1]
    lx0, lx1, ly0, ly1 = leg_box
    in_leg = np.zeros(sub.shape[:2], dtype=bool)
    in_leg[max(0, ly0 - y0):max(0, ly1 - y0), max(0, lx0 - x0):max(0, lx1 - x0)] = True
    tri_t, sq_t = make_templates(sq_sz, tri_sz[0], tri_sz[1])
    tri_res, sq_res = [], []
    for sname, rgb in SITES:
        mask = (np.linalg.norm(sub - rgb[None, None, :], axis=2) < tol) & (~in_leg)
        comps = connected_boxes(mask, 1, y0, x0)
        if len(comps) != 2:
            comps = connected_boxes(mask, 2, y0, x0)
        if len(comps) == 2 and all(c["bw"] <= 34 and c["bh"] <= 30 for c in comps):
            c0, c1 = sorted(comps, key=lambda c: c["ratio"])
            tri_res.append((sname, (c0["cx"] - xl) / (xr - xl) * vmax, (yb - c0["cy"]) / (yb - yt) * vmax))
            sq_res.append((sname, (c1["cx"] - xl) / (xr - xl) * vmax, (yb - c1["cy"]) / (yb - yt) * vmax))
        else:
            mf = mask.astype(np.float32)
            tx1, ty1, ts1, tp1 = match_best(mf, tri_t, y0, x0, xl, xr, yt, yb, vmax)
            mr1 = mf.copy()
            r0, c0 = tp1
            mr1[r0:r0 + tri_t.shape[0], c0:c0 + tri_t.shape[1]] *= (1.0 - dilate_bool(tri_t > 0, 1).astype(np.float32))
            sx1, sy1, ss1, _ = match_best(mr1, sq_t, y0, x0, xl, xr, yt, yb, vmax)
            sx2, sy2, ss2, sp2 = match_best(mf, sq_t, y0, x0, xl, xr, yt, yb, vmax)
            mr2 = mf.copy()
            sr0, sc0 = sp2
            mr2[sr0:sr0 + sq_t.shape[0], sc0:sc0 + sq_t.shape[1]] *= (1.0 - dilate_bool(sq_t > 0, 1).astype(np.float32))
            tx2, ty2, ts2, _ = match_best(mr2, tri_t, y0, x0, xl, xr, yt, yb, vmax)
            if ts2 + ss2 > ts1 + ss1:
                tx1, ty1, sx1, sy1 = tx2, ty2, sx2, sy2
            tri_res.append((sname, tx1, ty1))
            sq_res.append((sname, sx1, sy1))
    return tri_res, sq_res


def nse_float(obs, sim):
    mu = statistics.mean(obs)
    sse = sum((o - s) ** 2 for o, s in zip(obs, sim))
    sst = sum((o - mu) ** 2 for o in obs)
    return 1.0 - sse / sst, sse, sst


def nse_exact(obs, sim):
    mu = F(sum(obs), len(obs))
    sse = sum((F(o) - F(s)) ** 2 for o, s in zip(obs, sim))
    sst = sum((F(o) - mu) ** 2 for o in obs)
    return F(1) - sse / sst, sse, sst


def nse_outer_bounds(obs, sim, eps):
    sse_max = sum((abs(o - s) + 2.0 * eps) ** 2 for o, s in zip(obs, sim))
    sse_min = sum(max(0.0, abs(o - s) - 2.0 * eps) ** 2 for o, s in zip(obs, sim))
    mu = statistics.mean(obs)
    norm_o = math.sqrt(sum((o - mu) ** 2 for o in obs))
    return 1.0 - sse_max / ((norm_o - math.sqrt(len(obs)) * eps) ** 2), 1.0 - sse_min / ((norm_o + math.sqrt(len(obs)) * eps) ** 2)


def main():
    check(len(sys.argv) == 2, "Usage: python3 verify_fig5_fig6.py path/to/hess-30-4057-2026.pdf")
    pdf_bytes = Path(sys.argv[1]).read_bytes()
    print(f"PDF bytes={len(pdf_bytes)}, SHA-256={hashlib.sha256(pdf_bytes).hexdigest()}")

    arr6 = extract_pdf_rgb(pdf_bytes, 249, 2067, 2254).astype(np.float32)
    arr5 = extract_pdf_rgb(pdf_bytes, 243, 2067, 852).astype(np.float32)
    print(f"Obj 249 (Fig. 6) shape={arr6.shape}, raw RGB SHA-256={hashlib.sha256(arr6.astype(np.uint8).tobytes()).hexdigest()}")
    print(f"Obj 243 (Fig. 5) shape={arr5.shape}, raw RGB SHA-256={hashlib.sha256(arr5.astype(np.uint8).tobytes()).hexdigest()}")

    print("\n=== 1. Fig. 6 Native-Pixel Verification ===")
    for name, args, printed in [
        ("6a CV_monthly (control)", (163.56, 987.50, 131.00, 955.52, 1.5, (160, 460, 130, 310), (26, 22), 19), (0.59, 0.18)),
        ("6b WS",                   (163.78, 977.00, 1265.00, 2077.86, 1.0, (160, 420, 1260, 1410), (27, 24), 20), (0.10, -5.29)),
        ("6c AAP",                  (1237.00, 2059.50, 1253.50, 2076.53, 1.0, (1235, 1500, 1250, 1400), (29, 25), 22), (0.49, -0.02)),
    ]:
        tri, sq = extract_panel(arr6, *args)
        nc, ssec, sstc = nse_float([t[1] for t in tri], [t[2] for t in tri])
        nm, ssem, sstm = nse_float([s[1] for s in sq], [s[2] for s in sq])
        c10 = nse_outer_bounds([t[1] for t in tri], [t[2] for t in tri], 0.01)
        m10 = nse_outer_bounds([s[1] for s in sq], [s[2] for s in sq], 0.01)
        print(f"{name}: TRI={nc:+.4f} (SSE={ssec:.4f}, SStot={sstc:.4f}, +/-0.01=[{c10[0]:+.4f},{c10[1]:+.4f}]) vs printed {printed[0]:+.2f}")
        print(f"{'':23s} SQ={nm:+.4f} (SSE={ssem:.4f}, SStot={sstm:.4f}, +/-0.01=[{m10[0]:+.4f},{m10[1]:+.4f}]) vs printed {printed[1]:+.2f}")
        if name.startswith("6b"):
            check(0.10 < c10[0] and -5.29 < m10[0], "Fig. 6b strictly excludes printed (+0.10, -5.29)")
            imp = (1.0 - (-5.29)) * sstm
            print(f"  6b MODIS implied SSE(-5.29)={imp:.4f} vs pixel SSE={ssem:.4f} ({imp / ssem:.2f}x); max|dx|={max(abs(s[1]-s[2]) for s in sq):.4f}")
        if name.startswith("6c"):
            c05 = nse_outer_bounds([t[1] for t in tri], [t[2] for t in tri], 0.005)
            m05 = nse_outer_bounds([s[1] for s in sq], [s[2] for s in sq], 0.005)
            check(0.49 > c05[1] and -0.02 < m05[0], "Fig. 6c strictly excludes printed (+0.49, -0.02) at +/-0.005")
            print(f"  6c +/-0.005 bounds: CMR=[{c05[0]:+.4f},{c05[1]:+.4f}], MOD=[{m05[0]:+.4f},{m05[1]:+.4f}]; gap={nc-nm:+.4f} vs printed +0.51")

    print("\n=== 2. Fig. 5b TSP Exact Rational NSE & Circularity ===")
    tsp = [
        ("CapeTribulation", 1, 1, 11), ("CowBay", 1, 1, 11), ("Tumbarumba", 1, 1, 1),
        ("RobsonCreek", 2, 12, 10), ("Litchfield", 3, 3, 1), ("HowardSprings", 3, 1, 1),
        ("WombatStateForest", 12, 1, 1), ("Samford", 12, 1, 3), ("CumberlandPlain", 2, 1, 1),
        ("DalyUncleared", 3, 12, 1), ("DryRiver", 3, 3, 3), ("Gingin", 11, 12, 10),
        ("Ridgefield", 9, 10, 9), ("Yanco", 11, 10, 9), ("SturtPlains", 3, 3, 3),
        ("GreatWesternWoodlands", 2, 12, 6), ("Calperum", 12, 12, 7),
    ]
    wy = lambda m, start: ((m - start) % 12) + 1
    cdist = lambda a, b: min(abs(a - b), 12 - abs(a - b))
    offs = [cdist(r[1], r[2]) for r in tsp]
    check(offs.count(0) == 7 and offs.count(1) == 6, "CMRSET circular offset counts (Sec. 3.2)")
    nc5, ssec5, sst5 = nse_exact([wy(r[1], 5) for r in tsp], [wy(r[2], 5) for r in tsp])
    nm5, ssem5, _ = nse_exact([wy(r[1], 5) for r in tsp], [wy(r[3], 5) for r in tsp])
    nc1, _, _ = nse_exact([wy(r[1], 1) for r in tsp], [wy(r[2], 1) for r in tsp])
    nm1, _, _ = nse_exact([wy(r[1], 1) for r in tsp], [wy(r[3], 1) for r in tsp])
    rot_c = [float(nse_exact([wy(r[1], s) for r in tsp], [wy(r[2], s) for r in tsp])[0]) for s in range(1, 13)]
    rot_m = [float(nse_exact([wy(r[1], s) for r in tsp], [wy(r[3], s) for r in tsp])[0]) for s in range(1, 13)]
    ang = lambda m: 2.0 * math.pi * (m - 1) / 12.0
    ox, oy = [math.cos(ang(r[1])) for r in tsp], [math.sin(ang(r[1])) for r in tsp]
    mox, moy = statistics.mean(ox), statistics.mean(oy)
    sst_c = sum((x - mox) ** 2 + (y - moy) ** 2 for x, y in zip(ox, oy))
    ssec_c = sum((math.cos(ang(r[1])) - math.cos(ang(r[2]))) ** 2 + (math.sin(ang(r[1])) - math.sin(ang(r[2]))) ** 2 for r in tsp)
    ssem_c = sum((math.cos(ang(r[1])) - math.cos(ang(r[3]))) ** 2 + (math.sin(ang(r[1])) - math.sin(ang(r[3]))) ** 2 for r in tsp)
    print(f"May=1..Apr=12 exact: CMR={nc5}={float(nc5):+.4f} (SSE={ssec5}, SStot={sst5}) vs +0.52; MOD={nm5}={float(nm5):+.4f} (SSE={ssem5}) vs -1.44")
    print(f"Jan=1..Dec=12 exact: CMR={float(nc1):+.4f}, MOD={float(nm1):+.4f} (reversed={nc1 < nm1})")
    print(f"12-rotation span: CMR=[{min(rot_c):+.3f}, {max(rot_c):+.3f}], MOD=[{min(rot_m):+.3f}, {max(rot_m):+.3f}]")
    print(f"Circular chord NSE: CMR={1 - ssec_c/sst_c:+.4f}, MOD={1 - ssem_c/sst_c:+.4f}")

    print("\n=== 3. Eq. (4) AAP Synthetic Crossing Witness ===")
    eps = 1e-9
    e, a = [eps, 2.0], [2.0, eps]
    mp, ma = statistics.mean(e), statistics.mean(a)
    en, an = [x / mp for x in e], [x / ma for x in a]
    n4 = 0.5 * (abs(en[0] - an[0]) + abs(en[1] - an[1]))
    d4 = 0.5 * (max(en[0], an[0]) + max(en[1], an[1]))
    d0, d1 = en[0] - an[0], en[1] - an[1]
    area = 0.5 * (d0 * d0 + d1 * d1) / (abs(d0) + abs(d1))
    mid = 0.25 * (en[0] + en[1] + an[0] + an[1])
    print(f"E=[0,2], A=[2,0]: Eq.(4)={n4/d4:.4f}, exact={area/(mid+0.5*area):.4f}, bias={((n4/d4)/(area/(mid+0.5*area))-1)*100:+.2f}%")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
