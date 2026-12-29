"""Independent verification of Meng et al. (2021), ESSD 13, 3239-3261 (legacy-74ab8ce7c8cf).

Pure Python 3 stdlib (zero author code executed):
- Exact rational checks for CE1, CE2, CE3, CE5, PC1, PC5, and integer SWD contract
- Pure-stdlib tiled PackBits float64 GeoTIFF decoder for V3 SM_2012_06.tif and SM_2012_07.tif
- Raw little-endian float32 decoder for V2 SM_2015_07.tif
- Horizontal adjacent |SM[r,c+1]-SM[r,c]| grouped by left column c mod 10
- June-to-July 2012 mask transition (including 4-neighbor interior count in June)
"""

import argparse
from fractions import Fraction as F
import math
import os
import struct


def solve_linear(mat, rhs):
    n = len(rhs)
    a = [row[:] + [rhs[i]] for i, row in enumerate(mat)]
    for col in range(n):
        piv = col
        while piv < n and a[piv][col] == 0:
            piv += 1
        a[col], a[piv] = a[piv], a[col]
        pv = a[col][col]
        a[col] = [x / pv for x in a[col]]
        for r in range(n):
            if r != col and a[r][col] != 0:
                fac = a[r][col]
                a[r] = [a[r][c] - fac * a[col][c] for c in range(n + 1)]
    return [a[i][n] for i in range(n)]


def ols(xs, ys):
    n = F(len(xs))
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    return slope, my - slope * mx


def packbits_decode(data):
    out = bytearray()
    i = 0
    n = len(data)
    while i < n:
        hdr = data[i]
        i += 1
        if hdr >= 128:
            hdr -= 256
        if 0 <= hdr <= 127:
            cnt = hdr + 1
            out.extend(data[i:i + cnt])
            i += cnt
        elif -127 <= hdr <= -1:
            cnt = 1 - hdr
            out.extend(data[i:i + 1] * cnt)
            i += 1
    return bytes(out)


def decode_v3_geotiff(path):
    """Minimal little-endian tiled PackBits float64 GeoTIFF decoder."""
    b = open(path, "rb").read()
    assert b[:2] == b"II"
    magic, ifd_off = struct.unpack_from("<HI", b, 2)
    assert magic == 42
    n_tags = struct.unpack_from("<H", b, ifd_off)[0]
    tags = {}
    for i in range(n_tags):
        tag, typ, cnt, val = struct.unpack_from("<HHII", b, ifd_off + 2 + 12 * i)
        tags[tag] = (typ, cnt, val)
    w = tags[256][2]
    h = tags[257][2]
    bps = tags[258][2]
    comp = tags[259][2]
    tw = tags[322][2]
    th = tags[323][2]
    sf = tags[339][2]
    assert bps == 64 and comp == 32773 and sf == 3
    has_nodata = 42113 in tags
    ntiles = tags[324][1]
    t_offs = struct.unpack_from(f"<{ntiles}I", b, tags[324][2])
    t_cnts = struct.unpack_from(f"<{ntiles}I", b, tags[325][2])
    scale = struct.unpack_from("<3d", b, tags[33550][2])
    tie = struct.unpack_from("<6d", b, tags[33922][2])
    tx = (w + tw - 1) // tw
    ty = (h + th - 1) // th
    assert tx * ty == ntiles
    grid = [[math.nan] * w for _ in range(h)]
    tile_floats = tw * th
    for idx in range(ntiles):
        raw = packbits_decode(b[t_offs[idx]:t_offs[idx] + t_cnts[idx]])
        vals = struct.unpack_from(f"<{tile_floats}d", raw, 0)
        ty_i, tx_i = divmod(idx, tx)
        r0, c0 = ty_i * th, tx_i * tw
        for rr in range(th):
            r = r0 + rr
            if r >= h:
                break
            row = grid[r]
            base = rr * tw
            cend = min(w, c0 + tw)
            row[c0:cend] = vals[base:base + (cend - c0)]
    return grid, {"w": w, "h": h, "scale": scale[:2], "origin": tie[3:5], "has_nodata_tag": has_nodata}


def decode_v2_raw_f32(path, h=709, w=1234):
    b = open(path, "rb").read()
    assert len(b) == h * w * 4
    vals = struct.unpack(f"<{h * w}f", b)
    return [list(vals[r * w:(r + 1) * w]) for r in range(h)], b[:4].hex()


def col_diff_mod10(grid, is_valid):
    sums = [0.0] * 10
    cnts = [0] * 10
    h = len(grid)
    w = len(grid[0])
    for r in range(h):
        row = grid[r]
        for c in range(w - 1):
            a, b = row[c], row[c + 1]
            if is_valid(a) and is_valid(b):
                m = c % 10
                sums[m] += abs(b - a)
                cnts[m] += 1
    return [sums[i] / cnts[i] for i in range(10)], cnts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rasters", default="", help="Optional directory containing downloaded sample rasters")
    args = ap.parse_args()

    print("== 1. CE1: Linear rescaling Eqs. (1)-(2) ==")
    xs = [F("0.17"), F("0.25"), F("0.33")]
    mu = sum(xs) / F(3)
    sd = F("0.08")
    assert sum((x - mu) ** 2 for x in xs) / F(2) == sd ** 2
    c_ols = F(1)
    c_eq2 = sd * sd
    y_eq1 = [mu - (y + mu) * c_ols for y in xs]
    y_eq12 = [mu - (y + mu) * c_eq2 for y in xs]
    mean_12 = sum(y_eq12) / F(3)
    sd_12 = math.sqrt(float(sum((y - mean_12) ** 2 for y in y_eq12) / F(2)))
    cov_12 = sum((x - mu) * (y - mean_12) for x, y in zip(xs, y_eq12))
    corr_12 = float(cov_12) / (2.0 * float(sd) * sd_12)
    print(f"  C_OLS={float(c_ols):.4f}, C_Eq2={float(c_eq2):.4f}, gain_ratio={float(c_ols/c_eq2):.2f}")
    print(f"  Eq1(C=1): {[float(v) for v in y_eq1]}, mean={float(sum(y_eq1)/3):.4f}")
    print(f"  Eq1+2: {[round(float(v), 6) for v in y_eq12]}, mean={float(mean_12):.4f}, sd={sd_12:.6f}, corr={corr_12:.1f}")
    print(f"  2-hop OLS (rho=0.8): sd_ratio={0.8*0.8:.2f}, var_ratio={(0.8**4):.4f}")

    print("\n== 2. CE2: Filtering & unit conventions ==")
    ts = [F(t) for t in range(-5, 6)]
    xtx = [[sum(t ** (j + k) for t in ts) for k in range(5)] for j in range(5)]
    row0 = solve_linear(xtx, [F(1)] + [F(0)] * 4)
    sg_w = [sum(row0[k] * (t ** k) for k in range(5)) for t in ts]
    print(f"  11-pt deg-4 SG weights (/429): {[int(w * 429) for w in sg_w]}")
    q11 = [t ** 2 for t in ts]
    q5 = [F(t ** 2) for t in range(-2, 3)]
    k5 = [F(v, 10) for v in (1, 2, 4, 2, 1)]
    print(f"  f(t)=t^2 at t=0: SG={float(sum(w*y for w,y in zip(sg_w,q11))):.1f}, "
          f"tent5={float(sum(w*y for w,y in zip(k5,q5))):.2f}, shift1=1.0")
    print(f"  4500 m lapse: per-m={4500*0.006:.3f} degC, per-km={4.5*0.006:.3f} degC")
    print(f"  A1 conv: (60/100)*(25/100)*(1.30/1.00)={float(F(60,100)*F(25,100)*F('1.30')):.3f} (=19.5%), unscaled=1950")

    print("\n== 3. CE3: Synthetic zero-padded TVDI & 5x5 replacement ==")
    ndvi_all = [F(k, 100) for k in range(100)]
    ndvi_pop, td_pop, tw_pop, td_all, tw_all = [], [], [], [], []
    for k, nv in enumerate(ndvi_all):
        if 5 <= k <= 84:
            td, tw = F(320) - 20 * nv, F(290) - 5 * nv
            ndvi_pop.append(nv); td_pop.append(td); tw_pop.append(tw)
            td_all.append(td); tw_all.append(tw)
        else:
            td_all.append(F(0)); tw_all.append(F(0))
    b1r, a1r = ols(ndvi_pop, td_pop)
    b2r, a2r = ols(ndvi_pop, tw_pop)
    b1p, a1p = ols(ndvi_all, td_all)
    b2p, a2p = ols(ndvi_all, tw_all)
    nv_t, ts_t = F(7, 10), F(295)
    tvdi_r = (ts_t - (a2r + b2r * nv_t)) / ((a1r + b1r * nv_t) - (a2r + b2r * nv_t))
    tvdi_p = (ts_t - (a2p + b2p * nv_t)) / ((a1p + b1p * nv_t) - (a2p + b2p * nv_t))
    print(f"  TVDI ref={tvdi_r} ({float(tvdi_r):.4f}), padded={tvdi_p} ({float(tvdi_p):.4f})")
    print(f"  dry_slope_ratio={float(b1p/b1r):.2f}, wet_slope_ratio={float(b2p/b2r):.2f}")

    w_blk = [F(1) - F(1, 20)] + [F(1) - F(13, 20)] * 24
    mean_w = sum(w_blk) / F(25)
    sm_raw = [F(35) * w / mean_w for w in w_blk]
    valid_sm = [s for s in sm_raw if 0 <= s <= 60]
    m_valid = sum(valid_sm) / F(len(valid_sm))
    sm_rep = [m_valid if (s > 60 or s < 0) else s for s in sm_raw]
    mean_rep = sum(sm_rep) / F(25)
    print(f"  5x5 raw mean={float(sum(sm_raw)/25):.4f}%, wet={float(sm_raw[0]):.4f}%, "
          f"replaced mean={float(mean_rep):.4f}% (diff={mean_rep - 35} = {float(mean_rep-35):.4f} pp)")

    print("\n== 4. CE5 & controls: Fig. 3, Fig. 4, PC1, PC5, integer SWD ==")
    for panel, a, b, db, bias in [
        ("a", "0.727", "0.03", "0.005", "-0.057"),
        ("b", "0.766", "0.027", "0.0005", "-0.063"),
        ("c", "0.896", "0.01", "0.005", "-0.027"),
    ]:
        a, b, db, bias = map(F, (a, b, db, bias))
        da = dbias = F("0.0005")
        xn = (b - bias) / (1 - a)
        xl = ((b - db) - (bias + dbias)) / (1 - (a - da))
        xh = ((b + db) - (bias - dbias)) / (1 - (a + da))
        print(f"  Fig.3{panel} xbar={float(xn):.4f} [{float(xl):.4f}, {float(xh):.4f}]")
    for name, b_s, u_s in [("monthly", -0.057, 0.056), ("seasonal", -0.063, 0.036), ("annual", -0.027, 0.048)]:
        print(f"  {name:8s} implied RMSE={math.sqrt(b_s**2 + u_s**2):.6f}")
    A_s = [F(v, 100) for v in (50, 54, 56, 58, 60)]
    B_s = [F(v, 100) for v in (50, 54, 56, 84, 86)]
    print(f"  Fig.4 synthetic medians=({float(A_s[2]):.2f},{float(B_s[2]):.2f}), "
          f"means=({float(sum(A_s)/5):.3f},{float(sum(B_s)/5):.3f})")
    print(f"  PC1 grid: {int((F('135.15')-F('73.45'))/F('0.05'))}x{int((F('53.55')-F('18.10'))/F('0.05'))}=874906, "
          f"V2 f32={874906*4} B")
    # Integer SWD contract example
    fine = [3000, 5000]
    coarse = sum(fine) // 2
    floored = [2500 * (10000 - a) // (10000 - coarse) for a in fine]
    print(f"  SWD int: positive={2500*(10000-3000)//(10000-5000)}, floored={floored}, mean={sum(floored)/2:.1f}")

    if args.rasters:
        print("\n== 5. CE4: Direct decode of downloaded Zenodo rasters ==")
        p06 = os.path.join(args.rasters, "SM_2012_06.tif")
        p07 = os.path.join(args.rasters, "SM_2012_07.tif")
        pv2 = os.path.join(args.rasters, "v2_SM_2015_07.tif")
        g06, m06 = decode_v3_geotiff(p06)
        g07, m07 = decode_v3_geotiff(p07)
        print(f"  V3 2012-06 meta={m06}")
        print(f"  V3 2012-07 meta={m07}")

        def stats_v3(g):
            vals = [v for row in g for v in row if math.isfinite(v)]
            pos = sum(1 for v in vals if v > 0)
            gt60 = sum(1 for v in vals if v > 0.60)
            return len(vals), pos, sum(vals) / len(vals), gt60, max(vals)

        n06, pos06, mu06, gt06, mx06 = stats_v3(g06)
        n07, pos07, mu07, gt07, mx07 = stats_v3(g07)
        print(f"  V3 2012-06: finite={n06}, pos={pos06}, mean={mu06:.6f}, >0.60={gt06}, max={mx06:.6f}")
        print(f"  V3 2012-07: finite={n07}, pos={pos07}, mean={mu07:.6f}, >0.60={gt07}, max={mx07:.6f}")
        print(f"  delta finite={n07-n06} ({100*(n07-n06)/n06:+.2f}%), mean_rel={100*(mu07/mu06-1):+.2f}%")

        # Track June->July transitions
        lost = gained = lost_interior = 0
        h, w = len(g06), len(g06[0])
        for r in range(h):
            for c in range(w):
                f6 = math.isfinite(g06[r][c])
                f7 = math.isfinite(g07[r][c])
                if f6 and not f7:
                    lost += 1
                    if 0 < r < h - 1 and 0 < c < w - 1:
                        if (math.isfinite(g06[r-1][c]) and math.isfinite(g06[r+1][c])
                                and math.isfinite(g06[r][c-1]) and math.isfinite(g06[r][c+1])):
                            lost_interior += 1
                elif not f6 and f7:
                    gained += 1
        print(f"  transition: lost={lost}, gained={gained}, lost_interior={lost_interior} ({100*lost_interior/lost:.1f}%)")

        d06, _ = col_diff_mod10(g06, math.isfinite)
        d07, _ = col_diff_mod10(g07, math.isfinite)
        r06 = ((d06[0] + d06[5]) / 2) / (sum(v for i, v in enumerate(d06) if i not in (0, 5)) / 8)
        r07 = (sum(d07[0::2]) / 5) / (sum(d07[1::2]) / 5)
        print(f"  V3 2012-06 col_diff={[round(v, 5) for v in d06]}, (0,5)/rest={r06:.2f}")
        print(f"  V3 2012-07 col_diff={[round(v, 5) for v in d07]}, even/odd={r07:.2f}")

        gv2, hdr4 = decode_v2_raw_f32(pv2)
        z_cnt = neg_cnt = pos_cnt = m999 = 0
        pos_sum = 0.0
        for row in gv2:
            for v in row:
                if v == 0.0:
                    z_cnt += 1
                elif v == -999.0:
                    m999 += 1
                elif v < 0.0:
                    neg_cnt += 1
                else:
                    pos_cnt += 1
                    pos_sum += v
        print(f"  V2 2015-07: first4hex={hdr4}, zeros={z_cnt}, neg={neg_cnt}, -999={m999}, "
              f"pos={pos_cnt}, pos_mean={pos_sum/pos_cnt:.6f}")
        dv2, _ = col_diff_mod10(gv2, lambda x: x > 0.0)
        ev2 = sum(dv2[0::2]) / 5
        ov2 = sum(dv2[1::2]) / 5
        print(f"  V2 2015-07 col_diff={[round(v, 5) for v in dv2]}, even={ev2:.6f}, odd={ov2:.6f}, ratio={ev2/ov2:.2f}")


if __name__ == "__main__":
    main()
