"""Interval branch-and-bound outside the height cube [0.625, 1.25]^3 (same family and slices as bb.py).

Monotonicity: every layer (i, j, m) has height z = sum_k mu_k h_k with all mu_k of one sign, so each
pair distance is non-decreasing in every step height h_k, and A6, A12 are non-increasing in every h_k.
For the set K of steps with h_k >= H (= 1.25):
  A6(u, h)  <= A6(u, h_{-K}, h_K = H),
  A12(u, h) >= sum of the terms with mu_k = 0 for k in K   (they do not depend on h_K),
so E* = -A6^2 / (2 A12) >= -A6up^2 / (2 A12lo), a bound in (u, h_{-K}) only, h_{-K} in [HMIN, H].
The A12 terms with mu_K = 0 are obtained by evaluating cert5 at h_K = 2^20: every layer with mu_K != 0
then has |z| >= 2^20 > ZMAX and is dropped from the sums (dropping non-negative terms keeps a lower bound).
Region K = {} : h in [HMIN, H]^3 minus [0.625, H]^3.
Usage: python comp_bb.py SLICE NPROC OUT.json [TLIMIT]
"""
import sys, json, time, itertools
import numpy as np
from multiprocessing import Pool
from bb import SITE, T1, T2, family, in_F, split
from cert import dn, up

H = 1.25
HMIN = 0.125
BIG = 2.0 ** 20
HW_MIN = 1 / 2 ** 12
TARGET = T2
_st = _par = None

def init(slice_):
    global _st, _par
    from cert5 import Setup
    _st = Setup(P=8.0)
    _par = family(SITE[slice_[0]], SITE[slice_[1]])

def sums(st, par, qc, hw):
    """Enclosures over the box of A6 (upper: a6 + eps6) and A12 (lower: a12 - eps12) per atom, at scale 1.
    Same term sets and tail bounds as cert5.evaluate (self layer, near layers by direct sums with the
    in-plane tail bound, far layers by the mean field with the Poisson correction, |z| > ZMAX remainder),
    without derivatives."""
    from cert import iadd, iscale, isq, isum, ipm, irecip_pos, int_grid, fourier_corr, SELF6, SELF12, PI_S3
    from cert2 import pows
    from cert5 import layers
    qc = np.asarray(qc, float); hw = np.asarray(hw, float)
    A, v0, zr, near, far, cz_lo = layers(st, par, qc, hw)
    rem = 2 * (st.ZMAX ** -4 + st.ZMAX ** -3 / (3 * cz_lo))
    eps6 = 9 * 2 * PI_S3[1] * rem * (1 + 1e-9); eps12 = 0.0
    U = [(np.float64(3 * SELF6[0]), np.float64(3 * SELF6[1]))]; W = [(np.float64(3 * SELF12[0]), np.float64(3 * SELF12[1]))]
    An = A[near]; vn = v0[near]; ng = len(An)
    if ng:
        xc = vn[:, 0] - np.floor(vn[:, 0]); yc = vn[:, 1] - np.floor(vn[:, 1])
        ry = np.abs(An[:, 1, :]) @ hw; rzn = np.abs(An[:, 2, :]) @ hw
        rU = np.abs(An[:, 0, :] + An[:, 1, :] / 2) @ hw
        dlat = up(np.sqrt(rU * rU + 0.75 * ry * ry) * (1 + 1e-12))
        assert dlat.max() < 10
        ag, bg, r2g = int_grid(st.P + 12)
        XA = []; YB = []; gid = []
        for gi in range(ng):
            R = st.P + dlat[gi] + 1.75
            k = np.searchsorted(r2g, R * R, side="right")
            a = ag[:k] + xc[gi]; b = bg[:k] + yc[gi]
            keep = (a * a + a * b + b * b) <= (st.P + dlat[gi]) ** 2 * (1 + 1e-12) + 1e-12
            XA.append(a[keep]); YB.append(b[keep]); gid.append(np.full(int(keep.sum()), gi))
        a = np.concatenate(XA); b = np.concatenate(YB); gid = np.concatenate(gid)
        TINY = 2e-14
        ur = up(rU * (1 + 1e-15))[gid] + TINY; vr = ry[gid] + TINY
        zcg = vn[gid, 2]; zrg = rzn[gid] + TINY
        uc = a + b / 2
        uI = (dn(uc - ur), up(uc + ur)); vI = (dn(b - vr), up(b + vr)); zI = (dn(zcg - zrg), up(zcg + zrg))
        Q = iadd(iadd(isq(uI), iscale(0.75, isq(vI))), isq(zI))
        if not np.all(Q[0] > 0):
            return np.inf, 0.0
        rQ = pows(Q)
        U.append(isum(rQ[0])); W.append(isum(rQ[3]))
        eps6 += ng * st.t6
    zcf = v0[far, 2]; zrf = zr[far] + 2e-14
    if len(zcf):
        za = (dn(np.abs(zcf) - zrf), up(np.abs(zcf) + zrf))
        rz = irecip_pos(za)
        z2 = ipm(rz, rz); z4 = ipm(z2, z2); z8 = ipm(z4, z4); z10 = ipm(z8, z2)
        n = len(zcf)
        c6 = (np.full(n, PI_S3[0]), np.full(n, PI_S3[1])); c12 = (dn(c6[0] * 0.4), up(c6[1] * 0.4))
        U.append(isum(ipm(c6, z4))); W.append(isum(ipm(c12, z10)))
        zl = np.maximum(dn(np.abs(zcf) - zr[far]), st.Z0)
        closeF = zl < st.ZF
        f6, f12 = fourier_corr(zl[closeF])
        nf = int(np.sum(~closeF))
        eps6 += float(np.sum(f6)) + nf * st.fcF[0]; eps12 += float(np.sum(f12)) + nf * st.fcF[1]
    tot = lambda parts: isum((np.stack([p[0] for p in parts]), np.stack([p[1] for p in parts])))
    u = tot(U); w = tot(W)
    a6 = float(up(up(u[1] / 3) + up(eps6 / 3 * (1 + 1e-12))))
    a12 = float(dn(dn(w[0] / 3) - up(eps12 / 3 * (1 + 1e-12))))
    return a6, a12

def meanvalue(K, c, h):
    """Mean-value bound.  With U, W the truncated sums (per atom, scale 1) and e6, e12 the box constants,
    a6 <= U + e6 and a12 >= W - e12, so E* >= f(q) = -(U + e6)^2 / (2 (W - e12)) on the box, and
    f(q) >= f(qc) - sum_i max|df/dq_i| hw_i with df = -(U+e6)/(W-e12) dU + (U+e6)^2/(2 (W-e12)^2) dW
    enclosed over the box.  For K != {} U, e6 come from h_K = H and W, e12 from h_K = BIG."""
    from cert import imul, iadd, ipm, irecip_pos, iscale
    from cert5 import evaluate
    c6 = np.array(c, float); h6 = np.array(h, float)
    c12 = c6.copy(); h12 = h6.copy()
    for k in K:
        c6[2 + k] = H; h6[2 + k] = 0.0; c12[2 + k] = BIG; h12[2 + k] = 0.0
    b6 = evaluate(_st, _par, c6, h6, 1.0, 0.0, "box"); m6 = evaluate(_st, _par, c6, h6, 1.0, 0.0, "cen")
    if K:
        b12 = evaluate(_st, _par, c12, h12, 1.0, 0.0, "box"); m12 = evaluate(_st, _par, c12, h12, 1.0, 0.0, "cen")
    else:
        b12, m12 = b6, m6
    e6, e12 = b6["eps6"], b12["eps12"]
    # centre value
    Uc = float(up(m6["A6"][1] + e6)); Wc = float(dn(m12["A12"][0] - e12))
    if not Wc > 0: return -np.inf
    fc = float(dn(-up(up(Uc * Uc) / dn(2 * Wc))))
    # box enclosures
    UB = (b6["A6"][0], up(b6["A6"][1] + e6)); WB = (dn(b12["A12"][0] - e12), b12["A12"][1])
    if not WB[0] > 0: return -np.inf
    iW = irecip_pos(WB); r = ipm(UB, iW)                         # (U+e6)/(W-e12) > 0
    g = iadd(iscale(-1.0, imul(r, b6["gA6"])), iscale(0.5, imul(ipm(r, r), b12["gA12"])))
    gmax = np.maximum(np.abs(g[0]), np.abs(g[1]))
    hw = np.array(h, float)
    for k in K: hw[2 + k] = 0.0
    loss = float(up(np.sum(gmax * hw) * (1 + 1e-12)))
    return float(dn(fc - loss))

def crude(K, c, h):
    """c, h: 5-vectors (u1, u2, h1, h2, h3); entries 2 + k for k in K are ignored."""
    c6 = np.array(c, float); h6 = np.array(h, float)
    c12 = c6.copy(); h12 = h6.copy()
    for k in K:
        c6[2 + k] = H; h6[2 + k] = 0.0; c12[2 + k] = BIG; h12[2 + k] = 0.0
    a6, a12 = sums(_st, _par, c6, h6)
    if K:
        _, a12 = sums(_st, _par, c12, h12)
    if not (a12 > 0 and np.isfinite(a6)):
        return -np.inf
    return float(dn(-up(up(a6 * a6) / dn(2 * a12))))

def work(item):
    K, c, h = item
    try:
        lb = crude(K, c, h)
        heavy = lb > TARGET - 2.0 or max(h) <= 1 / 64     # the dearer bounds only when they may succeed
        if lb <= TARGET and heavy:
            lb = max(lb, meanvalue(K, c, h))
        if lb <= TARGET and heavy and not K:
            from cert5 import box_lower
            lb = max(lb, box_lower(_st, _par, np.array(c), np.array(h), lam_ok=(0.25, 8.0))[0])
    except (AssertionError, ZeroDivisionError, OverflowError, FloatingPointError, ValueError):
        lb = -np.inf
    if lb > TARGET:
        return (K, c, h, "ok", lb, None)
    free = [0, 1] + [2 + k for k in range(3) if k not in K]
    if max(h[k] for k in free) <= HW_MIN:
        return (K, c, h, "FAIL", lb, None)
    k = max(free, key=lambda k: h[k] * (1.0 if k < 2 else 0.5))     # widest (u counted double)
    return (K, c, h, "split", lb, [k])

def initial_boxes(K):
    nu = 8; wu = 0.75 / nu; wh = 0.125
    hs = [HMIN + (a + 0.5) * wh for a in range(int(round((H - HMIN) / wh)))]
    free = [k for k in range(3) if k not in K]
    out = []
    for i in range(nu):
        for j in range(nu):
            cu = [-0.375 + (i + 0.5) * wu, (j + 0.5) * wu]
            for hh in itertools.product(hs, repeat=len(free)):
                c = cu + [0.0, 0.0, 0.0]; w = [wu / 2, wu / 2, 0.0, 0.0, 0.0]
                for k, v in zip(free, hh):
                    c[2 + k] = v; w[2 + k] = wh / 2
                if not K and all(v > 0.625 for v in hh):
                    continue                                   # inside the cube certified by bb.py
                if in_F(c, w):
                    out.append((list(K), c, w))
    return out

def main():
    slice_, nproc, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    tlimit = float(sys.argv[4]) if len(sys.argv) > 4 else 1e9
    global HMIN
    if len(sys.argv) > 5: HMIN = float(sys.argv[5])
    t0 = time.time()
    Ks = [(), (0,), (1,), (2,), (0, 1), (0, 2), (1, 2), (0, 1, 2)]
    stats = dict(slice=slice_, H=H, HMIN=HMIN, target=TARGET, regions={})
    with Pool(nproc, initializer=init, initargs=(slice_,)) as pool:
        for K in Ks:
            boxes = initial_boxes(K)
            st = dict(initial=len(boxes), evaluated=0, ok=0, FAIL=0, minlb=None, levels=[], fails=[])
            level = 0
            while boxes:
                if time.time() - t0 > tlimit:
                    st["timeout_pending"] = len(boxes); break
                nxt = []
                for (K_, c, h, status, lb, dims) in pool.imap_unordered(work, [(K, c, h) for _, c, h in boxes], chunksize=16):
                    st["evaluated"] += 1
                    if status == "ok":
                        st["ok"] += 1
                        if st["minlb"] is None or lb < st["minlb"]: st["minlb"] = lb
                    elif status == "FAIL":
                        st["FAIL"] += 1; st["fails"].append([c, h, lb])
                    else:
                        for c2, h2 in split(c, h, dims):
                            if in_F(c2, h2): nxt.append((K, c2, h2))
                st["levels"].append(len(boxes))
                print(" ", K, level, len(boxes), st["ok"], round(time.time() - t0, 1), flush=True)
                boxes = nxt; level += 1
            st["complete"] = not boxes and st["FAIL"] == 0
            stats["regions"]["".join(str(k + 1) for k in K) or "none"] = st
            print(slice_, K, {k: v for k, v in st.items() if k not in ("fails",)}, round(time.time() - t0, 1), flush=True)
    stats["seconds"] = round(time.time() - t0, 1)
    stats["complete"] = all(r["complete"] for r in stats["regions"].values())
    json.dump(stats, open(out, "w"))
    print("done", slice_, "complete" if stats["complete"] else "INCOMPLETE", stats["seconds"], flush=True)

if __name__ == "__main__":
    main()
