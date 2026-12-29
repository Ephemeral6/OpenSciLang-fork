"""Interval branch-and-bound over the one-sliding-layer family of 3-layer triangular stackings.

Slice (X2, C): layer L0 at lateral site A = 0, layer L2 at X2, period offset C (X2, C in {A, B, C} =
{0, (1/3,1/3), (2/3,2/3)} in oblique coordinates); layer L1 at an arbitrary lateral offset u.
q = (u1, u2, h1, h2, h3): heights of the three steps L0->L1->L2->L0+c, in units of the in-plane spacing.
By the p3m1 symmetry of the slice, u ranges over the triangle F = conv{(0,0), (1/3,1/3), (-1/3,2/3)}.

Every box is certified to have E* > T2 (strong target), or, if it lies in the residual region around
a 9R site, E* > T1 (HCP target).  Usage:
  python bb.py SLICE HLO HHI NPROC OUT.json [TLIMIT_SECONDS]      SLICE in AA AB BA BB BC
"""
import sys, json, time, math
import numpy as np
from multiprocessing import Pool

SITE = {"A": 0.0, "B": 1 / 3, "C": 2 / 3}
T1 = -8.611063548223      # >= E_HCP (record 156d: rigorous upper bound for exact hexagonal HCP)
T2 = -8.610749940641      # >= E(9R) (record 0022: rigorous upper bound for exact hexagonal 9R)
NINE_R = {"AB": [(1 / 3, 1 / 3), (2 / 3, 2 / 3)], "BC": [(2 / 3, 2 / 3)]}
RES_U = 1 / 64            # residual region: |u - site| <= RES_U per oblique coordinate (mod 1)
RES_H = (0.78125, 0.84375)
HW_MIN = 1 / 2 ** 14      # failure if a box must be split below this

_st8 = _st16 = _par = None

def family(X2, C):
    from cert5 import Param
    X2 = np.array([X2, X2, 0.0]); C = np.array([C, C, 0.0])
    B1 = np.array([[1, 0, 0, 0, 0], [0, 1, 0, 0, 0], [0, 0, 1, 0, 0]], float)
    B2 = np.array([[-1, 0, 0, 0, 0], [0, -1, 0, 0, 0], [0, 0, 0, 1, 0]], float)
    B3 = np.array([[0, 0, 0, 0, 0], [0, 0, 0, 0, 0], [0, 0, 0, 0, 1]], float)
    return Param([(np.zeros(3), B1), (X2, B2), (C - X2, B3)])

def init(slice_):
    global _st8, _st16, _par
    from cert5 import Setup
    _st8 = Setup(P=8.0); _st16 = Setup(P=16.0)
    _par = family(SITE[slice_[0]], SITE[slice_[1]])

def in_F(c, h):
    """False only if the u-part of the box is disjoint from the triangle F (with slack)."""
    xlo, xhi = c[0] - h[0], c[0] + h[0]; ylo, yhi = c[1] - h[1], c[1] + h[1]
    if yhi - xlo < -1e-12: return False                 # need y - x >= 0
    if yhi + 2 * xhi < -1e-12: return False             # need y + 2x >= 0
    if xlo + 2 * ylo > 1 + 1e-12: return False          # need x + 2y <= 1
    return True

def residual_region(slice_, c, h):
    """True if the box lies inside the residual region around a 9R site of this slice"""
    for s in NINE_R.get(slice_, []):
        ok = True
        for k in range(2):
            d = (c[k] - s[k]) - round(c[k] - s[k])
            if abs(d) + h[k] > RES_U: ok = False
        if ok and all(c[k] - h[k] >= RES_H[0] and c[k] + h[k] <= RES_H[1] for k in (2, 3, 4)):
            return True
    return False

def work(item):
    from cert5 import box_lower
    slice_, c, h = item
    c = np.array(c); h = np.array(h)
    res = residual_region(slice_, c, h)
    try:
        lb, info = box_lower(_st8, _par, c, h)
        P = 8
        if lb <= T2 and lb > T1 - 0.05:
            lb, info = box_lower(_st16, _par, c, h); P = 16
    except (AssertionError, ZeroDivisionError, OverflowError, FloatingPointError, ValueError):
        lb, info, P = -np.inf, dict(lam=(0, 0)), 0
    ctb = info.get("contrib")
    if ctb is None or not np.all(np.isfinite(ctb)): ctb = list(h)
    deficit = (T2 - lb) if np.isfinite(lb) else np.inf
    marg = info.get("E0", -np.inf) - T2
    nsplit = 2 if deficit > 8 * max(marg, 1e-3) else 1
    sp = (list(np.argsort(-np.array(ctb))[:nsplit]), )
    if not np.isfinite(lb): lb = -np.inf
    if lb > T2:
        return (c.tolist(), h.tolist(), "T2", lb, P, info["lam"], None)
    if res and lb > T1:
        return (c.tolist(), h.tolist(), "T1res", lb, P, info["lam"], None)
    if max(h) <= HW_MIN:
        return (c.tolist(), h.tolist(), "FAIL", lb, P, info["lam"], None)
    return (c.tolist(), h.tolist(), "split", lb, P, info["lam"], [int(k) for k in sp[0]])

SCALE = np.array([1.0, 1.0, 1.0, 1.0, 1.0])

def split(c, h, dims):
    out = [(np.array(c), np.array(h))]
    for k in dims:
        nxt = []
        for c0, h0 in out:
            for s in (-1, 1):
                c2 = c0.copy(); h2 = h0.copy(); h2[k] = h0[k] / 2; c2[k] = c0[k] + s * h0[k] / 2
                nxt.append((c2, h2))
        out = nxt
    return [(c2.tolist(), h2.tolist()) for c2, h2 in out]

def main():
    slice_, hlo, hhi, nproc, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    tlimit = float(sys.argv[6]) if len(sys.argv) > 6 else 1e9
    t0 = time.time()
    nu = 8; wu = 0.75 / nu            # u in [-0.375, 0.375] x [0, 0.75], dyadic widths
    nh = int(round((hhi - hlo) / 0.25)); wh = (hhi - hlo) / nh
    boxes = []
    for i in range(nu):
        for j in range(nu):
            cu = (-0.375 + (i + 0.5) * wu, (j + 0.5) * wu)
            for a in range(nh):
                for b in range(nh):
                    for d in range(nh):
                        c = [cu[0], cu[1], hlo + (a + .5) * wh, hlo + (b + .5) * wh, hlo + (d + .5) * wh]
                        hh = [wu / 2, wu / 2, wh / 2, wh / 2, wh / 2]
                        if in_F(c, hh):
                            boxes.append((c, hh))
    stats = dict(slice=slice_, hlo=hlo, hhi=hhi, evaluated=0, T2=0, T1res=0, FAIL=0, P16=0,
                 minlb_T2=None, levels=[], residual=[], lam_range=[9, 0], fails=[], vol_T2=0.0, vol_T1res=0.0,
                 minlb_T1res=None, n_initial=len(boxes), vol_initial=float(sum(np.prod(2 * np.array(h)) for c, h in boxes)))
    stats["T2_target"] = T2; stats["T1_target"] = T1
    level = 0
    ck = out + ".pending.npz"
    import os
    if os.path.exists(ck):            # resume after a timeout
        z = np.load(ck, allow_pickle=False)
        boxes = [(list(c), list(h)) for c, h in zip(z["c"], z["h"])]
        stats = json.loads(str(z["stats"])); level = int(z["level"]); t0 -= stats["seconds"]
        stats.pop("timeout_pending", None)
    with Pool(nproc, initializer=init, initargs=(slice_,)) as pool:
        while boxes:
            if time.time() - t0 > tlimit:
                stats["timeout_pending"] = len(boxes); stats["seconds"] = round(time.time() - t0, 1)
                np.savez_compressed(ck, c=np.array([b[0] for b in boxes]), h=np.array([b[1] for b in boxes]),
                                    level=level, stats=json.dumps(stats))
                break
            nxt = []
            cnt = dict(T2=0, T1res=0, FAIL=0, split=0)
            for (c, h, status, lb, P, lam, dims) in pool.imap_unordered(work, [(slice_, c, h) for c, h in boxes], chunksize=8):
                stats["evaluated"] += 1; cnt[status] += 1
                if P == 16: stats["P16"] += 1
                vol = float(np.prod(2 * np.array(h)))
                if status == "T2":
                    stats["T2"] += 1; stats["vol_T2"] += vol
                    if stats["minlb_T2"] is None or lb < stats["minlb_T2"]: stats["minlb_T2"] = lb
                    stats["lam_range"] = [min(stats["lam_range"][0], lam[0]), max(stats["lam_range"][1], lam[1])]
                elif status == "T1res":
                    stats["T1res"] += 1; stats["vol_T1res"] += vol
                    if stats["minlb_T1res"] is None or lb < stats["minlb_T1res"]: stats["minlb_T1res"] = lb
                    if len(stats["residual"]) < 2000: stats["residual"].append([c, h, lb])
                elif status == "FAIL":
                    stats["FAIL"] += 1; stats["fails"].append([c, h, lb])
                else:
                    for c2, h2 in split(c, h, dims):
                        if in_F(c2, h2): nxt.append((c2, h2))
            stats["levels"].append(dict(level=level, n=len(boxes), **cnt, t=round(time.time() - t0, 1)))
            print(slice_, stats["levels"][-1], flush=True)
            boxes = nxt; level += 1
    stats["seconds"] = round(time.time() - t0, 1)
    stats["complete"] = not boxes and stats["FAIL"] == 0
    if not boxes and os.path.exists(ck): os.remove(ck)
    with open(out, "w") as f:
        json.dump(stats, f)
    print("done", slice_, "complete" if stats["complete"] else "INCOMPLETE", stats["evaluated"], stats["seconds"], flush=True)

if __name__ == "__main__":
    main()
