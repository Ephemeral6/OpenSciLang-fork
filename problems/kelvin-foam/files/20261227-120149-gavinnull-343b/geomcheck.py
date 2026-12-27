"""Gap/overlap check of a saved curved state (state written by second.py).
python geomcheck.py FILE m STATE.npy [nrand]
1. closure: in every cell's boundary each directed mesh edge is matched by its reverse;
2. intersections: all pairs of film triangles (with periodic images) are tested
   edge-against-triangle; pairs sharing an edge are skipped, pairs sharing one
   vertex are tested with the edges opposite the shared vertex; edge-sharing
   pairs are checked for folds by their opening angle; only proper transverse
   crossings are detected (orientation signs beyond +-1e-12: coplanar overlaps
   and contacts at triangle boundaries are not);
3. coverage: generalized winding number of every cell (all lattice images) at
   random points and at points +-delta off every film triangle centroid; each
   point must lie in exactly one cell image (winding 0 or 1, total 1).
"""
import itertools, json, sys
import numpy as np
from scipy.spatial import cKDTree
from foamcheck import Foam, build


def orient(a, b, c, d):
    return np.einsum("ti,ti->t", b - a, np.cross(c - a, d - a))


def seg_tri(p, q, a, b, c, tol=1e-10):
    """Does segment pq meet the CLOSED triangle abc (crossing, touching, or coplanar overlap)?
    Signs are taken with a relative tolerance; plain strict signs give false hits from
    roundoff (~1e-17) on exactly coplanar flat pairs and miss crossings through mesh edges."""
    n = np.cross(b - a, c - a)
    nn = np.einsum("ti,ti->t", n, n)
    h = np.sqrt(nn)
    s1 = np.einsum("ti,ti->t", n, p - a) / h  # signed distances to the plane
    s2 = np.einsum("ti,ti->t", n, q - a) / h
    s1 = np.where(np.abs(s1) <= tol, 0.0, s1); s2 = np.where(np.abs(s2) <= tol, 0.0, s2)
    copl = (s1 == 0) & (s2 == 0)
    # non-coplanar: point where pq meets the plane, then closed barycentric test
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(s1 != s2, s1 / (s1 - s2), 0.0)
    x = p + t[:, None] * (q - p)
    lam = [np.einsum("ti,ti->t", n, np.cross(v - x, w - x)) / nn for v, w in ((b, c), (c, a), (a, b))]
    inside = (lam[0] >= -tol) & (lam[1] >= -tol) & (lam[2] >= -tol)
    hit = ~copl & (s1 * s2 <= 0) & inside
    # coplanar: 2D test in the plane dropping the dominant normal axis
    r = np.where(copl)[0]
    if len(r):
        ax = np.argmax(np.abs(n[r]), axis=1)
        keep = np.array([[1, 2], [0, 2], [0, 1]])[ax]
        P2 = [np.take_along_axis(v[r], keep, 1) for v in (p, q, a, b, c)]
        hit[r] = seg_tri_2d(*P2, tol)
    return hit


def seg_tri_2d(p, q, a, b, c, tol):
    def o(u, v, w):
        z = (v[:, 0] - u[:, 0]) * (w[:, 1] - u[:, 1]) - (v[:, 1] - u[:, 1]) * (w[:, 0] - u[:, 0])
        sc = np.maximum(np.hypot(*(v - u).T) * np.hypot(*(w - u).T), 1e-300)
        return np.where(np.abs(z) <= tol * sc, 0.0, z)

    def inside(x):
        d1, d2, d3 = o(a, b, x), o(b, c, x), o(c, a, x)
        return ((d1 >= 0) & (d2 >= 0) & (d3 >= 0)) | ((d1 <= 0) & (d2 <= 0) & (d3 <= 0))

    def segseg(u, v, w, z):
        o1, o2, o3, o4 = o(u, v, w), o(u, v, z), o(w, z, u), o(w, z, v)
        lo = np.maximum(np.minimum(u, v), np.minimum(w, z)); hi = np.minimum(np.maximum(u, v), np.maximum(w, z))
        col = (o1 == 0) & (o2 == 0)
        return np.where(col, np.all(lo <= hi + tol, axis=1), (o1 * o2 <= 0) & (o3 * o4 <= 0))

    return inside(p) | inside(q) | segseg(p, q, a, b) | segseg(p, q, b, c) | segseg(p, q, c, a)


def winding(P, x):
    """P: (T,3,3) outward triangles, x: (K,3) points -> (K,) winding numbers."""
    out = np.zeros(len(x))
    for s in range(0, len(x), 64):
        a = P[None, :, 0] - x[s:s + 64, None]; b = P[None, :, 1] - x[s:s + 64, None]; c = P[None, :, 2] - x[s:s + 64, None]
        la, lb, lc = (np.linalg.norm(v, axis=2) for v in (a, b, c))
        num = np.einsum("kti,kti->kt", a, np.cross(b, c))
        den = la * lb * lc + np.einsum("kti,kti->kt", a, b) * lc + np.einsum("kti,kti->kt", a, c) * lb + np.einsum("kti,kti->kt", b, c) * la
        out[s:s + 64] = 2 * np.arctan2(num, den).sum(1) / (4 * np.pi)
    return out


def main():
    d = json.load(open(sys.argv[1])); m = int(sys.argv[2]); q = np.load(sys.argv[3])
    nrand = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
    foam = Foam(d, m)
    _, _, at, vt = build(d, m)
    L = foam.lattice(q)
    ev = foam.evaluate(q)
    print(f"S={foam.S(ev['F']):.12f} vol_rel_spread={np.ptp(ev['V'])/foam.V0:.1e} "
          f"max|V/V0-1|={np.abs(ev['V']/foam.V0-1).max():.1e} min_tri={ev['A'].min():.3e}")
    # 1. closure
    bad = 0
    for c in range(foam.n):
        cnt = {}
        for (cc, sg, t) in vt:
            if cc != c:
                continue
            t = t if sg > 0 else (t[0], t[2], t[1])
            for i in range(3):
                e = (t[i], t[(i + 1) % 3])
                cnt[e] = cnt.get(e, 0) + 1
        bad += sum(1 for (u, v), k in cnt.items() if k != 1 or cnt.get((v, u), 0) != 1)
    print(f"closure: unmatched directed edges = {bad}")
    # 2. intersections
    PA = (foam.MA @ q).reshape(-1, 3, 3)
    ids = [tuple((n, tuple(s)) for n, s in t) for t in at]
    T = len(PA)
    cen = PA.mean(1)
    rad = np.linalg.norm(PA - cen[:, None], axis=2).max()
    tree = cKDTree(cen)
    shifts = [np.array(k) for k in itertools.product((-1, 0, 1), repeat=3)]
    I, J, K = [], [], []
    for k in shifts:
        # triangle j is compared in its image j + kL, so search near cen[i] - kL
        for i, js in enumerate(tree.query_ball_point(cen - k @ L, 2 * rad + 1e-9)):
            for j in js:
                # each unordered pair once: (i, j, k) and (j, i, -k) are the same pair
                if i < j or (i == j and tuple(k) > (0, 0, 0)):
                    I.append(i); J.append(j); K.append(k)
    I, J, K = np.array(I), np.array(J), np.array(K)
    nshare = np.zeros(len(I), int); opp = []
    for r, (i, j, k) in enumerate(zip(I, J, K)):
        vi = ids[i]
        vj = [(n, tuple(np.array(s) + k)) for n, s in ids[j]]
        sh = [(a, b) for a in range(3) for b in range(3) if vi[a] == vj[b]]
        nshare[r] = len(sh)
        opp.append(sh[0] if len(sh) == 1 else (-1, -1))
    A = PA[I]; B = PA[J] + (K @ L)[:, None]
    hit = np.zeros(len(I), bool)
    for r_mask, which in [(nshare == 0, None), (nshare == 1, "opp")]:
        rr = np.where(r_mask)[0]
        for X, Y, side in [(A, B, 0), (B, A, 1)]:
            for e in range(3):
                p, qq = X[rr, e], X[rr, (e + 1) % 3]
                h = seg_tri(p, qq, Y[rr, 0], Y[rr, 1], Y[rr, 2])
                if which == "opp":  # only the edge opposite the shared vertex
                    sv = np.array([opp[r][side] for r in rr])
                    h &= (sv != e) & (sv != (e + 1) % 3)
                hit[rr] |= h
    per = K.any(1)
    print(f"intersections: candidate pairs={len(I)} (share edge {int((nshare >= 2).sum())} of which across a periodic boundary "
          f"{int(((nshare >= 2) & per).sum())}, share vertex {int((nshare == 1).sum())}, "
          f"disjoint {int((nshare == 0).sum())}); crossing pairs = {int(hit.sum())} (with a periodic image {int((hit & per).sum())})")
    for r in np.where(hit)[0][:3]:
        print(f"  crossing: tri {I[r]} x tri {J[r]} + {K[r].tolist()} L, shared vertices {nshare[r]}")
    # folds: opening angle between edge-sharing triangles (180 deg inside a film, ~120 at Plateau borders)
    ang = []
    for r in np.where(nshare == 2)[0]:
        a3, b3 = A[r], B[r]
        sa = [ia for ia in range(3) if np.min(np.linalg.norm(b3 - a3[ia], axis=1)) < 1e-12]
        ra = a3[[ia for ia in range(3) if ia not in sa][0]]
        rb = b3[np.argmax(np.min(np.linalg.norm(b3[:, None] - a3[None], axis=2), axis=1))]
        p, e = a3[sa[0]], a3[sa[1]] - a3[sa[0]]
        e = e / np.linalg.norm(e)
        va, vb = ra - p - (ra - p) @ e * e, rb - p - (rb - p) @ e * e
        ang.append(np.degrees(np.arccos(np.clip(va @ vb / np.linalg.norm(va) / np.linalg.norm(vb), -1, 1))))
    print(f"folds: min opening angle between edge-sharing triangles = {min(ang):.2f} deg")
    # 3. coverage
    PV = (foam.MV @ q).reshape(-1, 3, 3)
    PV = np.where((foam.sgn > 0)[:, None, None], PV, PV[:, [0, 2, 1]])
    rng = np.random.default_rng(1)
    fr = rng.random((nrand, 3))
    xr = fr @ L
    nrm = ev["uA"]; h = 1e-3
    xs = np.concatenate([xr, cen + h * nrm, cen - h * nrm])
    big = [np.array(k) for k in itertools.product(range(-2, 3), repeat=3)]
    W = np.zeros(len(xs)); Wdev = 0.0; inmulti = 0
    hits = np.zeros(len(xs), int)
    for c in range(foam.n):
        Pc = PV[foam.cell == c]
        lo, hi = Pc.reshape(-1, 3).min(0), Pc.reshape(-1, 3).max(0)
        for k in big:
            sk = k @ L
            sel = np.where(np.all((xs >= lo + sk - 1e-9) & (xs <= hi + sk + 1e-9), axis=1))[0]
            if len(sel) == 0:
                continue
            w = winding(Pc, xs[sel] - sk)
            Wdev = max(Wdev, np.abs(w - np.round(w)).max())
            W[sel] += w
            hits[sel] += (np.round(w) != 0)
    print(f"coverage: points={len(xs)} (random {nrand}, off-film {2*T} at delta={h}); "
          f"max|w-round(w)|={Wdev:.1e}; max|sum w - 1|={np.abs(W-1).max():.1e}; "
          f"points in 0 cells={int((hits == 0).sum())}, in >1 cells={int((hits > 1).sum())}")


if __name__ == "__main__":
    main()
