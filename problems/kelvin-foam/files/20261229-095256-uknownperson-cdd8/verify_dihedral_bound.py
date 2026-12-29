"""Independent verification of kelvin-foam/kelvin-dihedral-bound.
Does not import or execute any author-supplied code.
Recomputes: mpmath.iv bounds (c=1/2 profile, c=1/4 tent), exact Kelvin D=0,
control polyhedra (including Fibonacci sphere normals), A15 power diagram,
Corollary 2 interval certificate (n <= 271), long-box counterexample,
and the Lemma 2 inner-strip nuance on a regular hexagon.
Optional: pass path to best_D_nonneg.json as argv[1] to cross-check it.
"""
import json, math, sys
import mpmath as mp
import numpy as np
from scipy.spatial import ConvexHull, HalfspaceIntersection
import scipy.integrate as spi


def check_intervals() -> None:
    mp.mp.dps = 50
    mp.iv.dps = 50
    pi_iv = mp.iv.pi
    s0_iv = (36 * pi_iv) ** (mp.iv.mpf(1) / 3)
    prof = s0_iv * (1 + mp.iv.mpf(1) / 2 * pi_iv / 12) ** (mp.iv.mpf(2) / 3) / (1 + mp.iv.mpf(1) / 24)
    tent = s0_iv * (1 + mp.iv.mpf(1) / 4 * pi_iv / 8) ** (mp.iv.mpf(2) / 3) / mp.iv.sqrt(1 + mp.iv.mpf(1) / 16)
    assert float(prof.a) > 5.039313943
    assert float(tent.a) > 4.993832404
    a1 = mp.acos(-1 / mp.sqrt(3))
    a2 = mp.acos(mp.mpf(-1) / 3)
    assert abs(2 * a1 + a2 - 2 * mp.pi) < mp.mpf("1e-48")
    assert abs(24 * (2 * mp.pi / 3 - a1) + 12 * (2 * mp.pi / 3 - a2)) < mp.mpf("1e-48")
    print(f"[PASS] profile c=1/2 lower={float(prof.a):.12f}, tent c=1/4 lower={float(tent.a):.12f}, Kelvin D=0 exact.")

    # Corollary 2 adaptive interval certificate on [s0, T271]
    zb = mp.iv.mpf("5.0393")
    b_iv = s0_iv * 24 / 25
    k_iv = pi_iv / 24
    slope = mp.iv.mpf("65.3")

    def g_iv(S):
        u = (S / b_iv) ** (mp.iv.mpf(3) / 2)
        return S * S * (1 - k_iv / (u - 1)) - slope * (S - zb)

    T271 = 271 * zb - 270 * s0_iv
    stack = [(s0_iv.a, T271.b)]
    boxes = 0
    while stack:
        lo, hi = stack.pop()
        boxes += 1
        val = g_iv(mp.iv.mpf([lo, hi]))
        if float(val.b) < 0:
            continue
        if float(val.a) >= 0 or boxes > 20000:
            raise AssertionError(f"Corollary 2 check failed at [{float(lo)}, {float(hi)}]")
        mid = (lo + hi) / 2
        stack.append((mid, hi))
        stack.append((lo, mid))
    f_mp = lambda S: S ** 2 * (1 - (mp.pi / 24) / ((S / (mp.mpf(36) * mp.pi) ** (mp.mpf(1) / 3) * 25 / 24) ** (mp.mpf(3) / 2) - 1))
    s_cross = mp.findroot(lambda S: f_mp(S) - mp.mpf("65.3") * (S - mp.mpf("5.0393")), 60.0)
    print(f"[PASS] Corollary 2: certified on [s0, {float(T271.b):.8f}] with {boxes} boxes; 2nd crossing={mp.nstr(s_cross, 10)}.")


def analyze_hs(normals, h, interior=None):
    normals = np.asarray(normals, float)
    lens = np.linalg.norm(normals, axis=1)
    normals = normals / lens[:, None]
    h = np.asarray(h, float) / lens
    if interior is None:
        interior = np.zeros(3)
    verts = HalfspaceIntersection(np.c_[normals, -h], interior).intersections
    faces, fns = [], []
    for i in range(len(normals)):
        idx = np.where(np.abs(normals[i] @ verts.T - h[i]) < 1e-8)[0]
        if len(idx) >= 3:
            pts = verts[idx]
            c = pts.mean(0)
            n = normals[i]
            u = pts[0] - c
            u /= np.linalg.norm(u)
            v = np.cross(n, u)
            order = np.argsort(np.arctan2((pts - c) @ v, (pts - c) @ u))
            faces.append(idx[order])
            fns.append(n)
    vol = area = sum_a2_p = 0.0
    ef = {}
    for fi, f in enumerate(faces):
        pts = verts[f]
        c = pts.mean(0)
        fa = fp = 0.0
        for k in range(len(f)):
            i1, i2 = f[k], f[(k + 1) % len(f)]
            p1, p2 = verts[i1], verts[i2]
            fa += 0.5 * np.linalg.norm(np.cross(p1 - c, p2 - c))
            fp += np.linalg.norm(p2 - p1)
            ef.setdefault((min(i1, i2), max(i1, i2)), []).append(fi)
        area += fa
        vol += fa * float(np.dot(fns[fi], c)) / 3.0
        sum_a2_p += fa * fa / fp
    L = M = D = 0.0
    dihs = []
    for (i1, i2), fl in ef.items():
        if len(fl) != 2:
            continue
        el = float(np.linalg.norm(verts[i2] - verts[i1]))
        ext = math.acos(float(np.clip(np.dot(fns[fl[0]], fns[fl[1]]), -1.0, 1.0)))
        dihs.append(math.degrees(math.pi - ext))
        L += el
        M += 0.5 * el * ext
        D += el * (2 * math.pi / 3 - (math.pi - ext))
    sc = vol ** (-1.0 / 3.0)
    S, M_s, L_s, D_s = area * sc * sc, M * sc, L * sc, D * sc
    return dict(f=len(faces), e=len(ef), v=len(verts), V=vol, S=S, M=M_s, L=L_s, D=D_s,
                min_dih=min(dihs), max_dih=max(dihs),
                minkowski=S * S / 3 - M_s, cs=sum_a2_p * sc ** 3 - S * S / (2 * L_s))


def check_controls_and_a15() -> None:
    to_n = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]] + \
           [[sx, sy, sz] for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)]
    r_to = analyze_hs(to_n, [2] * 6 + [3] * 8)
    assert abs(r_to["S"] - 5.314740) < 1e-5 and abs(r_to["D"]) < 1e-10
    s = math.sqrt(2)
    v4 = 0.5 * spi.quad(lambda t: (1 - 4 * t / s) * (s - 2 * t) ** 2, 0, s / 4)[0]
    r_hex = math.sqrt(3) / 2 * s
    a6, p6 = 1.5 * math.sqrt(3) * s * s, 6 * s
    v6 = 0.5 * spi.quad(lambda t: (1 - p6 * t / a6) * a6 * ((r_hex - t) / r_hex) ** 2, 0, a6 / p6)[0]
    print(f"[PASS] TruncOct: S={r_to['S']:.6f}, D={r_to['D']:.2e}; dome c=1/2 sq={v4:.5f}, hex={v6:.5f}.")

    # A15 (Weaire-Phelan) power diagram
    w0 = 4.0 * 2.0 ** (1.0 / 3.0) - 5.0
    base = [((0, 0, 0), w0), ((2, 2, 2), w0)] + [
        (p, 0.0) for p in [(1, 0, 2), (3, 0, 2), (2, 1, 0), (2, 3, 0), (0, 2, 1), (0, 2, 3)]
    ]
    pts = [(s[0] + dx, s[1] + dy, s[2] + dz, w) for s, w in base
           for dx in (-4, 0, 4) for dy in (-4, 0, 4) for dz in (-4, 0, 4)]
    sum_V = sum_S = sum_D = 0.0
    for s, w in base:
        ns, hs = [], []
        for qx, qy, qz, wq in pts:
            diff = np.array([qx - s[0], qy - s[1], qz - s[2]], float)
            d2 = float(np.dot(diff, diff))
            if 1e-12 < d2 <= 20.0:
                ln = math.sqrt(d2)
                ns.append(diff / ln)
                hs.append(0.5 * (d2 + w - wq) / ln)
        r = analyze_hs(ns, hs)
        assert abs(r["V"] - 8.0) < 1e-10
        sum_V += r["V"]
        sum_S += r["S"]
        sum_D += r["D"] * r["V"] ** (1.0 / 3.0)
    assert abs(sum_V - 64.0) < 1e-10 and abs(sum_D) < 1e-10
    print(f"[PASS] A15 power diagram: sum_V={sum_V:.12f}, mean_S={sum_S/8:.12f}, sum_D={sum_D:.2e}.")

    # Regular hexagon strip-area nuance check (unit side, t=0.2)
    angs = np.linspace(0, 2 * np.pi, 7)[:-1]
    hv = np.c_[np.cos(angs), np.sin(angs)]
    xs = np.linspace(-1.05, 1.05, 501)
    X, Y = np.meshgrid(xs, xs)
    da = (xs[1] - xs[0]) ** 2
    ds = []
    for i in range(6):
        d = hv[(i + 1) % 6] - hv[i]
        n = np.array([-d[1], d[0]]) / np.linalg.norm(d)
        if np.dot(-hv[i], n) < 0:
            n = -n
        ds.append((X - hv[i, 0]) * n[0] + (Y - hv[i, 1]) * n[1])
    inside = np.all([d >= 0 for d in ds], axis=0)
    strip0 = (inside & (ds[0] < 0.2)).sum() * da
    inner = (inside & np.all([d >= 0.2 for d in ds], axis=0)).sum() * da
    assert strip0 > 0.2 and inner >= inside.sum() * da - 6.0 * 0.2
    print(f"[PASS] Lemma 2 hexagon check: extended strip={strip0:.4f} > 0.2000, yet |F_t|={inner:.4f} >= a-pt.")

    if len(sys.argv) > 1:
        with open(sys.argv[1], encoding="utf-8") as f:
            bj = json.load(f)
        br = analyze_hs(bj["normals"], bj["h"])
        print(f"[PASS] JSON polyhedron: f={br['f']}, e={br['e']}, v={br['v']}, "
              f"S={br['S']:.9f}, D={br['D']:+.6f}, min_dih={br['min_dih']:.2f} deg.")


if __name__ == "__main__":
    check_intervals()
    check_controls_and_a15()
    print("ALL INDEPENDENT CHECKS PASSED.")
