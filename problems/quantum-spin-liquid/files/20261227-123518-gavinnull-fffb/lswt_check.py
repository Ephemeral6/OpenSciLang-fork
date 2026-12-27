"""Independent LSWT check, spin-1/2 J1-J2 square lattice (J1=1, g=J2/J1).

Delta = (1/N) sum_k v_k^2 = (1/2) < A_k / sqrt(A_k^2 - B_k^2) > - 1/2,  m = 1/2 - Delta,
average over the Brillouin zone (reduced to [0,pi]^2 by kx->-kx, ky->-ky symmetry).
  Neel (pi,pi):      A = 1 - g (1 - cx cy),  B = (cx + cy)/2
  collinear (pi,0):  A = 2g + cy,            B = cx (1 + 2g cy)
Quadrature: tensor tanh-sinh on [0,pi]^2 (all gapless points/lines lie on the edges).
Cross-check: scipy nquad (adaptive QUADPACK).
"""
import numpy as np
from scipy import integrate, optimize


def ts_nodes(level):
    """tanh-sinh nodes on (0,pi). Returns weights and, per node, p=1-cos k,
    q=1+cos k, c=cos k, all computed from the distance d to the nearest edge
    so that no cancellation occurs next to the gapless edges/corners."""
    h = 2.0 ** (-level)
    t = np.arange(-4.5, 4.5 + h / 2, h)
    s = 0.5 * np.pi * np.sinh(t)
    w = h * 0.5 * np.pi * np.cosh(t) / np.cosh(s) ** 2 * 0.5 * np.pi
    d = 0.5 * np.pi / (np.exp(np.abs(s)) * np.cosh(s))   # distance to nearest edge
    near_pi = s >= 0
    small = 2.0 * np.sin(0.5 * d) ** 2
    big = 2.0 * np.cos(0.5 * d) ** 2
    p = np.where(near_pi, big, small)
    q = np.where(near_pi, small, big)
    c = np.where(near_pi, -np.cos(d), np.cos(d))
    keep = (d > 0) & (w > 1e-300)
    return w[keep], p[keep], q[keep], c[keep]


def integrand(kind, par, P, Q, C):
    """par = eps = 1/2 - g for 'neel', par = g for 'coll'."""
    (px, py), (qx, qy), (cx, cy) = P, Q, C
    if kind == "neel":
        eps = par
        g = 0.5 - eps
        A = 1.0 - 0.5 * g * (px * qy + qx * py)          # 1 - g(1 - cx cy)
        AmB = eps * (px + py) + g * px * py
        ApB = eps * (qx + qy) + g * qx * qy
    else:
        g = par
        A = 2.0 * g + cy
        dif = np.where(px + py > 2.0, qy - qx, px - py)  # = cy - cx
        sm = np.where((cx < 0) & (cy >= 0), qx - py,
                      np.where((cx >= 0) & (cy < 0), qy - px, cx + cy))
        AmB = g * (px * qy + qx * py) + dif              # 2g(1 - cx cy) + cy - cx
        ApB = g * (px * py + qx * qy) + sm               # 2g(1 + cx cy) + cx + cy
    return A / np.sqrt(AmB * ApB)


def delta_ts(kind, par, level=7):
    w, p, q, c = ts_nodes(level)
    tot = 0.0
    for i in range(0, len(w), 256):          # row chunks to bound memory
        sl = slice(i, i + 256)
        P = (p[sl, None], p[None, :]); Q = (q[sl, None], q[None, :]); C = (c[sl, None], c[None, :])
        tot += ((w[sl, None] * w[None, :]) * integrand(kind, par, P, Q, C)).sum()
    return 0.5 * tot / np.pi ** 2 - 0.5

def delta_nquad(kind, par):
    def f(y, x):
        cx, cy = np.cos(x), np.cos(y)
        return integrand(kind, par, (1 - cx, 1 - cy), (1 + cx, 1 + cy), (cx, cy))
    val, err = integrate.nquad(f, [[0, np.pi], [0, np.pi]],
                               opts={"limit": 200, "epsabs": 1e-11, "epsrel": 1e-11})
    return 0.5 * val / np.pi ** 2 - 0.5

if __name__ == "__main__":
    print("== controls ==")
    for lv in (5, 6, 7, 8):
        print(f"Neel g=0   level {lv}: Delta = {delta_ts('neel', 0.5, lv):.12f}")
    print(f"Neel g=0   nquad    : Delta = {delta_nquad('neel', 0.5):.12f}  (literature 0.1966)")
    print(f"Coll g=50  level 7  : Delta = {delta_ts('coll', 50.0, 7):.12f}  (g->inf: two Neel sublattices -> 0.1966)")
    print(f"Coll g=1e4 level 7  : Delta = {delta_ts('coll', 1e4, 7):.12f}")

    print("== zeros of m = 1/2 - Delta ==")
    for lv in (6, 7, 8):
        gn = optimize.brentq(lambda g: delta_ts("neel", 0.5 - g, lv) - 0.5, 0.2, 0.49, xtol=1e-12)
        gc = optimize.brentq(lambda g: delta_ts("coll", g, lv) - 0.5, 0.5001, 0.7, xtol=1e-12)
        print(f"level {lv}: Neel m=0 at g = {gn:.8f};  collinear m=0 at g = {gc:.8f}")
    gc_nq = optimize.brentq(lambda g: delta_nquad("coll", g) - 0.5, 0.505, 0.53, xtol=1e-10)
    print(f"nquad    : collinear m=0 at g = {gc_nq:.8f}")
    for g in (0.505, 0.51, 0.5127, 0.515, 0.52, 0.55, 0.6, 0.7, 1.0):
        print(f"  collinear g={g:<7} m = {0.5 - delta_ts('coll', g, 8):+.8f}")
    for g in (0.0, 0.1, 0.2, 0.3, 0.38, 0.4, 0.45, 0.49):
        print(f"  Neel      g={g:<7} m = {0.5 - delta_ts('neel', 0.5 - g, 8):+.8f}")

    print("== Neel divergence, eps = 1/2 - g, L = ln(1/eps) ==")
    eps_list = 10.0 ** -np.arange(2.0, 12.5, 0.5)
    rows = []
    for e in eps_list:
        d8 = delta_ts("neel", e, 8)
        d9 = delta_ts("neel", e, 9)
        rows.append((e, np.log(1 / e), d9))
        print(f"eps={e:.2e} L={np.log(1/e):7.3f} Delta(l8)={d8:.10f} Delta(l9)={d9:.10f} Delta/L^2={d9/np.log(1/e)**2:.6f}")
    rows = np.array(rows)
    L, D = rows[:, 1], rows[:, 2]
    for lo in (0, 4, 8):
        a, b, c = np.polyfit(L[lo:], D[lo:], 2)
        print(f"fit a L^2 + b L + c over L>={L[lo]:.2f}: a = {a:.6f}  b = {b:.6f}  c = {c:.6f}")
    # local second difference, uniform spacing in L
    d2 = (D[2:] - 2 * D[1:-1] + D[:-2]) / (L[1] - L[0]) ** 2
    print("local a = (1/2) d^2Delta/dL^2:", np.round(d2 / 2, 6))
    print(f"1/(2 pi^2) = {1/(2*np.pi**2):.6f};  1/pi^2 = {1/np.pi**2:.6f};  1/(4 pi^2) = {1/(4*np.pi**2):.6f}")
