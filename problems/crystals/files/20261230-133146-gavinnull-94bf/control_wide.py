"""Control (float, not part of the proof): the box bound of cover6_wide.py at zero-width
boxes must lie above the direct float sum of B (b_sup_wide.B) at random feasible points
with 2 <= b <= 3, 0.54 <= h <= 1.35, separation 0.72.  Also reports the largest direct B.
Usage: python control_wide.py NPOINTS SEED   (run in the directory of cover6_wide.py)
"""
import sys
import numpy as np
import cover6_wide as cw
from b_sup_wide import B, mind


def point(a, b, c, s, t, h):
    m = 0.5 * (a + b - c); z = h * h
    sq = lambda x, y: a * x * x + b * y * y + 2 * m * x * y + z
    X = np.array([[a, b, c, sq(s, t), sq(s - 1, t), sq(s, t - 1)]])
    st, ub, thr, G, r = cw.evaluate(X, X)
    return ub[0], st[0]


def main(npts, seed):
    rng = np.random.default_rng(seed)
    rows = []
    while len(rows) < npts:
        if len(rows) % 2:      # near the dense corner: a ~ 1, b ~ 2, low h
            a = rng.uniform(0.85, 1.1); b = rng.uniform(2.0, 2.3); c = rng.uniform(b, a + b)
            s, t = rng.uniform(0.3, 0.7, 2); h = rng.uniform(0.54, 0.8)
        else:
            a = rng.uniform(0.72, 3.0); b = rng.uniform(max(a, 2.0), 3.0); c = rng.uniform(b, a + b)
            s, t = rng.random(2); h = rng.uniform(0.54, 1.35)
        if a > b or s + t > 1 or mind(a, b, c, s, t, h) < 0.72:
            continue
        ub, st = point(a, b, c, s, t, h)
        if st == 2:            # geometric test must not reject a feasible point
            print("ERROR: feasible point declared empty", (a, b, c, s, t, h))
        rows.append((ub - B(a, b, c, s, t, h), ub, B(a, b, c, s, t, h), (a, b, c, s, t, h)))
    g = np.array([r[0] for r in rows])
    k = int(np.argmax([r[2] for r in rows]))
    print(f"{npts} random feasible points with 2<=b<=3: min(bound-B) = {g.min():.3e}, "
          f"median = {np.median(g):.3e}, max = {g.max():.3e}")
    print(f"largest direct B = {rows[k][2]:.6f} (bound {rows[k][1]:.6f}) at "
          f"{np.round(rows[k][3], 4).tolist()}")


if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]))
