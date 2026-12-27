"""Control states for geomcheck.py (Kelvin flat mesh).
python controls.py kelvin_flat.json m
writes qflat.npy (unrelaxed flat mesh) and states with one interior film node
pushed along its film normal u:
  qsq2.npy    square-film node, 2u: the node stays inside the adjacent convex cell
              and its triangle fan is a graph over its footprint -> must NOT intersect;
  qhexc45.npy hexagon-film centre node, 4.5u: the fan pierces the opposite hexagon of
              the adjacent cell (3.46 away), exactly along that hexagon's mesh spokes
              (degenerate, symmetric crossing) -> must intersect;
  qhexo45.npy hexagon-film node next to the centre, 4.5u: same, but off-centre -> must intersect.
"""
import json, sys
import numpy as np
from foamcheck import Foam, build

d = json.load(open(sys.argv[1])); m = int(sys.argv[2])
foam = Foam(d, m)
_, X, at, _ = build(d, m)
u = foam.evaluate(foam.q0)["uA"]
inc = {}
for t, tri in enumerate(at):
    for n, s in tri:
        inc.setdefault(n, []).append(t)


def interior(n, kind):
    ts = inc[n]
    if len(ts) != 6:
        return False
    U = u[ts]
    if np.abs(U - U[0]).max() > 1e-12:  # all incident triangles in one flat film
        return False
    a = np.sort(np.abs(U[0]))
    return abs(a[2] - 1) < 1e-12 if kind == "square" else np.abs(a - 1 / np.sqrt(3)).max() < 1e-12


sq = min(n for n in inc if interior(n, "square"))
hexes = [n for n in inc if interior(n, "hex")]
# hexagon centre: the interior node of a hexagon film closest to the mean of that film's interior nodes
h0 = min(hexes)
film = [n for n in hexes if np.allclose(u[inc[n][0]], u[inc[h0][0]]) and abs(u[inc[h0][0]] @ (X[n] - X[h0])) < 1e-12]
g = np.mean([X[n] for n in film], 0)
hc = min(film, key=lambda n: np.linalg.norm(X[n] - g))
nb = {v for t in inc[hc] for v, s in at[t]} - {hc}
ho = min((v for v in nb if v in film), key=lambda v: (np.linalg.norm(X[v] - X[hc]), v))
np.save("qflat.npy", foam.q0)
for name, n, dist in [("qsq2", sq, 2.0), ("qhexc45", hc, 4.5), ("qhexo45", ho, 4.5)]:
    un = u[inc[n][0]]
    q = foam.q0.copy()
    q[3 * n:3 * n + 3] += dist * un
    np.save(name + ".npy", q)
    print(f"{name}: node {n} at {np.round(X[n], 4).tolist()} pushed {dist} along {np.round(un, 4).tolist()}, "
          f"{len(inc[n])} incident triangles, S={foam.S(foam.evaluate(q)['F']):.12f}")
