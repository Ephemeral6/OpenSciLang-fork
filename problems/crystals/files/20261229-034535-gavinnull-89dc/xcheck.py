"""Cross-check of the geometry with the topic tool problems/crystals/tools/crystal.py.
Writes the arrangement (slice, u, h) as a crystal.py file and prints the certified point lower bound
(cert5.box_lower, half-width 0, P = 16) and the float value of lay.py.  Then run
  python crystal.py energy xc_K.json
and compare.  Usage: python xcheck.py
"""
import json
import numpy as np
from cert5 import Setup, box_lower
from bb import family, SITE
from comp_search import to9
import lay

PTS = [("AB", (0.1, 0.25, 0.75, 0.9, 0.85)), ("BA", (1 / 3, 1 / 3, 0.8164965809, 0.8164965809, 0.8164965809)),
       ("BC", (-0.2, 0.4, 0.7, 1.1, 0.95)), ("AA", (0.3, 0.05, 1.0, 0.8, 1.2))]
E1 = np.array([1.0, 0.0, 0.0]); E2 = np.array([0.5, np.sqrt(3) / 2, 0.0])
st = Setup(P=16.0)
for n, (sl, q) in enumerate(PTS):
    X2 = SITE[sl[0]]; G = SITE[sl[1]]; u1, u2, h1, h2, h3 = q
    cart = lambda a, b, z: a * E1 + b * E2 + np.array([0, 0, z])
    cvec = cart(G, G, h1 + h2 + h3)
    M = np.stack([E1, E2, cvec], 1)                    # columns = cell vectors
    atoms = [np.zeros(3), cart(u1, u2, h1), cart(X2, X2, h1 + h2)]
    frac = [np.linalg.solve(M, x) for x in atoms]
    R = lambda v: [repr(float(t)) for t in v]
    json.dump({"cell": [R(E1), R(E2), R(cvec)],
               "atoms": [R(f) for f in frac]}, open("xc_%d.json" % n, "w"))
    lb, info = box_lower(st, family(X2, G), np.array(q, float), np.zeros(5))
    print("xc_%d.json  %s u=(%.4f, %.4f) h=(%.4f, %.4f, %.4f): certified lower bound %.9f  lay.py %.9f"
          % (n, sl, *q, lb, lay.estar(to9(sl, q), P=30.0)))
