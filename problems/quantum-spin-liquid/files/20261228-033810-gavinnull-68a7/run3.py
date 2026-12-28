"""Part 3: the six roots under the three model mutations (which roots leave the stated intervals)."""
import numpy as np, scipy.linalg as la
from scipy.optimize import brentq
import osl_ham as H

M = H.class_matrices()
Mdrop = H.class_matrices(drop=((0, 15),))
SECT = {}
for name, q in [("S", (1, -1, 1)), ("T", (-1, 1, -1))]:
    Un, U, nr = H.sector_basis(H.d4z_sector(*q))
    SECT[name] = (H.project(M, Un), H.project(Mdrop, Un))

def F(g, a, b, mode):
    out = []
    for name in ("S", "T"):
        P = SECT[name][1] if mode == "drop" else SECT[name][0]
        aa, cc = a, g * b
        if mode == "b": cc = b
        if mode == "swap": aa, cc = b, g * a
        out.append(la.eigh((P["M0"] + g * P["M2"] + aa * P["Ma"] + cc * P["Mc"]) / 4, subset_by_index=[0, 0])[0][0])
    return out[0] - out[1]

ROOTS = [("open g", lambda x: (x, 0, 0), (0.5, 0.55), (0.52230389108, 0.52230389110)),
         ("a=0,b=0.02 g", lambda x: (x, 0, 0.02), (0.5, 0.55), (0.50863731710, 0.50863731712)),
         ("a=0.02,b=0 g", lambda x: (x, 0.02, 0), (0.5, 0.55), (0.53107901244, 0.53107901246)),
         ("g=0.50,a=0 b0", lambda x: (0.5, 0, x), (0.0, 0.1), (0.03301782237, 0.03301782239)),
         ("g=0.55,b=0 a0", lambda x: (0.55, x, 0), (0.0, 0.1), (0.06375835093, 0.06375835095)),
         ("g=0.50,a=b=t t0", lambda x: (0.5, x, x), (0.0, 0.1), (0.09813472225, 0.09813472227))]
for mode in ("correct", "drop", "b", "swap"):
    row = []
    for name, par, br, (lo, hi) in ROOTS:
        fa, fb = F(*par(br[0]), mode), F(*par(br[1]), mode)
        if fa * fb > 0:
            row.append("%s: no sign change on [%g,%g] (F=%+.4f,%+.4f) -> OUT" % (name, br[0], br[1], fa, fb))
        else:
            r = brentq(lambda x: F(*par(x), mode), *br, xtol=1e-14)
            row.append("%s: %.11f %s" % (name, r, "in" if lo < r < hi else "OUT"))
    print(mode)
    for s in row:
        print("   ", s)
