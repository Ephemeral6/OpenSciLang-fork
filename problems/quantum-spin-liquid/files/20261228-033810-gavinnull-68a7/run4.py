"""Part 4: drop-(0,15) mutation redone without spatial blocking.
Dropping (0,15) breaks Rx (it maps (0,15) to (3,12)), so run1/run3's D4xZ sector values for this
mutation are not valid.  Here only the spin flip Z (still a symmetry) is used: S^z=0 splits into
Z=+ (even S) and Z=- (odd S), each 6435-dim, diagonalized densely.  E_s = lowest excited singlet
in Z=+, E_t = lowest triplet in Z=-, both identified with S^2."""
import numpy as np, scipy.linalg as la, scipy.sparse as sp
from scipy.optimize import brentq
import osl_ham as H

Mdrop = H.class_matrices(drop=((0, 15),))
S2 = 12 * sp.identity(H.DIM) + 0.5 * H.allpair_matrix().astype(float)          # S^2 = 12 + (1/2) sum_{i<j} sigma.sigma
P = {}
for pz in (1, -1):
    Un, _, _ = H.sector_basis(H.group([(np.arange(H.N), 1, pz)]))
    P[pz] = (H.project(Mdrop, Un), (Un.T @ (S2 @ Un)).toarray())
print("bond counts", {k: len(v) for k, v in H.bond_classes(drop=((0, 15),)).items()},
      " Z+ dim", P[1][1].shape[0], " Z- dim", P[-1][1].shape[0])

def levels(pz, g, a, b, k):
    m = P[pz][0]
    return la.eigh((m["M0"] + g * m["M2"] + a * m["Ma"] + (g * b) * m["Mc"]) / 4, subset_by_index=[0, k - 1])

def F(g, a, b, check=False):
    wp, vp = levels(1, g, a, b, 3)
    wm, vm = levels(-1, g, a, b, 2)
    ssp = np.einsum("ij,ik,kj->j", vp, P[1][1], vp)
    ssm = np.einsum("ij,ik,kj->j", vm, P[-1][1], vm)
    assert abs(ssp[0]) < 1e-8 and abs(ssp[1]) < 1e-8 and abs(ssm[0] - 2) < 1e-8, (ssp, ssm)
    if check:
        print("     Z+ levels", np.round(wp, 9), "S(S+1)", np.round(ssp, 9), " Z- levels", np.round(wm, 9), "S(S+1)", np.round(ssm, 9))
    return wp[1] - wm[0]

pts = [(0.5, 0, 0.1), (0.5, 0.1, 0), (0.5, 0.1, 0.1), (0.55, 0.1, 0.1), (0.5, 0, 0.02)]
print("drop (0,15) F at points:", ["%+.9f" % F(*p, check=True) for p in pts])
ROOTS = [("open g", lambda x: (x, 0, 0), (0.5, 0.55), (0.52230389108, 0.52230389110)),
         ("a=0,b=0.02 g", lambda x: (x, 0, 0.02), (0.5, 0.55), (0.50863731710, 0.50863731712)),
         ("a=0.02,b=0 g", lambda x: (x, 0.02, 0), (0.5, 0.55), (0.53107901244, 0.53107901246)),
         ("g=0.50,a=0 b0", lambda x: (0.5, 0, x), (0.0, 0.1), (0.03301782237, 0.03301782239)),
         ("g=0.55,b=0 a0", lambda x: (0.55, x, 0), (0.0, 0.1), (0.06375835093, 0.06375835095)),
         ("g=0.50,a=b=t t0", lambda x: (0.5, x, x), (0.0, 0.1), (0.09813472225, 0.09813472227))]
for name, par, br, (lo, hi) in ROOTS:
    fa, fb = F(*par(br[0])), F(*par(br[1]))
    if fa * fb > 0:
        print("  %s: no sign change on [%g,%g] (F=%+.6f,%+.6f) -> OUT" % (name, br[0], br[1], fa, fb))
    else:
        r = brentq(lambda x: F(*par(x)), *br, xtol=1e-14)
        print("  %s: %.11f %s" % (name, r, "in" if lo < r < hi else "OUT"))
