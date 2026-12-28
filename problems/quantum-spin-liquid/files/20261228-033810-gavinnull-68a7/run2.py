"""Independent recomputation (part 2, numerical, not a proof):
(a) 11^3 grid over g in [0.50,0.55], a,b in [0,0.10]: count levels below -6.73 over the whole Sz=0 space
    (C4 x spin-flip sectors, all 8), check they are the lowest states of sectors A=(Rx+,Rd+,Z+), S=(Rx+,Rd-,Z+),
    T=(Rx-,Rd+,Z-) with S(S+1)=0,0,2, and Hellmann-Feynman signs of dF/dg (fixed b), dF/da, dF/db, dF/dt (a=b=t).
(b) 9^3 grid on the box (g,a,c) in [1/2,9/16]x[0,1/8]x[0,1/16], c=g*b treated as independent:
    HF partials of Phi(g,a,c)=E_s-E_t, compared with abf5's stated bounds."""
import os, sys, time
import numpy as np, scipy.linalg as la
from multiprocessing import Pool
import osl_ham as H

T0 = time.time()
M = H.class_matrices()
Mall = H.allpair_matrix()
SEC = {}
for name, q in [("A", (1, 1, 1)), ("S", (1, -1, 1)), ("T", (-1, 1, -1))]:
    Un, U, nr = H.sector_basis(H.d4z_sector(*q))
    P = H.project(dict(M, all=Mall), Un)
    SEC[name] = P
C4 = []
for om in (1, 1j, -1, -1j):
    for pz in (1, -1):
        Un, U, nr = H.sector_basis(H.c4z_sector(om, pz))
        C4.append(((om, pz), H.project(M, Un)))
print("sectors built %.1f s; C4xZ dims sum check" % (time.time() - T0),
      sum(P["M0"].shape[0] for _, P in C4), flush=True)

def hs(P, g, a, c):
    return (P["M0"] + g * P["M2"] + a * P["Ma"] + c * P["Mc"]) / 4

def lowvec(P, g, a, c):
    w, y = la.eigh(hs(P, g, a, c), subset_by_index=[0, 0])
    y = y[:, 0]
    ex = {k: y @ P[k] @ y / 4 for k in ("M2", "Ma", "Mc")}
    s2 = 12 + y @ P["all"] @ y / 2 if "all" in P else None
    return w[0], ex, s2

def point_a(p):
    g, a, b = p
    c = g * b
    allw = []
    for (om, pz), P in C4:
        w = la.eigh(hs(P, g, a, c), eigvals_only=True, subset_by_index=[0, 3])
        allw += [(x, om, pz) for x in w]
    below = sorted([x for x in allw if x[0] < -6.73])
    eA, _, s2A = lowvec(SEC["A"], g, a, c)
    eS, xS, s2S = lowvec(SEC["S"], g, a, c)
    eT, xT, s2T = lowvec(SEC["T"], g, a, c)
    nxt = min(x[0] for x in allw if x[0] >= -6.73) if any(x[0] >= -6.73 for x in allw) else np.nan
    match = len(below) == 3 and np.allclose(sorted([eA, eS, eT]), [x[0] for x in below], atol=1e-10)
    dM2 = xS["M2"] - xT["M2"]; dMa = xS["Ma"] - xT["Ma"]; dMc = xS["Mc"] - xT["Mc"]
    dg = dM2 + b * dMc; da = dMa; db = g * dMc; dt = da + db
    return (g, a, b, len(below), match, eA < min(eS, eT), s2A, s2S, s2T, nxt, max(eA, eS, eT), dg, da, db, dt, eS - eT)

def point_b(p):
    g, a, c = p
    eS, xS, _ = lowvec(SEC["S"], g, a, c)
    eT, xT, _ = lowvec(SEC["T"], g, a, c)
    pg = xS["M2"] - xT["M2"]; pa = xS["Ma"] - xT["Ma"]; pc = xS["Mc"] - xT["Mc"]
    return (g, a, c, pg, pa, pc, pa + pc / 2)

if __name__ == "__main__":
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    G = np.linspace(0.5, 0.55, 11); A = np.linspace(0, 0.1, 11)
    pts = [(g, a, b) for g in G for a in A for b in A]
    with Pool(nproc) as pool:
        ra = pool.map(point_a, pts, chunksize=4)
        print("(a) done %.1f s" % (time.time() - T0), flush=True)
        Gb = np.linspace(0.5, 9 / 16, 9); Ab = np.linspace(0, 1 / 8, 9); Cb = np.linspace(0, 1 / 16, 9)
        rb = pool.map(point_b, [(g, a, c) for g in Gb for a in Ab for c in Cb], chunksize=4)
    ra = np.array(ra, dtype=float); rb = np.array(rb)
    print("\n(a) grid 11x11x11 = %d points" % len(ra))
    print("  points with exactly 3 levels below -6.73:", int(np.sum(ra[:, 3] == 3)), " min/max count:", ra[:, 3].min(), ra[:, 3].max())
    print("  points where those 3 = lowest of A,S,T sectors:", int(ra[:, 4].sum()), "; A is ground everywhere:", bool(ra[:, 5].all()))
    print("  S(S+1) ranges: A [%.2e, %.2e]  S [%.2e, %.2e]  T [%.10f, %.10f]" % (
        ra[:, 6].min(), ra[:, 6].max(), ra[:, 7].min(), ra[:, 7].max(), ra[:, 8].min(), ra[:, 8].max()))
    print("  highest of the 3 levels: max %.6f ; 4th level (lowest >= -6.73): min %.6f" % (ra[:, 10].max(), np.nanmin(ra[:, 9])))
    for k, lab, want in [(11, "dF/dg (fixed a,b)", "<0"), (12, "dF/da", ">0"), (13, "dF/db", "<0"), (14, "dF/dt (a=b=t)", "<0")]:
        ok = np.all(ra[:, k] < 0) if want == "<0" else np.all(ra[:, k] > 0)
        print("  %-18s range [%+.4f, %+.4f]  all %s: %s" % (lab, ra[:, k].min(), ra[:, k].max(), want, ok))
    print("\n(b) box (g,a,c) in [1/2,9/16]x[0,1/8]x[0,1/16], 9x9x9 = %d points (HF partials of Phi)" % len(rb))
    for k, lab, bound, kind in [(3, "dPhi/dg", -0.9222, "max"), (4, "dPhi/da", 0.3180, "min"),
                                (5, "dPhi/dc", -1.6240, "max"), (6, "dPhi along (0,1,1/2)", -0.2293, "max")]:
        val = rb[:, k].max() if kind == "max" else rb[:, k].min()
        cmp = val <= bound if kind == "max" else val >= bound
        print("  %-22s %s over grid = %+.4f ; abf5 bound %s %+.4f ; consistent: %s" % (
            lab, kind, val, "<=" if kind == "max" else ">=", bound, cmp))
    print("\ntotal %.1f s" % (time.time() - T0))
