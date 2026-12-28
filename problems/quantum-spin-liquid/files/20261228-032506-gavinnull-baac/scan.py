"""Full-axis scan g in [0, inf): H(theta) = cos(theta) H_nn + sin(theta) H_nnn, theta in [0, pi/2], g = tan(theta).
Uses the 6 momentum-star representatives (independent momentum-block code from ed_torus.py).
Usage: python scan.py NPTS
"""
import sys, os
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np, scipy.linalg as la
from scipy.optimize import brentq, minimize_scalar
from multiprocessing import Pool
import ed_torus as T

nn, nnn = T.bonds_torus()
H1 = T.ham(nn); H2 = T.ham(nnn)
S2 = T.ham([(i, j) for i in range(T.N) for j in range(i + 1, T.N)]) * 2 + 0.75 * T.N * T.sp.identity(T.D)
STARS = {(0, 0): 1, (2, 2): 1, (2, 0): 2, (1, 0): 4, (1, 1): 4, (1, 2): 4}
BLK = {}
for k in STARS:
    V = T.momentum_basis(k)
    c4 = (V.conj().T @ T.perm_matrix(T.PGP["C4"]) @ V).toarray() if k in [(0, 0), (2, 2)] else None
    BLK[k] = ((V.conj().T @ H1 @ V).toarray(), (V.conj().T @ H2 @ V).toarray(), (V.conj().T @ S2 @ V).toarray(), c4)

NEV = 14
def levels(theta):
    c, s = np.cos(theta), np.sin(theta)
    out = []
    for k, (A, B, S2k, c4) in BLK.items():
        Hk = c * A + s * B; Hk = (Hk + Hk.conj().T) / 2
        E, U = la.eigh(Hk, subset_by_index=[0, NEV - 1])
        i = 0
        while i < NEV:
            j = i
            while j + 1 < NEV and E[j + 1] - E[i] < 1e-9: j += 1
            Ub = U[:, i:j + 1]
            s2, W = la.eigh(Ub.conj().T @ S2k @ Ub); Ub = Ub @ W
            for a in range(len(s2)):
                S = int(round((-1 + np.sqrt(1 + 4 * max(s2[a], 0))) / 2))
                ch = None
                if c4 is not None and len(s2) == 1:
                    ch = int(round((Ub[:, a].conj() @ c4 @ Ub[:, a]).real))
                out.append((E[i + a] if len(s2) == 1 else float(np.mean(E[i:j + 1])), S, k, ch))
            i = j + 1
        out.append((E[-1], -1, k, None))  # sentinel: highest computed level in block
    return out

def summary(theta):
    lv = levels(theta)
    sent = min(e for e, S, k, ch in lv if S == -1)
    lv = sorted([x for x in lv if x[1] >= 0], key=lambda x: x[0])
    E0, S0, k0, c0 = lv[0]
    E1 = lv[1]
    sing = [x for x in lv[1:] if x[1] == 0]
    trip = [x for x in lv if x[1] == 1]
    s1 = sing[0]; t1 = trip[0]
    assert s1[0] < sent and t1[0] < sent, "increase NEV"
    gs_block_deg = sum(1 for x in lv if abs(x[0] - E0) < 1e-9)
    return dict(theta=theta, g=np.tan(theta) if theta < np.pi / 2 - 1e-15 else np.inf, E0=E0, S0=S0, k0=k0, c0=c0,
                gsdeg=gs_block_deg * STARS[k0] * (2 * S0 + 1), E1=E1[0], lab1=(E1[1], E1[2], E1[3]),
                es=s1[0], labs=(s1[2], s1[3]), et=t1[0], labt=(t1[2], t1[3]))

if __name__ == "__main__":
    npts = int(sys.argv[1])
    th = np.linspace(0, np.pi / 2, npts)
    with Pool(12) as p: res = p.map(summary, th)
    gaps = np.array([r["E1"] - r["E0"] for r in res])
    print("points", npts, "theta in [0, pi/2]")
    print("GS always S=0, k=(0,0)?", all(r["S0"] == 0 and r["k0"] == (0, 0) for r in res), "| GS C4 chars", sorted(set(r["c0"] for r in res)),
          "| GS total degeneracy values", sorted(set(r["gsdeg"] for r in res)))
    i = int(np.argmin(gaps))
    print("min gap (theta-normalised, H=cos H1+sin H2) on grid: %.10f at theta=%.6f g=%.6f" % (gaps[i], th[i], res[i]["g"]))
    def gapf(t):
        r = summary(t); return r["E1"] - r["E0"]
    m = minimize_scalar(gapf, bounds=(th[max(i - 2, 0)], th[min(i + 2, npts - 1)]), method="bounded", options=dict(xatol=1e-12))
    print("refined min gap %.10f at theta=%.10f g=%.10f ; gap in J1 units = %.10f" % (m.fun, m.x, np.tan(m.x), m.fun / np.cos(m.x)))
    gJ = gaps / np.cos(np.minimum(th, np.pi / 2 - 1e-12))
    g1 = gaps / (np.cos(th) + np.sin(th))
    j = int(np.argmin(g1))
    print("min of gap/(J1+J2) on grid: %.10f at g=%.6f" % (g1[j], res[j]["g"]))
    m2 = minimize_scalar(lambda t: gapf(t) / (np.cos(t) + np.sin(t)), bounds=(th[max(j - 2, 0)], th[min(j + 2, npts - 1)]), method="bounded", options=dict(xatol=1e-12))
    print("refined min gap/(J1+J2) %.10f at g=%.10f" % (m2.fun, np.tan(m2.x)))
    print("gap at theta=pi/2 (pure J2): %.10f ; E0 there %.10f" % (gaps[-1], res[-1]["E0"]))
    # changes of first-excited label and singlet-triplet order
    diff = np.array([r["es"] - r["et"] for r in res])
    print("singlet-triplet sign changes (es-et):")
    for a in range(npts - 1):
        if np.sign(diff[a]) != np.sign(diff[a + 1]):
            f = lambda t: (lambda r: r["es"] - r["et"])(summary(t))
            t0 = brentq(f, th[a], th[a + 1], xtol=1e-14)
            r = summary(t0)
            print("   theta=%.12f g=%.10f  gap there %.10f (J1 units %.10f)  singlet %s triplet %s" % (t0, np.tan(t0), r["es"] - r["E0"], (r["es"] - r["E0"]) / np.cos(t0), r["labs"], r["labt"]))
    print("first-excited-level label changes (S, k, C4 char):")
    for a in range(npts - 1):
        if res[a]["lab1"] != res[a + 1]["lab1"]:
            print("   between g=%.6f and g=%.6f : %s -> %s" % (res[a]["g"], res[a + 1]["g"], res[a]["lab1"], res[a + 1]["lab1"]))
    print("lowest-excited-singlet label changes:")
    for a in range(npts - 1):
        if res[a]["labs"] != res[a + 1]["labs"]:
            print("   between g=%.6f and g=%.6f : %s -> %s" % (res[a]["g"], res[a + 1]["g"], res[a]["labs"], res[a + 1]["labs"]))
    print("lowest-triplet label changes:")
    for a in range(npts - 1):
        if res[a]["labt"] != res[a + 1]["labt"]:
            print("   between g=%.6f and g=%.6f : %s -> %s" % (res[a]["g"], res[a + 1]["g"], res[a]["labt"], res[a + 1]["labt"]))
    np.savetxt("scan_gaps.txt", np.c_[th, [r["E0"] for r in res], gaps, [r["es"] - r["E0"] for r in res], [r["et"] - r["E0"] for r in res]],
               header="theta E0(theta) E1-E0 Es-E0 Et-E0  (H=cos(theta)H1+sin(theta)H2)", fmt="%.12f")
    # unsymmetrised control: Lanczos in full Sz=0 space at 41 points
    from scipy.sparse.linalg import eigsh
    rng = np.random.default_rng(7); v0 = rng.standard_normal(T.D)
    mx = 0; mn = 1e9
    for t in np.linspace(0, np.pi / 2, 41):
        H = (np.cos(t) * H1 + np.sin(t) * H2).tocsr()
        e = np.sort(eigsh(H, k=3, which="SA", v0=v0, tol=0)[0])
        r = summary(t)
        mx = max(mx, abs(e[0] - r["E0"]), abs(e[1] - r["E1"])); mn = min(mn, e[1] - e[0])
    print("unsymmetrised Sz=0 Lanczos control (41 theta points): max |dE0|,|dE1| = %.2e ; min gap there %.10f" % (mx, mn))
