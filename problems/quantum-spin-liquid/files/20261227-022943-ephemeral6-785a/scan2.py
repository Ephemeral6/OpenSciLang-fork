"""Full-axis scan of the 4x4 torus with exact symmetry sectors (orbit sums with
real 1D characters), K(u)=(1-u)H1+uH2, g=u/(1-u).  Sectors:
  GS   : k=(0,0),  C4v A1, flip even
  SING : k=(0,0),  C4v B1, flip even      (lowest excited singlet branch)
  TM   : k=(pi,pi),C4v A1, flip odd       (triplet at M)
  TX_c : k=(pi,0), C2v char c, flip odd   (triplet at X; all four C2v chars)
Dense diagonalisation in each sector; total spin read from S^2 in the sector.
A coarse cross-check against unsymmetrised Sz=0 Lanczos is included.
Floating-point numerics, not a proof."""
import numpy as np
from scipy.optimize import brentq, minimize_scalar
import ed
from dims import C4V, I, MX, MY, C2

st, idx = ed.basis(8)
D = len(st)
nn, dd = ed.bonds(True)
H1 = ed.bond_matrix(st, idx, nn)
H2 = ed.bond_matrix(st, idx, dd)
S2 = ed.S2_matrix(st, idx)
F = ed.flip_matrix(st, idx)
FI = F.tocoo()
fimg = np.empty(D, dtype=np.int64)
fimg[FI.col] = FI.row


def perm_img(M, a, b):
    p = []
    for i in range(16):
        x, y = i % 4, i // 4
        X = (M[0][0] * x + M[0][1] * y + a) % 4
        Y = (M[1][0] * x + M[1][1] * y + b) % 4
        p.append(X + 4 * Y)
    P = ed.perm_matrix(st, idx, p).tocoo()
    img = np.empty(D, dtype=np.int64)
    img[P.col] = P.row
    return img


def sector(kchar, point, pchar, fchar):
    imgs, chs = [], []
    for a in range(4):
        for b in range(4):
            for M, c in zip(point, pchar):
                img = perm_img(M, a, b)
                ch = kchar(a, b) * c
                imgs.append(img)
                chs.append(ch)
                imgs.append(fimg[img])
                chs.append(ch * fchar)
    imgs = np.array(imgs)
    chs = np.array(chs)
    seen = np.zeros(D, bool)
    cols = []
    for r in range(D):
        if seen[r]:
            continue
        seen[imgs[:, r]] = True
        v = np.zeros(D)
        np.add.at(v, imgs[:, r], chs)
        if np.abs(v).max() > 0.5:
            cols.append(v / np.linalg.norm(v))
    V = np.array(cols).T
    h1, h2, s2 = (V.T @ (M @ V) for M in (H1, H2, S2))
    # invariance check
    res = max(np.abs(M @ V - V @ (V.T @ (M @ V))).max() for M in (H1, H2))
    return h1, h2, s2, V.shape[1], res


B1 = [1, 1, 1, 1, -1, -1, -1, -1]
gam = lambda a, b: 1
mom = lambda a, b: (-1) ** (a + b)
xmom = lambda a, b: (-1) ** a
secs = {
    "GS": sector(gam, C4V, [1] * 8, 1),
    "SING": sector(gam, C4V, B1, 1),
    "TM": sector(mom, C4V, [1] * 8, -1),
}
for s1 in (1, -1):
    for s2 in (1, -1):
        secs[f"TX{s1:+d}{s2:+d}"] = sector(xmom, [I, MX, MY, C2], [1, s1, s2, s1 * s2], -1)
for k, (h1, h2, s2, n, res) in secs.items():
    print(f"sector {k}: dim {n}, invariance residual {res:.1e}")


_spin = {}


def spin_basis(name, S):
    """Orthonormal basis of the total-spin-S subspace inside a sector."""
    if (name, S) not in _spin:
        h1, h2, s2, n, _ = secs[name]
        w, U = np.linalg.eigh(s2)
        W = U[:, np.abs(w - S * (S + 1)) < 1e-8]
        _spin[(name, S)] = (W.T @ h1 @ W, W.T @ h2 @ W)
    return _spin[(name, S)]


def low(name, u, S):
    a, b = spin_basis(name, S)
    return np.linalg.eigvalsh((1 - u) * a + u * b)


def branches(u):
    e0 = low("GS", u, 0)[0]
    gs2 = low("GS", u, 0)[1] - e0
    es = low("SING", u, 0)[0] - e0
    tm = low("TM", u, 1)[0] - e0
    tx = min(low(k, u, 1)[0] for k in secs if k.startswith("TX")) - e0
    return e0, gs2, es, tm, tx


us = np.linspace(0, 1, 2001)
B = np.array([branches(u) for u in us])
dt = np.minimum(B[:, 3], B[:, 4])
ds = np.minimum(B[:, 1], B[:, 2])
np.savetxt("scan2.csv", np.c_[us, B, ds, dt], delimiter=",", fmt="%.12f",
           header="u,E0_K,secondA1_singlet,B1_singlet,triplet_M,triplet_X,Delta_s,Delta_t")
print("B1 singlet below second A1 singlet for u>0:", bool(np.all(B[1:, 2] < B[1:, 1])))


def sc(f):
    v = np.array([f(u) for u in us])
    ch = np.nonzero(np.sign(v[1:]) != np.sign(v[:-1]))[0]
    return [brentq(f, us[i], us[i + 1], xtol=1e-15, rtol=1e-15) for i in ch]


fst = lambda u: branches(u)[2] - min(branches(u)[3:])
fmx = lambda u: branches(u)[3] - branches(u)[4]
for name, f in (("B1 singlet = lowest triplet", fst), ("triplet M = triplet X", fmx)):
    for r in sc(f):
        print(f"{name}: u={r:.15f} g={r/(1-r):.13f}")
delta = lambda u: min(branches(u)[2], branches(u)[3], branches(u)[4])
i = int(np.argmin(np.minimum(B[:, 2], dt)))
res = minimize_scalar(delta, bracket=(us[i - 1], us[i], us[i + 1]), tol=1e-14)
print(f"min normalised gap delta={res.fun:.15f} at u={res.x:.12f} g={res.x/(1-res.x):.11f}")
print("u=1: E0, gap:", branches(1.0)[0], min(branches(1.0)[2:]))

print("\n# cross-check against unsymmetrised Sz=0 Lanczos at 41 points")
worst = 0
for u in np.linspace(0, 1, 41):
    K = (1 - u) * H1 + u * H2
    w, v = ed.lowest(K, 2, 1e-13)
    e0, gs2, es, tm, tx = branches(u)
    gap_sec = min(gs2, es, tm, tx)
    d = max(abs(w[0] - e0), abs((w[1] - w[0]) - gap_sec))
    worst = max(worst, d)
    print(f"u={u:.3f} E0 full {w[0]:.12f} sector {e0:.12f} | first gap full {w[1]-w[0]:.12f} sectors {gap_sec:.12f}")
print("max deviation:", worst)
