"""Per-atom LJ energy (optimal scale) of a general periodic structure.

Direct lattice sum over |y| <= R plus the continuum tail 4 pi rho R^(3-n)/(n-3)
(numerical, not a rigorous bound).  E = -S6^2/(2 S12), V = r^-12 - 2 r^-6,
pairs counted once.
Usage:
  python periodic_e.py run11 FILE   energies of the endpoints in a run11.json
                                    (x = 6 lower-triangular cell entries
                                    L00 L10 L11 L20 L21 L22, rows = lattice
                                    vectors, then fractional coords of atoms
                                    2 and 3; atom 1 at the origin)
  python periodic_e.py relax9r      relax 9R over layer step H and h-layer
                                    displacement d
"""
import sys
import json
import numpy as np
from scipy.optimize import minimize

R = 40.0


def lll(B, delta=0.75):
    # textbook LLL on the rows of B (changes only the representation)
    B = np.array(B, float)
    k = 1
    while k < 3:
        Q = gs(B)
        for j in range(k - 1, -1, -1):
            mu = B[k] @ Q[j] / (Q[j] @ Q[j])
            if abs(mu) > 0.5:
                B[k] -= np.round(mu) * B[j]
                Q = gs(B)
        mu = B[k] @ Q[k - 1] / (Q[k - 1] @ Q[k - 1])
        if Q[k] @ Q[k] >= (delta - mu * mu) * (Q[k - 1] @ Q[k - 1]):
            k += 1
        else:
            B[[k, k - 1]] = B[[k - 1, k]]
            k = max(k - 1, 1)
    return B


def gs(B):
    Q = np.zeros_like(B)
    for i in range(3):
        Q[i] = B[i] - sum((B[i] @ Q[j]) / (Q[j] @ Q[j]) * Q[j] for j in range(i))
    return Q


def sums(B, frac):
    B = np.asarray(B, float)
    pos = np.asarray(frac, float) @ B
    B = lll(B)
    pos = (pos @ np.linalg.inv(B)) % 1.0 @ B
    # energy at optimal scale is scale-free: rescale to nearest-neighbour 1
    g = [np.arange(-2, 3)] * 3
    s = r2_min(np.stack(np.meshgrid(*g, indexing="ij"), -1).reshape(-1, 3) @ B, pos)
    B, pos = B / s, pos / s
    nat = len(pos)
    Binv = np.linalg.inv(B)
    span = np.linalg.norm(pos[:, None, :] - pos[None, :, :], axis=2).max()
    Rr = R + span
    lim = [int(np.ceil(Rr * np.linalg.norm(Binv[:, k]))) + 1 for k in range(3)]
    if np.prod([2 * l + 1 for l in lim]) > 2e7:
        return None, None, None, None
    g = [np.arange(-l, l + 1) for l in lim]
    N = np.stack(np.meshgrid(*g, indexing="ij"), -1).reshape(-1, 3) @ B
    rho = nat / abs(np.linalg.det(B))
    S = {6: 0.0, 12: 0.0}
    for i in range(nat):
        for j in range(nat):
            d = N + (pos[j] - pos[i])
            r2 = np.einsum("ij,ij->i", d, d)
            r2 = r2[(r2 > 1e-12) & (r2 <= R * R)]
            S[6] += np.sum(r2 ** -3)
            S[12] += np.sum(r2 ** -6)
    for n in (6, 12):
        S[n] = S[n] / nat + 4 * np.pi * rho * R ** (3 - n) / (n - 3)
    return S[6], S[12], -S[6] ** 2 / (2 * S[12]), r2_min(N, pos)


def r2_min(N, pos):
    m = np.inf
    for i in range(len(pos)):
        for j in range(len(pos)):
            d = N + (pos[j] - pos[i])
            r2 = np.einsum("ij,ij->i", d, d)
            r2 = r2[r2 > 1e-12]
            m = min(m, r2.min())
    return np.sqrt(m)


def nr9(H, d):
    # 9R, hexagonal setting: 9 layers, 3 atoms per rhombohedral cell.
    # Hagg (+,-,+) (cyclic shift of (+,+,-)), offsets C|A,B,A,B,...: layer 0
    # has unlike neighbours (c-type), layers 1, 2 like neighbours (h-type).
    # c at 0, h at H+d, 2H-d: h-h spacing H-2d, both c-h spacings H+d.
    a1 = np.array([1.0, 0, 0]); a2 = np.array([0.5, np.sqrt(3) / 2, 0])
    sig = [1, -1, 1]
    s = [0]
    for k in range(8):
        s.append((s[-1] + sig[k % 3]) % 3)
    z = []
    for k in range(9):
        blk, r = divmod(k, 3)
        z.append(3 * blk * H + [0.0, H + d, 2 * H - d][r])
    pos = [s[k] / 3 * (a1 + a2) + np.array([0, 0, z[k]]) for k in range(9)]
    c = np.array([0, 0, 9 * H])
    B = np.array([a1, a2, c])
    frac = np.array(pos) @ np.linalg.inv(B)
    return B, frac


def x_to_struct(x):
    L00, L10, L11, L20, L21, L22 = x[:6]
    B = np.array([[L00, 0, 0], [L10, L11, 0], [L20, L21, L22]])
    frac = np.array([[0, 0, 0], x[6:9], x[9:12]])
    return B, frac


def one(x):
    return sums(*x_to_struct(x))


if __name__ == "__main__":
    if sys.argv[1] == "run11":
        from multiprocessing import Pool
        data = json.load(open(sys.argv[2]))
        if len(sys.argv) > 4:
            data = data[:int(sys.argv[4])]
        with Pool(int(sys.argv[3]) if len(sys.argv) > 3 else 1) as pool:
            out = pool.imap(one, [rec["x"] for rec in data])
            for rec, (s6, s12, E, rmin) in zip(data, out):
                if E is None:
                    print("i=%4d tag=%-7s e_file=%.12f skipped (box too large)" % (rec["i"], rec["tag"], rec["e"]), flush=True)
                    continue
                print("i=%4d tag=%-7s e_file=%.12f e_mine=%.12f diff=%.2e S6(nn=1)=%.9f S12(nn=1)=%.9f"
                  % (rec["i"], rec["tag"], rec["e"], E, E - rec["e"], s6 * rmin ** 6, s12 * rmin ** 12), flush=True)
    elif sys.argv[1] == "json9r":
        # 9r.json: rational cell rows and atoms; atoms read as fractional
        from fractions import Fraction
        d = json.load(open(sys.argv[2]))
        B = np.array([[float(Fraction(v)) for v in row] for row in d["cell"]])
        frac = np.array([[float(Fraction(v)) for v in row] for row in d["atoms"]])
        s6, s12, E, rmin = sums(B, frac)
        print("9r.json (atoms fractional, R=%g): E=%.10f nn=%.8f" % (R, E, rmin))
    elif sys.argv[1] == "relax9r":
        H0 = np.sqrt(2 / 3)
        for H, d in [(H0, 0.0)]:
            B, frac = nr9(H, d)
            print("ideal 9R (R=%g): E=%.10f" % (R, sums(B, frac)[2]))
        for name, sg in [("FCC", None)]:
            B = np.array([[0, .5, .5], [.5, 0, .5], [.5, .5, 0]]) * np.sqrt(2)
            print("FCC (R=%g): E=%.10f" % (R, sums(B, [[0, 0, 0]])[2]))
        f = lambda p: sums(*nr9(p[0], p[1]))[2]
        res = minimize(f, [H0, 0.0], method="Nelder-Mead",
                       options={"xatol": 1e-7, "fatol": 1e-12, "maxiter": 400})
        print("relaxed 9R: H=%.8f d=%.3e H/H0=%.8f E=%.10f" % (res.x[0], res.x[1], res.x[0] / H0, res.fun))
