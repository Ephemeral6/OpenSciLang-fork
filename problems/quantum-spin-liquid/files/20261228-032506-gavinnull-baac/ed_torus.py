"""Independent ED of the spin-1/2 J1-J2 model on the 4x4 torus (and open 4x4 control).
S = sigma/2, H = sum_nn S_i.S_j + g sum_nnn S_i.S_j, each unordered pair once.
Site i = x + 4y. Sz_tot = 0 sector (12870 states), momentum blocks by translation.
Usage: python ed_torus.py   (also imported by scan.py, refine.py, hidden.py, dup.py)
"""
import sys, os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import scipy.sparse as sp
import scipy.linalg as la

L = 4; N = 16
def site(x, y): return (x % L) + L * (y % L)

def bonds_torus(dup=False):
    nn, nnn = [], []
    for y in range(L):
        for x in range(L):
            i = site(x, y)
            nn += [tuple(sorted((i, site(x + 1, y)))), tuple(sorted((i, site(x, y + 1))))]
            nnn += [tuple(sorted((i, site(x + 1, y + 1)))), tuple(sorted((i, site(x + 1, y - 1))))]
    if dup: nn.append(nn[0])
    return nn, nnn

def bonds_open():
    nn, nnn = [], []
    for y in range(L):
        for x in range(L):
            if x + 1 < L: nn.append((site(x, y), site(x + 1, y)))
            if y + 1 < L: nn.append((site(x, y), site(x, y + 1)))
            if x + 1 < L and y + 1 < L:
                nnn += [(site(x, y), site(x + 1, y + 1)), (site(x + 1, y), site(x, y + 1))]
    return nn, nnn

states = np.array([s for s in range(1 << N) if bin(s).count("1") == N // 2], dtype=np.int64)
D = len(states)

def bond_op(i, j):
    bi = (states >> i) & 1; bj = (states >> j) & 1
    diag = np.where(bi == bj, 0.25, -0.25)
    m = bi != bj
    t = states[m] ^ ((1 << i) | (1 << j))
    rows = np.nonzero(m)[0]; cols = np.searchsorted(states, t)
    return (sp.diags(diag) + sp.csr_matrix((0.5 * np.ones(len(rows)), (rows, cols)), shape=(D, D))).tocsr()

def ham(bonds):
    H = sp.csr_matrix((D, D))
    for (i, j) in bonds: H = H + bond_op(i, j)
    return H.tocsr()

def perm_states(sitemap):
    """sitemap[i] = image site of i; returns index permutation of basis."""
    t = np.zeros_like(states)
    for i in range(N): t |= ((states >> i) & 1) << sitemap[i]
    return np.searchsorted(states, t)

def sitemap_of(f):
    return [site(*f(i % L, i // L)) for i in range(N)]

# translations
TR = {(a, b): perm_states(sitemap_of(lambda x, y, a=a, b=b: (x + a, y + b))) for a in range(L) for b in range(L)}
# point group about site 0 (C4v)
PG = {"E": lambda x, y: (x, y), "C4": lambda x, y: (-y, x), "C2": lambda x, y: (-x, -y), "C4^3": lambda x, y: (y, -x),
      "Mx": lambda x, y: (-x, y), "My": lambda x, y: (x, -y), "Md": lambda x, y: (y, x), "Md'": lambda x, y: (-y, -x)}
PGP = {k: perm_states(sitemap_of(f)) for k, f in PG.items()}

KS = [(kx, ky) for kx in range(L) for ky in range(L)]  # k = 2pi/4 * (kx,ky)
STAR_REPS = [(0, 0), (2, 2), (2, 0), (1, 0), (1, 1), (1, 2)]

def momentum_basis(k):
    imgs = np.array([TR[(a, b)] for a in range(L) for b in range(L)])  # 16 x D
    phases = np.array([np.exp(-2j * np.pi * (k[0] * a + k[1] * b) / L) for a in range(L) for b in range(L)])
    rep = imgs.min(axis=0)
    reps = np.unique(rep)
    cols, rows, vals = [], [], []
    c = 0
    for r in reps:
        v = {}
        for t in range(16):
            idx = imgs[t, r]
            v[idx] = v.get(idx, 0) + phases[t]
        nrm = np.sqrt(sum(abs(z) ** 2 for z in v.values()))
        if nrm < 1e-9: continue
        for idx, z in v.items():
            if abs(z) > 1e-12:
                rows.append(idx); cols.append(c); vals.append(z / nrm)
        c += 1
    return sp.csr_matrix((vals, (rows, cols)), shape=(D, c))

def kgroup_ops(k):
    """point-group ops leaving k invariant (mod 2pi)."""
    out = []
    for name, f in PG.items():
        kk = f(*k)
        if (kk[0] - k[0]) % L == 0 and (kk[1] - k[1]) % L == 0: out.append(name)
    return out

def perm_matrix(p):
    return sp.csr_matrix((np.ones(D), (p, np.arange(D))), shape=(D, D))

def flip_perm():
    return np.searchsorted(states, states ^ ((1 << N) - 1))

def label_spectrum(Hk, S2k, extra=None, tol=1e-8):
    E, U = la.eigh(Hk)
    out = []; i = 0
    while i < len(E):
        j = i
        while j + 1 < len(E) and E[j + 1] - E[i] < tol: j += 1
        Ub = U[:, i:j + 1]
        s2, W = la.eigh(Ub.conj().T @ S2k @ Ub)
        Ub = Ub @ W
        # group by S
        a = 0
        while a < len(s2):
            b = a
            while b + 1 < len(s2) and abs(s2[b + 1] - s2[a]) < 1e-6: b += 1
            S = (-1 + np.sqrt(1 + 4 * s2[a])) / 2
            rec = dict(E=float(np.mean(E[i:j + 1])), S=int(round(S)), mult=b - a + 1, Ssq=float(s2[a]))
            if extra:
                Uc = Ub[:, a:b + 1]
                rec["chi"] = {nm: complex(np.trace(Uc.conj().T @ M @ Uc)) for nm, M in extra.items()}
            out.append(rec)
            a = b + 1
        i = j + 1
    return E, U, out

def main():
    nn, nnn = bonds_torus()
    print("torus bonds: nn", len(nn), "unique", len(set(nn)), "| nnn", len(nnn), "unique", len(set(nnn)),
          "| overlap", len(set(nn) & set(nnn)))
    d2 = lambda i, j: min(((i % 4 - j % 4) % 4), ((j % 4 - i % 4) % 4)) ** 2 + min(((i // 4 - j // 4) % 4), ((j // 4 - i // 4) % 4)) ** 2
    print("nn squared lengths", sorted(set(d2(i, j) for i, j in nn)), "nnn", sorted(set(d2(i, j) for i, j in nnn)))
    H1 = ham(nn); H2 = ham(nnn)
    S2 = ham([(i, j) for i in range(N) for j in range(i + 1, N)]) * 2 + 0.75 * N * sp.identity(D)
    from scipy.sparse.linalg import eigsh
    rng = np.random.default_rng(1)
    v0 = rng.standard_normal(D)
    e = eigsh(H1, k=1, which="SA", v0=v0, tol=0)[0][0]
    print("g=0 torus E0 (eigsh Sz=0) = %.12f" % e)
    nd, _ = bonds_torus(dup=True)
    e2 = eigsh(ham(nd), k=1, which="SA", v0=v0, tol=0)[0][0]
    print("control: nn bond", nn[0], "added twice: nn count", len(nd), "unique", len(set(nd)), "E0 = %.12f" % e2)
    # open control
    on, onn = bonds_open()
    print("open bonds: nn", len(on), "nnn", len(onn))
    O1 = ham(on); O2 = ham(onn)
    P = {nm: perm_matrix(PGP[nm]) for nm in PG}
    F = perm_matrix(flip_perm())
    Vs = {k: momentum_basis(k) for k in KS}
    print("block dims", {k: Vs[k].shape[1] for k in KS}, "sum", sum(Vs[k].shape[1] for k in KS))
    pos = [(i % L, i // L) for i in range(N)]
    for g in [0.0, 0.5, 0.55, 1.0]:
        print("\n================ g = %.2f ================" % g)
        H = (H1 + g * H2).tocsr()
        levels = []
        gs = None
        for k in KS:
            V = Vs[k]
            Hk = (V.conj().T @ H @ V).toarray(); Hk = (Hk + Hk.conj().T) / 2
            S2k = (V.conj().T @ S2 @ V).toarray()
            ops = {nm: (V.conj().T @ P[nm] @ V).toarray() for nm in kgroup_ops(k)}
            ops["flip"] = (V.conj().T @ F @ V).toarray()
            E, U, lab = label_spectrum(Hk, S2k, extra=ops)
            res = np.linalg.norm(Hk @ U[:, :20] - U[:, :20] * E[:20], axis=0).max()
            for r in lab:
                r["k"] = k; levels.append(r)
            if gs is None or E[0] < gs[0]: gs = (E[0], k, V @ U[:, 0])
        # multiplets: each (E,S) in a given k counts mult times; total degeneracy over Sz
        levels.sort(key=lambda r: r["E"])
        E0 = levels[0]["E"]
        print("E0 = %.12f  E0/N = %.12f  GS k = %s" % (E0, E0 / N, str(gs[1])))
        # check star equivalence
        # group distinct energies
        print("lowest levels (E, E-E0, S, k list, degeneracy incl. 2S+1):")
        groups = []
        for r in levels:
            if groups and abs(r["E"] - groups[-1][0]) < 1e-8: groups[-1][1].append(r)
            else: groups.append((r["E"], [r]))
        for Eg, rs in groups[:16]:
            deg = sum(r["mult"] * (2 * r["S"] + 1) for r in rs)
            desc = "; ".join("S=%d k=(%d,%d)pi/2 m=%d flip=%+.0f %s" % (r["S"], r["k"][0], r["k"][1], r["mult"], r["chi"]["flip"].real,
                     " ".join("%s:%+.0f" % (nm, v.real) for nm, v in r["chi"].items() if nm not in ("flip", "E"))) for r in rs)
            print("  %.10f  %.10f  deg=%d  | %s" % (Eg, Eg - E0, deg, desc))
        # observables in GS
        psi = gs[2]; psi = psi / np.linalg.norm(psi)
        print("GS residual", np.linalg.norm(H @ psi - E0 * psi), "<S^2>", np.vdot(psi, S2 @ psi).real)
        C = np.zeros((N, N))
        for i in range(N):
            for j in range(N):
                C[i, j] = 0.75 if i == j else np.vdot(psi, bond_op(min(i, j), max(i, j)) @ psi).real
        Sq = lambda q: sum(np.exp(1j * (q[0] * (pos[i][0] - pos[j][0]) + q[1] * (pos[i][1] - pos[j][1]))) * C[i, j]
                           for i in range(N) for j in range(N)).real / N
        print("S(pi,pi) = %.10f  S(pi,0) = %.10f  S(0,pi) = %.10f  m2=S(pi,pi)/N = %.10f" % (Sq((np.pi, np.pi)), Sq((np.pi, 0)), Sq((0, np.pi)), Sq((np.pi, np.pi)) / N))
        print("<S0.Sj> j=0..15:", " ".join("%.10f" % C[0, j] for j in range(N)))
        print("bond sum check: sum_nn C + g sum_nnn C - E0 =", sum(C[i, j] for i, j in nn) + g * sum(C[i, j] for i, j in nnn) - E0)
        b0 = (site(1, 1), site(2, 1))
        B0psi = bond_op(*b0) @ psi; eb0 = np.vdot(psi, B0psi).real
        print("connected dimer D(b0,b), b0=(1,1)-(2,1) [sites %d-%d], <B_b0>=%.10f" % (b0[0], b0[1], eb0))
        for (x, y, dx, dy) in [(x, y, 1, 0) for y in range(L) for x in range(L)] + [(x, y, 0, 1) for y in range(L) for x in range(L)]:
            b = tuple(sorted((site(x, y), site(x + dx, y + dy))))
            Bpsi = bond_op(*b) @ psi
            Dv = np.vdot(B0psi, Bpsi).real - eb0 * np.vdot(psi, Bpsi).real
            print("   %s (%d,%d)-(%d,%d): D = %+.10f" % ("h" if dx else "v", x, y, (x + dx) % 4, (y + dy) % 4, Dv))
        # open control
        Ho = (O1 + g * O2).tocsr()
        eo, vo = eigsh(Ho, k=6, which="SA", v0=v0, tol=0)
        print("OPEN 4x4: E0 = %.12f E0/N = %.12f ; lowest Sz=0 levels:" % (eo[0], eo[0] / N), " ".join("%.10f" % x for x in eo))
        po = vo[:, 0]
        Co = np.array([[0.75 if i == j else np.vdot(po, bond_op(min(i, j), max(i, j)) @ po).real for j in range(N)] for i in range(N)])
        Sqo = sum(np.exp(1j * np.pi * (pos[i][0] - pos[j][0] + pos[i][1] - pos[j][1])) * Co[i, j] for i in range(N) for j in range(N)).real / N
        print("OPEN S(pi,pi) = %.10f" % Sqo)

if __name__ == "__main__":
    main()
