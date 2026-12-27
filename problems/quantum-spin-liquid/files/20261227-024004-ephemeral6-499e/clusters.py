"""Small-cluster ED for the J1-J2 model on C4-symmetric tori N=16, 18, 20.
Own code (Ephemeral6 / Claude Opus 5.5); uses ed.py from the same folder.
Usage: python clusters.py N task [args]
  tasks: controls | scan gmin gmax dg | roots | obs g1 g2 ...
"""
import sys, time, json
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from scipy.optimize import brentq
from ed import torus_bonds, check_bonds, Basis, bond_operator, total_spin_sq, perm_matrix, momentum_projector

CLUSTERS = {16: ((4, 0), (0, 4)), 18: ((3, 3), (3, -3)), 20: ((4, 2), (-2, 4))}


class Cluster:
    def __init__(self, N, bad_bond=False, phase_factor=1):
        L1, L2 = CLUSTERS[N]
        self.N = N
        self.sites, self.index, self.canon, self.NN, self.NNN = torus_bonds(L1, L2)
        if bad_bond:
            i, j = self.NNN[0]
            x, y = self.sites[i]
            self.NNN[0] = (i, self.index[self.canon((x + 2, y + 1))])
        self.M = np.array([L1, L2], float)  # rows
        # momenta: k with k.L1, k.L2 in 2pi Z
        ks = {}
        Minv = np.linalg.inv(self.M)
        for n1 in range(-N, N + 1):
            for n2 in range(-N, N + 1):
                k = 2 * np.pi * Minv @ np.array([n1, n2])
                kr = tuple(np.round(((k + np.pi) % (2 * np.pi) - np.pi) / np.pi * 1e6).astype(int))  # in units of pi*1e-6
                kr = tuple(1000000 if v == -1000000 else v for v in kr)
                ks[kr] = (k + np.pi) % (2 * np.pi) - np.pi  # exact (unrounded) momentum; key is rounded
        self.ks = sorted(ks)
        self.kvec = ks
        assert len(self.ks) == N, len(self.ks)
        self.trans = []
        for t in self.sites:
            perm = [self.index[self.canon((x + t[0], y + t[1]))] for (x, y) in self.sites]
            self.trans.append((perm, t))
        self.rot = [self.index[self.canon((-y, x))] for (x, y) in self.sites]
        self.phase_factor = phase_factor
        self.cache = {}

    def kname(self, kr):
        f = lambda v: "0" if v == 0 else ("pi" if abs(v) == 1000000 else "%.4fpi" % (v / 1e6))
        return "(%s,%s)" % (f(kr[0]), f(kr[1]))

    def kclasses(self):
        """momenta up to C4 rotation and k->-k (time reversal); returns list of (rep, multiplicity)"""
        rot = lambda k: (-k[1], k[0])
        norm = lambda k: tuple(1000000 if v == -1000000 else v for v in k)
        seen, out = set(), []
        for k in self.ks:
            if k in seen:
                continue
            orb = set()
            q = k
            for _ in range(4):
                orb.add(norm(q)); orb.add(norm(tuple(-v for v in q)))
                q = rot(q)
            orb = {o if o in self.kvec else norm(tuple(((v + 1000000) % 2000000) - 1000000 for v in o)) for o in orb}
            seen |= orb
            out.append((k, len(orb)))
        return out

    def sector_ops(self, nup):
        if nup in self.cache:
            return self.cache[nup]
        B = Basis(self.N, nup)
        H1 = bond_operator(B, self.NN); H2 = bond_operator(B, self.NNN)
        S2 = total_spin_sq(B)
        R = perm_matrix(B, self.rot)
        U, Hk1, Hk2 = {}, {}, {}
        tot = 0
        for k in self.ks:
            kv = self.kvec[k]
            Uk = momentum_projector(B, self.trans, lambda t, kv=kv: self.phase_factor * (kv[0] * t[0] + kv[1] * t[1]))
            tot += Uk.shape[1]
            U[k] = Uk
            Hk1[k] = (Uk.conj().T @ H1 @ Uk).tocsr(); Hk2[k] = (Uk.conj().T @ H2 @ Uk).tocsr()
        if tot != B.D:
            raise RuntimeError("momentum blocks incomplete: %d vs %d" % (tot, B.D))
        self.cache[nup] = dict(B=B, H1=H1, H2=H2, S2=S2, R=R, U=U, Hk1=Hk1, Hk2=Hk2)
        return self.cache[nup]

    def levels(self, k, g, nup, nev):
        o = self.sector_ops(nup)
        A = o["Hk1"][k] + g * o["Hk2"][k]
        n = A.shape[0]
        if n <= 600:
            w, v = np.linalg.eigh(A.toarray()); w, v = w[:nev], v[:, :nev]
        else:
            w, v = sla.eigsh(A, k=min(nev, n - 2), which="SA", tol=1e-12, ncv=max(4 * nev, 40))
            o_ = np.argsort(w); w, v = w[o_], v[:, o_]
        out = []
        for a in range(len(w)):
            psi = o["U"][k] @ v[:, a]
            s2 = np.real(np.vdot(psi, o["S2"] @ psi))
            S = (-1 + np.sqrt(1 + 4 * s2)) / 2
            r = np.vdot(psi, o["R"] @ psi) if k in [(0, 0), (1000000, 1000000)] else np.nan
            out.append(dict(E=w[a], S=S, R=r, psi=psi))
        return out


def summary(cl, g, nev0=8):
    """ground state, lowest excited singlet, lowest triplet (with labels)."""
    nh = cl.N // 2
    singlets, triplets = [], []
    for k, mult in cl.kclasses():
        lev = cl.levels(k, g, nh, nev0)
        for a, L in enumerate(lev):
            if abs(L["S"]) < 1e-6:
                singlets.append((L["E"], k, L["R"], a))
        lt = cl.levels(k, g, nh + 1, 3)
        triplets.append((lt[0]["E"], k, lt[0]["S"]))
    singlets.sort(key=lambda t: t[0]); triplets.sort(key=lambda t: t[0])
    return singlets, triplets


def controls(N):
    cl = Cluster(N)
    print("N=%d sites %d NN %s NNN %s" % (N, len(cl.sites), check_bonds(cl.NN), check_bonds(cl.NNN)))
    # bond length check
    def d2(b):
        best = 99
        (x1, y1), (x2, y2) = cl.sites[b[0]], cl.sites[b[1]]
        for a in range(-2, 3):
            for c in range(-2, 3):
                dx = x2 - x1 + a * cl.M[0, 0] + c * cl.M[1, 0]; dy = y2 - y1 + a * cl.M[0, 1] + c * cl.M[1, 1]
                best = min(best, dx * dx + dy * dy)
        return best
    print("  NN dist^2 set", sorted(set(d2(b) for b in cl.NN)), " NNN dist^2 set", sorted(set(d2(b) for b in cl.NNN)))
    print("  momenta:", ", ".join(cl.kname(k) for k in cl.ks))
    print("  k classes:", [(cl.kname(k), m) for k, m in cl.kclasses()])
    o = cl.sector_ops(N // 2)
    for g in (0.0, 0.3, 0.5, 0.55, 0.6, 0.7):
        El = sla.eigsh(o["H1"] + g * o["H2"], k=1, which="SA", tol=1e-13)[0][0]
        G = cl.levels((0, 0), g, N // 2, 4) + cl.levels((1000000, 1000000), g, N // 2, 4)
        g0 = min(G, key=lambda L: L["E"])
        print("  g=%.2f E0/N lanczos %.8f  Gamma-block %.8f  diff %.1e  S=%.3f C4=%+.3f" % (
            g, El / N, g0["E"] / N, El - g0["E"], g0["S"], np.real(g0["R"])))


def neg(N):
    cl = Cluster(N, bad_bond=True)
    print("N1 bad bond: NNN check", check_bonds(cl.NNN)[:2])
    o = cl.sector_ops(N // 2)
    print("N1 g=0.5 E0/N with one wrong diagonal: %.8f" % (sla.eigsh(o["H1"] + 0.5 * o["H2"], k=1, which="SA")[0][0] / N))
    try:
        Cluster(N, phase_factor=2).sector_ops(N // 2)
        print("N2: no error raised")
    except RuntimeError as e:
        print("N2 raised:", e)


def obs(N, gs):
    cl = Cluster(N)
    r = np.array(cl.sites, float)
    o = cl.sector_ops(N // 2)
    B = o["B"]
    for g in gs:
        lev = cl.levels((0, 0), g, N // 2, 4) + cl.levels((1000000, 1000000), g, N // 2, 4)
        L = min(lev, key=lambda L: L["E"])
        psi = L["psi"]
        C = np.full((N, N), 0.75)
        for i in range(N):
            for j in range(i + 1, N):
                C[i, j] = C[j, i] = np.real(np.vdot(psi, bond_operator(B, [(i, j)]) @ psi))
        def M2(q):
            ph = np.exp(1j * (r @ np.array(q)))
            return np.real(ph @ C @ ph.conj()) / (N * (N + 2))
        print("N=%d g=%.3f E0/N=%.8f C4=%+.0f M2(pi,pi)=%.7f M2(pi,0)=%.7f M2(0,pi)=%.7f" % (
            N, g, L["E"] / N, np.real(L["R"]), M2((np.pi, np.pi)), M2((np.pi, 0)), M2((0, np.pi))), flush=True)


def scan(N, g0, g1, dg):
    cl = Cluster(N)
    rows = []
    for g in np.arange(g0, g1 + 1e-9, dg):
        s, t = summary(cl, g)
        E0 = s[0][0]
        rows.append(dict(g=round(g, 6), E0=E0, gs_k=cl.kname(s[0][1]), gs_C4=float(np.real(s[0][2])),
                         Es=s[1][0], s_k=cl.kname(s[1][1]), s_C4=float(np.real(s[1][2])) if not np.isnan(s[1][2]) else None,
                         Et=t[0][0], t_k=cl.kname(t[0][1]), t_S=float(t[0][2])))
        x = rows[-1]
        print("N=%d g=%.3f E0/N=%.8f gs C4=%+.0f | Ds=%.6f %s C4=%s | Dt=%.6f %s S=%.3f" % (
            N, g, E0 / N, x["gs_C4"], x["Es"] - E0, x["s_k"], x["s_C4"], x["Et"] - E0, x["t_k"], x["t_S"]), flush=True)
    return rows


def lowest_exc_singlet(cl, g):
    s, t = summary(cl, g)
    return s[1][0] - t[0][0], s, t


def roots(N, g0, g1, dg):
    """find all sign changes of (lowest excited singlet - lowest triplet) and changes of the ground-state label (k, C4 sign)."""
    cl = Cluster(N)
    gs = np.arange(g0, g1 + 1e-9, dg)
    prev = None

    def lowest_in(x, k, sgn):
        lev = cl.levels(k, x, N // 2, 10)
        return min(L["E"] for L in lev if abs(L["S"]) < 1e-6 and np.sign(np.real(L["R"])) == sgn)

    for g in gs:
        f, s, t = lowest_exc_singlet(cl, g)
        lab = (s[0][1], np.sign(np.real(s[0][2])))
        E0 = s[0][0]
        print("  g=%.3f E0/N=%.8f gs=%s C4=%+.0f | Ds=%.6f %s C4=%+.2f | Dt=%.6f %s S=%.3f" % (
            g, E0 / N, cl.kname(s[0][1]), lab[1], s[1][0] - E0, cl.kname(s[1][1]), np.nan_to_num(np.real(s[1][2])),
            t[0][0] - E0, cl.kname(t[0][1]), t[0][2]), flush=True)
        if prev is not None:
            if np.sign(f) != np.sign(prev[1]):
                r = brentq(lambda x: lowest_exc_singlet(cl, x)[0], prev[0], g, xtol=1e-12)
                print("N=%d singlet-triplet crossing g_st = %.10f" % (N, r), flush=True)
            if lab != prev[2]:
                (ka, sa), (kb, sb) = prev[2], lab
                r = brentq(lambda x: lowest_in(x, ka, sa) - lowest_in(x, kb, sb), prev[0], g, xtol=1e-12)
                print("N=%d ground-state label change at g_gs = %.10f: %s C4=%+.0f -> %s C4=%+.0f" % (
                    N, r, cl.kname(ka), sa, cl.kname(kb), sb), flush=True)
        prev = (g, f, lab)


if __name__ == "__main__":
    t0 = time.time()
    N = int(sys.argv[1]); task = sys.argv[2]; a = [float(x) for x in sys.argv[3:]]
    if task == "controls":
        controls(N)
    elif task == "neg":
        neg(N)
    elif task == "obs":
        obs(N, a)
    elif task == "scan":
        scan(N, *a)
    elif task == "roots":
        roots(N, *a)
    print("elapsed %.1f s" % (time.time() - t0))
