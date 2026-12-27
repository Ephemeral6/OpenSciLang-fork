"""Symmetry-resolved exact diagonalization of the spin-1/2 J1-J2 model on an Lx x Ly torus.

Sites i = x + Lx*y.  Bonds: from every site, J1 to (x+1,y),(x,y+1); J2 to (x+1,y+1),(x+1,y-1),
coordinates mod Lx, Ly; each unordered pair once.  S = sigma/2, hbar = 1, bit 1 = spin up.
K(u) = (1-u) H1 + u H2,  g = J2/J1 = u/(1-u).
Symmetry: translations (momentum k) and, for Sz = 0, global spin flip Z with eigenvalue (-1)^S
(N/2 even).  Basis |r~> = P|r>/||P|r>||, P = (1/|G|) sum_g chi(g)^* g.
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

POP = np.array([bin(v).count("1") for v in range(256)], dtype=np.int64)


def site(Lx, Ly, x, y):
    return (x % Lx) + Lx * (y % Ly)


def bond_lists(Lx, Ly):
    nn, nnn = [], []
    for y in range(Ly):
        for x in range(Lx):
            i = site(Lx, Ly, x, y)
            nn += [(i, site(Lx, Ly, x + 1, y)), (i, site(Lx, Ly, x, y + 1))]
            nnn += [(i, site(Lx, Ly, x + 1, y + 1)), (i, site(Lx, Ly, x + 1, y - 1))]
    return nn, nnn


def bonds_by_distance(Lx, Ly):
    """Independent rule: all pairs i<j grouped by minimum-image distance^2 (1 or 2)."""
    N = Lx * Ly
    d1, d2 = [], []
    for i in range(N):
        for j in range(i + 1, N):
            dx = (j % Lx - i % Lx) % Lx
            dy = (j // Lx - i // Lx) % Ly
            dx = min(dx, Lx - dx)
            dy = min(dy, Ly - dy)
            r2 = dx * dx + dy * dy
            if r2 == 1:
                d1.append((i, j))
            elif r2 == 2:
                d2.append((i, j))
    return d1, d2


def check_bonds(bl):
    keys = [frozenset(b) for b in bl]
    if any(len(k) != 2 for k in keys):
        raise ValueError("self bond")
    if len(set(keys)) != len(keys):
        raise ValueError("duplicate bond: %d entries, %d unordered pairs" % (len(keys), len(set(keys))))
    return set(keys)


def make_lut(perm, N):
    nb = (N + 7) // 8
    lut = np.zeros((nb, 256), dtype=np.int64)
    for b in range(nb):
        for v in range(256):
            out = 0
            for j in range(8):
                i = 8 * b + j
                if i < N and (v >> j) & 1:
                    out |= 1 << perm[i]
            lut[b, v] = out
    return lut


def apply_lut(lut, s):
    out = lut[0][s & 255]
    for b in range(1, lut.shape[0]):
        out = out | lut[b][(s >> (8 * b)) & 255]
    return out


def popcount(s, N):
    c = np.zeros_like(s)
    for b in range((N + 7) // 8):
        c += POP[(s >> (8 * b)) & 255]
    return c


class Sector:
    """All reps for fixed Sz under translations (x spin flip if Sz = 0)."""

    def __init__(self, Lx, Ly, nup):
        self.Lx, self.Ly, self.N = Lx, Ly, Lx * Ly
        N = self.N
        self.nup = nup
        self.flip = (2 * nup == N)
        allst = np.arange(1 << N, dtype=np.int64)
        self.states = allst[popcount(allst, N) == nup]
        del allst
        self.group = []  # (tx, ty, z)
        self.luts = []
        for ty in range(Ly):
            for tx in range(Lx):
                perm = [site(Lx, Ly, (i % Lx) + tx, (i // Lx) + ty) for i in range(N)]
                lut = make_lut(perm, N)
                for z in ([0, 1] if self.flip else [0]):
                    self.group.append((tx, ty, z))
                    self.luts.append(lut)
        self.mask = (1 << N) - 1
        G = len(self.group)
        st = self.states
        mn = st.copy()
        arg = np.zeros(len(st), dtype=np.int16)
        for gi in range(G):
            im = self.act(gi, st)
            better = im < mn
            mn[better] = im[better]
            arg[better] = gi
        self.reps = st[mn == st]
        self.repidx = np.searchsorted(self.reps, mn).astype(np.int32)
        self.garg = arg
        del mn
        stab = np.zeros((len(self.reps), G), dtype=bool)
        for gi in range(G):
            stab[:, gi] = self.act(gi, self.reps) == self.reps
        self.stab = stab
        self.cache = {}

    def act(self, gi, s):
        out = apply_lut(self.luts[gi], s)
        if self.group[gi][2]:
            out = out ^ self.mask
        return out

    def locate(self, s):
        pos = np.searchsorted(self.states, s)
        assert np.all(self.states[pos] == s)
        return self.repidx[pos], self.garg[pos]

    def exchange_terms(self, bl):
        """Diagonal array and off-diagonal (target, source, g*) for sum over bonds of S_i.S_j."""
        key = tuple(bl)
        if key in self.cache:
            return self.cache[key]
        r = self.reps
        diag = np.zeros(len(r))
        T, S, Gs = [], [], []
        src = np.arange(len(r), dtype=np.int32)
        for (i, j) in bl:
            d = ((r >> i) ^ (r >> j)) & 1
            diag += np.where(d == 1, -0.25, 0.25)
            sel = d == 1
            sp_ = r[sel] ^ ((1 << i) | (1 << j))
            t, gg = self.locate(sp_)
            T.append(t)
            S.append(src[sel])
            Gs.append(gg)
        out = (diag, np.concatenate(T), np.concatenate(S), np.concatenate(Gs))
        self.cache[key] = out
        return out

    def chars(self, mx, my, p):
        out = np.empty(len(self.group), dtype=complex)
        for gi, (tx, ty, z) in enumerate(self.group):
            out[gi] = np.exp(2j * np.pi * (mx * tx / self.Lx + my * ty / self.Ly)) * (p if z else 1)
        return out


class Block:
    """One (momentum, spin-flip parity) block of a Sector."""

    def __init__(self, sec, mx, my, p=1):
        self.sec, self.mx, self.my, self.p = sec, mx, my, p
        ch = sec.chars(mx, my, p)
        self.ch = ch
        G = len(ch)
        n2 = (sec.stab.astype(complex) @ np.conj(ch)).real / G
        self.valid = n2 > 1e-9
        self.norm = np.sqrt(np.where(self.valid, n2, 1.0))
        self.cidx = -np.ones(len(sec.reps), dtype=np.int64)
        self.cidx[self.valid] = np.arange(self.valid.sum())
        self.dim = int(self.valid.sum())
        self.real = bool(np.all(np.abs(ch.imag) < 1e-12))

    def op_from_terms(self, diag, T, S, Gs, amp):
        ok = self.valid[S] & self.valid[T]
        T, S, Gs = T[ok], S[ok], Gs[ok]
        val = amp * np.conj(self.ch[Gs]) * self.norm[T] / self.norm[S]
        rows = np.concatenate([self.cidx[T], np.arange(self.dim)])
        cols = np.concatenate([self.cidx[S], np.arange(self.dim)])
        vals = np.concatenate([val, diag[self.valid].astype(complex)])
        M = sp.coo_matrix((vals, (rows, cols)), shape=(self.dim, self.dim)).tocsr()
        M.sum_duplicates()
        if self.real:
            assert abs(M.imag).max() < 1e-12 if M.nnz else True
            M = M.real.tocsr()
        return M

    def heis(self, bl):
        diag, T, S, Gs = self.sec.exchange_terms(bl)
        return self.op_from_terms(diag, T, S, Gs, 0.5)

    def perm_op(self, perm):
        """Site permutation; valid only if it maps this momentum to itself."""
        sec = self.sec
        lut = make_lut(perm, sec.N)
        r = sec.reps
        s = apply_lut(lut, r)
        t, gg = sec.locate(s)
        src = np.arange(len(r), dtype=np.int32)
        return self.op_from_terms(np.zeros(len(r)), t, src, gg, 1.0)

    def s2(self):
        N = self.sec.N
        pairs = [(i, j) for i in range(N) for j in range(i + 1, N)]
        return 2.0 * self.heis(pairs) + 0.75 * N * sp.identity(self.dim)


def lowest(M, nev, v0=None, tol=1e-13):
    n = M.shape[0]
    if n <= 400:
        A = M.toarray()
        w, v = np.linalg.eigh(A)
        return w[:nev], v[:, :nev]
    w, v = eigsh(M, k=nev, which="SA", tol=tol, v0=v0, ncv=max(2 * nev + 1, 24))
    o = np.argsort(w)
    return w[o], v[:, o]


def reflections(Lx, Ly):
    N = Lx * Ly
    out = {
        "sx": [site(Lx, Ly, -(i % Lx), i // Lx) for i in range(N)],
        "sy": [site(Lx, Ly, i % Lx, -(i // Lx)) for i in range(N)],
    }
    if Lx == Ly:
        out["sd"] = [site(Lx, Ly, i // Lx, i % Lx) for i in range(N)]
    return out
