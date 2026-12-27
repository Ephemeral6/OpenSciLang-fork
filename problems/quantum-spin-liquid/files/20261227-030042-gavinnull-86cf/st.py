"""Independent J1-J2 Heisenberg ED on periodic N=16,18,20 tori.

Method (deliberately different from the record under review): no momentum
blocks.  Work in the full S^z_tot=0 sector, split only by global spin
inversion F (eigenvalue (-1)^(N/2-S) for a state of total spin S), so the
"even-S" sector holds singlets/quintets and the "odd-S" sector triplets.
S(S+1) of each eigenvector is computed as ||S^+ psi||^2 (valid at S^z=0).
Momentum / C4 labels come from <psi|T|psi>, <psi|R|psi> by site permutation.

H = sum_NN S_i.S_j + g sum_NNN S_i.S_j,  S = sigma/2.
Usage:  python st.py N mode [args]
  mode scan g0 g1 dg      -> crossing scan + brentq roots
  mode at g1 g2 ...       -> energies / gaps / labels / M^2 at given g
  mode neg                -> negative controls
"""
import sys, itertools, json
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.optimize import brentq

CLUSTERS = {16: ((4, 0), (0, 4)), 18: ((3, 3), (3, -3)), 20: ((4, 2), (-2, 4))}


def lattice(N, nnn_shifts=((1, 1), (1, -1))):
    L1, L2 = CLUSTERS[N]
    det = L1[0] * L2[1] - L1[1] * L2[0]
    assert abs(det) == N

    def frac(x, y):  # exact rational fractional coords times det
        a = x * L2[1] - y * L2[0]
        b = -x * L1[1] + y * L1[0]
        return a % det, b % det  # canonical class label (a*?,b*?) mod det

    sites, index = [], {}
    R = 2 * max(map(abs, L1 + L2)) + 2
    for x in range(-R, R + 1):
        for y in range(-R, R + 1):
            key = frac(x, y)
            if key not in index:
                index[key] = len(sites)
                sites.append((x, y))
    assert len(sites) == N, len(sites)
    idx = lambda x, y: index[frac(x, y)]

    def bonds(shifts):
        out = set()
        for (x, y) in sites:
            for dx, dy in shifts:
                i, j = idx(x, y), idx(x + dx, y + dy)
                assert i != j
                out.add((min(i, j), max(i, j)))
        return sorted(out)

    nn = bonds(((1, 0), (0, 1)))
    nnn = bonds(nnn_shifts)
    perm = lambda f: np.array([idx(*f(x, y)) for (x, y) in sites])
    syms = {'Tx': perm(lambda x, y: (x + 1, y)), 'Ty': perm(lambda x, y: (x, y + 1)),
            'C4': perm(lambda x, y: (-y, x))}
    return sites, nn, nnn, syms


def basis(N, nup):
    states = np.array(sorted(sum(1 << i for i in c) for c in itertools.combinations(range(N), nup)),
                      dtype=np.int64)
    return states


def permute_states(states, P):
    out = np.zeros_like(states)
    for i, pi in enumerate(P):
        out |= ((states >> i) & 1) << int(pi)
    return out


class Sector:
    def __init__(self, N, nn, nnn, parity):
        self.N = N
        full = basis(N, N // 2)
        mask = (1 << N) - 1
        reps = full[full < (full ^ mask)]
        self.full, self.reps, self.mask, self.parity = full, reps, mask, parity
        self.H1 = self.build(nn)
        self.H2 = self.build(nnn)

    def build(self, bonds):
        reps, mask, p = self.reps, self.mask, self.parity
        n = len(reps)
        diag = np.zeros(n)
        rows, cols, vals = [], [], []
        ar = np.arange(n)
        for (i, j) in bonds:
            bi, bj = (reps >> i) & 1, (reps >> j) & 1
            anti = bi != bj
            diag += np.where(anti, -0.25, 0.25)
            s = reps[anti] ^ ((1 << i) | (1 << j))
            src = ar[anti]
            isrep = s < (s ^ mask)
            tgt = np.where(isrep, s, s ^ mask)
            k = np.searchsorted(reps, tgt)
            assert np.all(reps[k] == tgt)
            rows.append(k); cols.append(src); vals.append(np.where(isrep, 0.5, 0.5 * p))
        rows.append(ar); cols.append(ar); vals.append(diag)
        H = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
        assert abs(H - H.T).max() < 1e-14
        return H

    def expand(self, v):  # sector vector -> full S^z=0 vector (normalised)
        psi = np.zeros(len(self.full))
        k1 = np.searchsorted(self.full, self.reps)
        k2 = np.searchsorted(self.full, self.reps ^ self.mask)
        psi[k1] = v / np.sqrt(2)
        psi[k2] = self.parity * v / np.sqrt(2)
        return psi


def splus_norm2(N, full, psi):
    up = basis(N, N // 2 + 1)
    out = np.zeros(len(up))
    for i in range(N):
        down = ((full >> i) & 1) == 0
        t = np.searchsorted(up, full[down] | (1 << i))
        np.add.at(out, t, psi[down])
    return float(out @ out)


def sym_expect(full, psi, P):
    t = np.searchsorted(full, permute_states(full, P))
    return float(psi[t] @ psi)


def corr_M2(N, sites, full, psi):
    # <S_i.S_j> = 3 <Sz_i Sz_j> for a singlet; M2(Q) as in SZP eq. (2.3) normalisation
    sz = np.array([((full >> i) & 1) - 0.5 for i in range(N)])  # N x dim
    w = psi ** 2
    C = 3 * (sz * w) @ sz.T
    r = np.array(sites, float)
    res = {}
    for name, Q in (('pipi', (np.pi, np.pi)), ('pi0', (np.pi, 0.0))):
        ph = np.exp(1j * (r @ np.array(Q)))
        res[name] = float(np.real(np.conj(ph) @ C @ ph)) / (N * (N + 2))
    return res, C


def lowest(H, k):
    if H.shape[0] <= 2000:
        w, v = np.linalg.eigh(H.toarray()); return w[:k], v[:, :k]
    w, v = eigsh(H, k=k, which='SA', tol=1e-13, ncv=max(4 * k, 40))
    o = np.argsort(w); return w[o], v[:, o]


class Model:
    def __init__(self, N, nnn_shifts=((1, 1), (1, -1))):
        self.N = N
        self.sites, self.nn, self.nnn, self.syms = lattice(N, nnn_shifts)
        pe = (-1) ** (N // 2)  # F eigenvalue for even S
        self.even = Sector(N, self.nn, self.nnn, pe)
        self.odd = Sector(N, self.nn, self.nnn, -pe)

    def levels(self, g, k=6, labels=False):
        out = {}
        for name, sec in (('even', self.even), ('odd', self.odd)):
            w, v = lowest(sec.H1 + g * sec.H2, k)
            lv = []
            for a in range(len(w)):
                psi = sec.expand(v[:, a])
                ss = splus_norm2(self.N, sec.full, psi)
                d = dict(E=float(w[a]), SS=ss)
                if labels:
                    for s, P in self.syms.items():
                        d[s] = sym_expect(sec.full, psi, P)
                lv.append(d)
            out[name] = (lv, v)
        return out

    def key(self, g, k=6):
        L = self.levels(g, k)
        sing = [d['E'] for d in L['even'][0] if abs(d['SS']) < 1e-6]
        trip = [d['E'] for d in L['odd'][0] if abs(d['SS'] - 2) < 1e-6]
        assert len(sing) >= 2, ('need 2 singlets', g, L['even'][0])
        # lowest odd-S state must be the triplet (otherwise flag)
        assert abs(L['odd'][0][0]['SS'] - 2) < 1e-6, ('lowest odd not triplet', g)
        return sing[0], sing[1], trip[0]


def scan(N, g0, g1, dg):
    m = Model(N)
    print(f"N={N} sites={len(m.sites)} NN={len(m.nn)} NNN={len(m.nnn)} dim_even={len(m.even.reps)} dim_odd={len(m.odd.reps)}")
    gs = np.round(np.arange(g0, g1 + 1e-9, dg), 10)
    rows = []
    for g in gs:
        e0, e1, et = m.key(g)
        rows.append((g, e0, e1, et))
        print(f"g={g:.4f} E0={e0:.10f} Es1={e1:.10f} Et={et:.10f} Ds={e1-e0:.6f} Dt={et-e0:.6f} Ds-Dt={e1-et:+.6f}", flush=True)
    f = lambda g: (lambda r: r[1] - r[2])(m.key(g))
    roots = []
    for a, b in zip(rows, rows[1:]):
        if np.sign(a[2] - a[3]) != np.sign(b[2] - b[3]):
            r = brentq(f, a[0], b[0], xtol=1e-12)
            roots.append(r)
            print(f"ROOT singlet-triplet crossing g_st = {r:.10f}")
    return roots


def at(N, glist):
    m = Model(N)
    for g in glist:
        L = m.levels(g, k=6, labels=True)
        print(f"--- N={N} g={g}")
        for name in ('even', 'odd'):
            for d in L[name][0]:
                print(f"  {name:4s} E/N={d['E']/N:.8f} E={d['E']:.9f} S(S+1)={d['SS']:.6f} "
                      f"<Tx>={d['Tx']:+.4f} <Ty>={d['Ty']:+.4f} <C4>={d['C4']:+.4f}")
        sec = m.even
        v0 = L['even'][1][:, 0]
        psi = sec.expand(v0)
        M2, C = corr_M2(N, m.sites, sec.full, psi)
        E_check = sum(C[i, j] for i, j in m.nn) + g * sum(C[i, j] for i, j in m.nnn)
        print(f"  M2(pi,pi)={M2['pipi']:.7f} M2(pi,0)={M2['pi0']:.7f}  E_from_corr={E_check:.9f}")


def gs_label_root(N, a, b):
    """root of E(singlet C4=+1) - E(singlet C4=-1) at k=0 (ground-state level crossing)."""
    m = Model(N)

    def f(g):
        # near a level crossing Lanczos returns mixtures of the C4=+1/-1 states, so take the
        # singlets with the ground-state momentum and diagonalise (C4+C4^-1)/2 inside that subspace
        sec = m.even
        w, v = lowest(sec.H1 + g * sec.H2, 8)
        psis = [sec.expand(v[:, a]) for a in range(len(w))]
        keep = [a for a in range(len(w)) if abs(splus_norm2(N, sec.full, psis[a])) < 1e-6
                and sym_expect(sec.full, psis[a], m.syms['Tx']) * lab_tx > 0.99]
        t = np.searchsorted(sec.full, permute_states(sec.full, m.syms['C4']))
        Rm = np.array([[psis[b][t] @ psis[a] for b in keep] for a in keep])
        c, U = np.linalg.eigh((Rm + Rm.T) / 2)
        Hs = np.diag([w[a] for a in keep])  # Ritz values; H is diagonal in this basis

        def emin(sel):  # lowest eigenvalue of H inside a C4 eigenspace (may be >1-dim)
            Us = U[:, sel]
            return np.linalg.eigvalsh(Us.T @ Hs @ Us).min()
        return emin(c > 0.9) - emin(c < -0.9)
    L = m.levels(a, k=6, labels=True)
    lab_tx = np.sign(L['even'][0][0]['Tx'])
    r = brentq(f, a, b, xtol=1e-12)
    print(f"N={N} ground-state C4 label crossing g_gs = {r:.10f} (f(a)={f(a):+.3e}, f(b)={f(b):+.3e})")


def neg(N):
    g = 0.5
    ref = Model(N).key(g)
    bad = Model(N, nnn_shifts=((1, 1), (2, 1)))
    print(f"N={N} wrong NNN shift (2,1): bonds NNN={len(bad.nnn)}; E0/N good={ref[0]/N:.6f} bad={bad.key(g)[0]/N:.6f}")
    # wrong F parity: put singlets in the odd-labelled sector -> S(S+1) test must flag
    m = Model(N)
    w, v = lowest(m.odd.H1 + g * m.odd.H2, 2)
    ss = splus_norm2(N, m.odd.full, m.odd.expand(v[:, 0]))
    print(f"N={N} sector with F=-(-1)^(N/2): lowest S(S+1)={ss:.6f} (singlet would be 0) -> key() asserts would fail")


def gx(N, a, b):
    m = Model(N)

    def f(g):
        w, v = lowest(m.even.H1 + g * m.even.H2, 2)
        M2, _ = corr_M2(N, m.sites, m.even.full, m.even.expand(v[:, 0]))
        return M2['pipi'] - M2['pi0']
    r = brentq(f, a, b, xtol=1e-10)
    print(f"N={N} M2(pi,pi)=M2(pi,0) at g_x = {r:.8f}")


def krobust(N, glist):
    m = Model(N)
    for g in glist:
        a = m.key(g, k=6)
        b = m.key(g, k=12)
        print(f"N={N} g={g} k=6 {a} | k=12 {b} | maxdiff={max(abs(x-y) for x,y in zip(a,b)):.2e}")


if __name__ == '__main__':
    N, mode = int(sys.argv[1]), sys.argv[2]
    if mode == 'scan':
        scan(N, *map(float, sys.argv[3:6]))
    elif mode == 'at':
        at(N, [float(x) for x in sys.argv[3:]])
    elif mode == 'gsroot':
        gs_label_root(N, float(sys.argv[3]), float(sys.argv[4]))
    elif mode == 'neg':
        neg(N)
    elif mode == 'root':  # brentq of Es1-Et on a bracket, then sign check at r -/+ 1e-6
        m = Model(N)
        f = lambda g: (lambda r: r[1] - r[2])(m.key(g))
        a, b = float(sys.argv[3]), float(sys.argv[4])
        r = brentq(f, a, b, xtol=1e-12)
        print(f"N={N} ROOT g_st = {r:.10f}; f(r-1e-6)={f(r-1e-6):+.3e} f(r+1e-6)={f(r+1e-6):+.3e}")
    elif mode == 'pts':  # evaluate the scan quantities at an explicit list of g
        m = Model(N)
        for g in map(float, sys.argv[3:]):
            e0, e1, et = m.key(g)
            print(f"g={g:.6f} E0={e0:.10f} Es1={e1:.10f} Et={et:.10f} Ds={e1-e0:.6f} Dt={et-e0:.6f} Ds-Dt={e1-et:+.6f}", flush=True)
    elif mode == 'gx':
        gx(N, float(sys.argv[3]), float(sys.argv[4]))
    elif mode == 'krobust':
        krobust(N, [float(x) for x in sys.argv[3:]])
