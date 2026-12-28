"""Independent ED for the open-boundary J1-J2 crossing with weak wrap-around bonds.

Bonds are generated from absolute coordinate differences (|dx|,|dy|) over all pairs i<j,
i = x + Lx*y.  Singlets: second-lowest state of the spin-flip-even block of Sz=0
(reduced basis |s>+|~s>, even total spin).  Triplet: lowest state of Sz=1.
Usage: python edx.py Lx Ly a b g0 [nit]
"""
import sys, time
from itertools import combinations
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh


def bonds(Lx, Ly):
    cls = {}
    N = Lx * Ly
    for i, j in combinations(range(N), 2):
        dx = abs(i % Lx - j % Lx); dy = abs(i // Lx - j // Lx)
        d = (dx, dy)
        if d in ((1, 0), (0, 1)): k = 'nn_in'
        elif d == (1, 1): k = 'dg_in'
        elif d == (Lx - 1, 0): k = 'nn_x'
        elif d == (0, Ly - 1): k = 'nn_y'
        elif d == (Lx - 1, 1): k = 'dg_x'
        elif d == (1, Ly - 1): k = 'dg_y'
        elif d == (Lx - 1, Ly - 1): k = 'dg_xy'
        else: continue
        cls.setdefault(k, []).append((i, j))
    return cls


def states_with(N, nup):
    s = np.array([sum(1 << b for b in c) for c in combinations(range(N), nup)], dtype=np.int64)
    s.sort()
    return s


def popcount_bit(s, i):
    return (s >> i) & 1


def build(N, basis, idx_of, bondlist, rep=None):
    """Sparse matrix of sum_bonds S_i.S_j on given basis.
    If rep is given (spin-flip even block), basis are representatives and
    idx_of maps arbitrary states -> rep index via min(t, ~t)."""
    D = len(basis)
    diag = np.zeros(D)
    rows, cols, vals = [], [], []
    ar = np.arange(D)
    for i, j in bondlist:
        bi = popcount_bit(basis, i); bj = popcount_bit(basis, j)
        same = bi == bj
        diag += np.where(same, 0.25, -0.25)
        src = ar[~same]
        t = basis[~same] ^ ((1 << i) | (1 << j))
        rows.append(idx_of(t)); cols.append(src); vals.append(np.full(len(src), 0.5))
    rows.append(ar); cols.append(ar); vals.append(diag)
    M = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(D, D))
    return M


class Model:
    def __init__(self, Lx, Ly):
        self.Lx, self.Ly = Lx, Ly
        N = self.N = Lx * Ly
        self.cls = bonds(Lx, Ly)
        full = (1 << N) - 1
        s0 = states_with(N, N // 2)
        reps = s0[s0 < (s0 ^ full)]
        self.reps = reps
        def idx_even(t):
            r = np.minimum(t, t ^ full)
            k = np.searchsorted(reps, r)
            assert np.all(reps[k] == r)
            return k
        s1 = states_with(N, N // 2 + 1)
        self.s1 = s1
        def idx1(t):
            k = np.searchsorted(s1, t)
            assert np.all(s1[k] == t)
            return k
        self.Me = {k: build(N, reps, idx_even, b) for k, b in self.cls.items()}
        self.M1 = {k: build(N, s1, idx1, b) for k, b in self.cls.items()}
        self.idx_even, self.idx1 = idx_even, idx1

    def coefs(self, g, a, b):
        return {'nn_in': 1.0, 'dg_in': g, 'nn_x': a, 'nn_y': a,
                'dg_x': g * b, 'dg_y': g * b, 'dg_xy': g * b}

    def H(self, Ms, g, a, b):
        c = self.coefs(g, a, b)
        H = None
        for k, M in Ms.items():
            if c[k] == 0.0: continue
            H = c[k] * M if H is None else H + c[k] * M
        return H.tocsr()

    def solve(self, g, a, b, tol=1e-14):
        He = self.H(self.Me, g, a, b)
        H1 = self.H(self.M1, g, a, b)
        rng = np.random.default_rng(12345)
        we, ve = eigsh(He, k=3, which='SA', tol=tol, v0=rng.standard_normal(He.shape[0]))
        o = np.argsort(we); we, ve = we[o], ve[:, o]
        w1, v1 = eigsh(H1, k=2, which='SA', tol=tol, v0=rng.standard_normal(H1.shape[0]))
        o = np.argsort(w1); w1, v1 = w1[o], v1[:, o]
        vs, vt = ve[:, 1], v1[:, 0]
        res_s = np.linalg.norm(He @ vs - we[1] * vs)
        res_t = np.linalg.norm(H1 @ vt - w1[0] * vt)
        ex_s = {k: vs @ (M @ vs) for k, M in self.Me.items()}
        ex_t = {k: vt @ (M @ vt) for k, M in self.M1.items()}
        return dict(E0=we[0], Es=we[1], Es2=we[2], Et=w1[0], Et2=w1[1], res_s=res_s, res_t=res_t,
                    ex_s=ex_s, ex_t=ex_t, vs=vs, vt=vt)

    def S2_even(self, v):
        """<S^2> for a vector in the reduced even basis (normalised as |s>+|~s> over sqrt2)."""
        N = self.N
        allp = list(combinations(range(N), 2))
        acc = 0.0
        reps = self.reps
        for i, j in allp:
            bi = popcount_bit(reps, i); bj = popcount_bit(reps, j)
            same = bi == bj
            w = np.where(same, 0.25, -0.25)
            acc += np.dot(v * v, w)
            t = reps[~same] ^ ((1 << i) | (1 << j))
            acc += 0.5 * np.dot(v[self.idx_even(t)], v[~same])
        return 0.75 * N + 2 * acc

    def S2_1(self, v):
        N = self.N
        acc = 0.0
        s1 = self.s1
        for i, j in combinations(range(N), 2):
            bi = popcount_bit(s1, i); bj = popcount_bit(s1, j)
            same = bi == bj
            acc += np.dot(v * v, np.where(same, 0.25, -0.25))
            t = s1[~same] ^ ((1 << i) | (1 << j))
            acc += 0.5 * np.dot(v[self.idx1(t)], v[~same])
        return 0.75 * N + 2 * acc


def derivs(r, g, b):
    dX = {k: r['ex_s'][k] - r['ex_t'][k] for k in r['ex_s']}
    dFdg = dX['dg_in'] + b * (dX['dg_x'] + dX['dg_y'] + dX['dg_xy'])
    sens = {'nn_x': -dX['nn_x'] / dFdg, 'nn_y': -dX['nn_y'] / dFdg,
            'dg_x': -g * dX['dg_x'] / dFdg, 'dg_y': -g * dX['dg_y'] / dFdg,
            'dg_xy': -g * dX['dg_xy'] / dFdg}
    return dFdg, sens


if __name__ == '__main__':
    Lx, Ly = int(sys.argv[1]), int(sys.argv[2])
    a, b, g = float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
    nit = int(sys.argv[6]) if len(sys.argv) > 6 else 8
    t0 = time.time()
    m = Model(Lx, Ly)
    print(f'{Lx}x{Ly} a={a} b={b}; counts', {k: len(v) for k, v in m.cls.items()},
          'dim_even', len(m.reps), 'dim_Sz1', len(m.s1), f'build {time.time()-t0:.0f}s', flush=True)
    for it in range(nit):
        r = m.solve(g, a, b)
        F = r['Es'] - r['Et']
        dFdg, sens = derivs(r, g, b)
        print(f'it{it} g={g:.13f} F={F:+.3e} dF/dg={dFdg:.6f} res_s={r["res_s"]:.1e} res_t={r["res_t"]:.1e} '
              f'E0={r["E0"]:.10f} Es={r["Es"]:.10f} Et={r["Et"]:.10f} Es2-Es={r["Es2"]-r["Es"]:.5f} '
              f'Et2-Et={r["Et2"]-r["Et"]:.5f} t={time.time()-t0:.0f}s', flush=True)
        if abs(F) < 3e-12 or it == nit - 1:
            break
        g = g - F / dFdg
    print('root', f'{g:.12f}', 'sens', {k: round(v, 6) for k, v in sens.items()},
          'NNsum', round(sens['nn_x'] + sens['nn_y'], 6),
          'DGsum', round(sens['dg_x'] + sens['dg_y'] + sens['dg_xy'], 6), flush=True)
    # bracket check at root +-1e-11
    for dg in (-1e-11, 1e-11):
        rr = m.solve(g + dg, a, b)
        print(f'bracket g={g+dg:.13f} F={rr["Es"]-rr["Et"]:+.3e} res {rr["res_s"]:.1e} {rr["res_t"]:.1e}', flush=True)
    print('S2 singlet', round(m.S2_even(r['vs']), 8), 'S2 triplet', round(m.S2_1(r['vt']), 8),
          f't={time.time()-t0:.0f}s', flush=True)
