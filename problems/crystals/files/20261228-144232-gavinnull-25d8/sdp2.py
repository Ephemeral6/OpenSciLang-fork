"""Symmetric best pairwise quadratic minorant (numerical SDP with cutting planes).

Variables: symmetric 3x3 M_X for every bond X from an A site with r <= RFREE (D3h-equivariant,
M_{-X}=M_X on same-sublattice bonds).  Bonds with RFREE < r <= RFIX use the analytic minorant.
Maximise t with e^T M_X e <= mu_X(X.e) (sampled) and P_M(k) >= t G(k) on k-samples in the
irreducible wedge 0<=phi<=30deg, k_z>=0; violated k found by a dense check are added and re-solved.
"""
import numpy as np, sys, os, json, time
import cvxpy as cp
from common import *

delta = float(sys.argv[1])
RFREE = float(os.environ.get('RFREE', '2.9'))
RFIX = float(os.environ.get('RFIX', '8'))
ITERS = int(os.environ.get('ITERS', '5'))
NA, NB = int(os.environ.get('NA', '25')), int(os.environ.get('NB', '12'))
rho = 2 * delta * a

idx = bond_list(RFIX)
Xs = np.array([vec(*b) for b in idx]); rs = np.linalg.norm(Xs, axis=1)
isAA = np.array([b[2] % 2 == 0 for b in idx])
free = np.where(rs <= RFREE)[0]
fpos = {i: j for j, i in enumerate(free)}
key = {tuple(np.round(X, 7)): i for i, X in enumerate(Xs)}
nf = len(free)
print('free bonds', nf, 'all', len(idx), flush=True)

c3 = np.array([[-0.5, -np.sqrt(3) / 2, 0], [np.sqrt(3) / 2, -0.5, 0], [0, 0, 1]])
sh = np.diag([1.0, 1, -1])
sv = np.array([[0.5, np.sqrt(3) / 2, 0], [np.sqrt(3) / 2, -0.5, 0], [0, 0, 1]])
GENS = [c3, sh, sv]

Eb = []
for (i, j) in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]:
    E = np.zeros((3, 3)); E[i, j] = 1; E[j, i] = 1
    Eb.append(E)
Eb = np.array(Eb)
def vecof(Mm):  # inverse of sym6
    return np.array([Mm[0, 0], Mm[1, 1], Mm[2, 2], Mm[0, 1], Mm[0, 2], Mm[1, 2]])
# linear map M -> R M R^T in the 6-basis
def conj6(R):
    return np.array([vecof(R @ E @ R.T) for E in Eb]).T  # columns = images of basis (E has 2 at offdiag? handled below)
# note: basis E_p for off-diagonal has entries 1 at (i,j),(j,i); vecof reads (i,j) entry -> consistent.

m = cp.Variable(6 * nf)
t = cp.Variable()
cons = []
for i in free:
    X = Xs[i]
    for R in GENS:
        j = key[tuple(np.round(R @ X, 7))]
        cons.append(m[6 * fpos[j]:6 * fpos[j] + 6] == conj6(R) @ m[6 * fpos[i]:6 * fpos[i] + 6])
    if isAA[i]:
        j = key[tuple(np.round(-X, 7))]
        cons.append(m[6 * fpos[j]:6 * fpos[j] + 6] == m[6 * fpos[i]:6 * fpos[i] + 6])

def mu(X, c, ns=401):
    q = X @ X
    s = np.linspace(-rho, rho, ns)
    S, C = np.meshgrid(s, c, indexing='ij')
    g = Kf(q, q + 2 * S * C + S ** 2) * (2 * C + S) ** 2 + wp(q)
    return g.min(axis=0)

for i in free:
    X = Xs[i]; r = rs[i]; Xh = X / r
    p1 = np.cross(Xh, [0.3, 0.5, 0.8]); p1 /= np.linalg.norm(p1); p2 = np.cross(Xh, p1)
    als = np.linspace(0, np.pi, NA); bes = np.linspace(0, np.pi, NB, endpoint=False)
    mus = mu(X, r * np.cos(als))
    rows, rhs = [], []
    for ia, al in enumerate(als):
        for be in (bes if 0 < ia < NA - 1 else bes[:1]):
            e = np.cos(al) * Xh + np.sin(al) * (np.cos(be) * p1 + np.sin(be) * p2)
            rows.append([e @ E @ e for E in Eb]); rhs.append(mus[ia])
    cons.append(np.array(rows) @ m[6 * fpos[i]:6 * fpos[i] + 6] <= np.array(rhs))

fixed = np.where(rs > RFREE)[0]
Mfix = np.array([analytic(Xs[i], rho) for i in fixed])
nnI = (rs < 1.2)[:, None, None] * np.eye(3)[None]

def blocks_at(kv, scaled):
    """coefficient tensors so that P(k) = sum_p m_p B_p + Pfix ; returns real 12x12 forms."""
    th = Xs @ kv
    cAA = np.where(isAA, 2 * np.sin(th / 2) ** 2, 0.0)
    ph = np.where(isAA, 0, np.exp(1j * th))
    T = scaleT(np.linalg.norm(kv)) if scaled else np.eye(6)
    def asm(D, C):
        P = np.block([[D, -C], [-C.conj().T, D]])
        P = T.conj().T @ P @ T
        return np.block([[P.real, -P.imag], [P.imag, P.real]])
    Bs = np.zeros((6 * nf, 12, 12))
    for jj, i in enumerate(free):
        for p in range(6):
            E = Eb[p]
            if isAA[i]:
                Bs[6 * jj + p] = asm(cAA[i] * E, 0 * E)
            else:
                Bs[6 * jj + p] = asm(E, ph[i] * E)
    Df = np.einsum('b,bij->ij', cAA[fixed], Mfix) + np.einsum('b,bij->ij', (~isAA[fixed]) * 1.0, Mfix)
    Cf = np.einsum('b,bij->ij', ph[fixed], Mfix)
    Dg = np.einsum('b,bij->ij', cAA, nnI) + np.einsum('b,bij->ij', (~isAA) * 1.0, nnI)
    Cg = np.einsum('b,bij->ij', ph, nnI)
    return Bs, asm(Df + 0j, Cf), asm(Dg + 0j, Cg)

# wedge samples
Kpt = np.array([4 * np.pi / (3 * a), 0, 0]); Mpt = np.array([np.pi / a, np.pi / (np.sqrt(3) * a), 0])
kzmax = np.pi / (2 * h)
def wedge_grid(n, nz):
    out = []
    for i in range(n + 1):
        for j in range(n + 1 - i):
            base = (i / n) * Kpt + (j / n) * Mpt
            for l in range(nz + 1):
                kv = base + np.array([0, 0, kzmax * l / nz])
                if np.linalg.norm(kv) > 0.45:
                    out.append(kv)
    return np.array(out)
def wedge_dirs(nt, nphi):
    out = []
    for th in np.linspace(0, np.pi / 2, nt):
        for ph_ in (np.linspace(0, np.pi / 6, nphi) if th > 0 else [0.0]):
            out.append([np.sin(th) * np.cos(ph_), np.sin(th) * np.sin(ph_), np.cos(th)])
    return np.array(out)

ksamp = [(kv, False) for kv in wedge_grid(6, 4)]
for d in wedge_dirs(7, 4):
    for tt in [1e-3, 0.2, 0.5]:
        ksamp.append((tt * d, True))
dense_out = wedge_grid(16, 10)
dense_in = [(tt * d) for d in wedge_dirs(19, 9) for tt in [1e-3, 0.05, 0.15, 0.3, 0.5]]

def dense_check(M_all):
    AA = Xs[isAA]; AB = Xs[~isAA]
    MAA = M_all[isAA]; MAB = M_all[~isAA]
    GAA = nnI[isAA]; GAB = nnI[~isAA]
    res = []
    for K, sc in [(dense_out, False), (np.array(dense_in), True)]:
        P = symbols(K, AA, MAA, AB, MAB); G = symbols(K, AA, GAA, AB, GAB)
        if sc:
            for i, kv in enumerate(K):
                T = scaleT(np.linalg.norm(kv)); P[i] = T.conj().T @ P[i] @ T; G[i] = T.conj().T @ G[i] @ T
        Li = np.linalg.inv(np.linalg.cholesky(G))
        lam = np.linalg.eigvalsh(Li @ P @ np.conj(np.transpose(Li, (0, 2, 1))))[:, 0]
        for i in np.argsort(lam)[:12]:
            res.append((lam[i], K[i], sc))
    return sorted(res, key=lambda z: z[0])

cache = {}
for it in range(ITERS):
    t0 = time.time()
    pc = []
    for kv, sc in ksamp:
        kk = (tuple(np.round(kv, 12)), sc)
        if kk not in cache:
            cache[kk] = blocks_at(kv, sc)
        Bs, Pf, Gm = cache[kk]
        A = Bs.reshape(len(Bs), -1).T
        expr = cp.reshape(A @ m, (12, 12), order='C') + Pf - t * Gm
        pc.append(0.5 * (expr + expr.T) >> 0)
    prob = cp.Problem(cp.Maximize(t), cons + pc + [t <= 10])
    prob.solve(solver='CLARABEL')
    M_all = np.zeros((len(idx), 3, 3))
    for jj, i in enumerate(free):
        M_all[i] = sym6(m.value[6 * jj:6 * jj + 6])
    M_all[fixed] = Mfix
    worst = dense_check(M_all)
    print('iter', it, 'nk', len(ksamp), prob.status, 't*=%.5f' % t.value, 'dense min=%.5f' % worst[0][0],
          'time %.0f' % (time.time() - t0), flush=True)
    for lam, kv, sc in worst:
        if lam < t.value - 1e-3:
            ksamp.append((kv, sc))
    out = dict(delta=delta, t=float(t.value), dense=float(worst[0][0]), rfree=RFREE, rfix=RFIX,
               bonds=[dict(idx=list(idx[i]), M=m.value[6 * jj:6 * jj + 6].tolist()) for jj, i in enumerate(free)])
    json.dump(out, open(f'sym_{delta}_{RFREE}.json', 'w'))
