"""Independent ED of the spin-1/2 J1-J2 model on the 4x4 torus (Sz=0 sector).

Site i = x + 4y, coordinates mod 4.  J1 bonds: displacements (1,0),(0,1);
J2 bonds: (1,1),(1,-1); each pair counted once (32 + 32 bonds).
S = sigma/2.  H = sum J (Sz Sz + (S+S- + S-S+)/2).
The Sz=0 sector contains every total-spin multiplet, so its lowest eigenvalue
is the global ground-state energy.  Prints E0/N and M^2_N(Q) of Schulz et al.
eq. (2.3) for Q=(pi,pi) and (pi,0) (averaged with (0,pi) over the ground
manifold, see below).
"""
import itertools, sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

L = 4
N = L * L
site = lambda x, y: (x % L) + L * (y % L)
J1b = sorted({tuple(sorted((site(x, y), site(x + dx, y + dy))))
              for x in range(L) for y in range(L) for dx, dy in [(1, 0), (0, 1)]})
J2b = sorted({tuple(sorted((site(x, y), site(x + dx, y + dy))))
              for x in range(L) for y in range(L) for dx, dy in [(1, 1), (1, -1)]})
assert len(J1b) == 2 * N and len(J2b) == 2 * N and not set(J1b) & set(J2b)

states = np.array([s for s in range(1 << N) if bin(s).count('1') == N // 2], dtype=np.int64)
idx = {int(s): k for k, s in enumerate(states)}
D = len(states)
bits = ((states[:, None] >> np.arange(N)) & 1).astype(np.int8)  # 1 = up
sz = bits - 0.5


def bond_ops(bonds):
    diag = np.zeros(D)
    rows, cols = [], []
    for i, j in bonds:
        diag += sz[:, i] * sz[:, j]
        flip = bits[:, i] != bits[:, j]
        src = np.nonzero(flip)[0]
        tgt = states[src] ^ ((1 << i) | (1 << j))
        rows += [idx[int(t)] for t in tgt]
        cols += list(src)
    off = sp.csr_matrix((0.5 * np.ones(len(rows)), (rows, cols)), shape=(D, D))
    return sp.diags(diag) + off


H1, H2 = bond_ops(J1b), bond_ops(J2b)


def m2(vecs, Q):
    # M^2_N(Q) = 1/(N(N+2)) sum_ij <Si.Sj> e^{iQ(Ri-Rj)} = <|S(Q)|^2>/(N(N+2))
    # with S(Q) = sum_i S_i e^{iQ R_i}; for real Q-phases (+-1) S(Q) is Hermitian.
    ph = np.array([np.cos(Q[0] * (i % L) + Q[1] * (i // L)) for i in range(N)])
    szq = sz @ ph  # diagonal Sz(Q)
    out = []
    for v in vecs.T:
        # <S(Q).S(Q)> = 3 <Sz(Q)^2> only for singlets; compute full: Sz part + transverse part
        zz = np.sum(np.abs(v) ** 2 * szq ** 2)
        # S+(Q) S-(Q) + S-(Q) S+(Q) = 2(Sx(Q)^2+Sy(Q)^2)
        w = np.zeros(D)
        for i in range(N):
            for j in range(N):
                if i == j:
                    # S+_i S-_i + S-_i S+_i = 1 (spin 1/2)
                    w += 0.5 * np.abs(v) ** 2 * 1.0 * ph[i] ** 2
                    continue
                flip = bits[:, i] != bits[:, j]
                src = np.nonzero(flip)[0]
                tgt = np.array([idx[int(t)] for t in states[src] ^ ((1 << i) | (1 << j))])
                # (S+_i S-_j + S-_i S+_j)/2 element 1/2 between flipped pair
                w[src] += 0.5 * ph[i] * ph[j] * v[src] * v[tgt]
        out.append(zz + w.sum())
    return np.array(out) / (N * (N + 2))


gs = [-1.0, -0.5, 0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.55, 0.6, 0.65, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5, 2.0]
gs += [0.45, 0.48, 0.52]
want_m = '--m' in sys.argv
for g in gs:
    H = (H1 + g * H2).tocsr()
    w, v = sla.eigsh(H, k=4, which='SA', tol=1e-14, ncv=60)
    o = np.argsort(w); w, v = w[o], v[:, o]
    res = np.linalg.norm(H @ v[:, 0] - w[0] * v[:, 0])
    deg = int(np.sum(w - w[0] < 1e-9))
    line = f"g={g:5.2f} E0={w[0]:.12f} E0/N={w[0]/N:.12f} gap1={w[1]-w[0]:.3e} deg={deg} resid={res:.1e}"
    if want_m:
        gv = v[:, :deg]
        mpp = m2(gv, (np.pi, np.pi)).mean()
        mp0 = 0.5 * (m2(gv, (np.pi, 0)).mean() + m2(gv, (0, np.pi)).mean())
        line += f" M2(pi,pi)={mpp:.8f} M2(pi,0)={mp0:.8f}"
    print(line, flush=True)
