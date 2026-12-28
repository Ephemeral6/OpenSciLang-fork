"""g=0 hidden degeneracies on the 4x4 torus: automorphisms of the NN graph (hypercube Q4) vs torus space group,
and which levels are merged by a non-space-group automorphism."""
import os
os.environ["OMP_NUM_THREADS"] = "4"
import numpy as np, itertools
from scipy.sparse.linalg import eigsh
import ed_torus as T

nn, nnn = T.bonds_torus()
adj = {i: set() for i in range(T.N)}
for i, j in nn: adj[i].add(j); adj[j].add(i)
NNset = set(nn); NNNset = set(nnn)

def autos():
    out = []
    def bt(p):
        k = len(p)
        if k == T.N: out.append(tuple(p)); return
        for c in range(T.N):
            if c in p: continue
            if all(((c in adj[p[j]]) == (j in adj[k])) for j in range(k)):
                p.append(c); bt(p); p.pop()
    bt([]); return out

A = autos()
keep2 = [p for p in A if set(tuple(sorted((p[i], p[j]))) for i, j in nnn) == NNNset]
print("automorphisms of NN graph:", len(A), "| also preserving NNN bonds (torus space group):", len(keep2))
extra = [p for p in A if p not in set(keep2)]
sigma = extra[0]
print("example non-space-group automorphism (site i -> sigma[i]):", sigma)
# a structured one: exchange the two 'bits' of the x coordinate cycle 0-1-2-3 -> Q2 labelling; find one that fixes row y=0 setwise?
Psig = T.perm_matrix(T.perm_states(list(sigma)))
H1 = T.ham(nn); H2 = T.ham(nnn)
print("||[P_sigma,H_nn]|| =", abs(Psig @ H1 - H1 @ Psig).max(), " ||[P_sigma,H_nnn]|| =", abs(Psig @ H2 - H2 @ Psig).max())

rng = np.random.default_rng(3)
E, U = eigsh(H1, k=90, which="SA", v0=rng.standard_normal(T.D), tol=0)
o = np.argsort(E); E = E[o]; U = U[:, o]
Vk = {k: T.momentum_basis(k) for k in T.KS}
STAR = {}
for k in T.KS:
    for rep in [(0, 0), (2, 2), (2, 0), (1, 0), (1, 1), (1, 2)]:
        stars = {(0, 0): [(0, 0)], (2, 2): [(2, 2)], (2, 0): [(2, 0), (0, 2)], (1, 0): [(1, 0), (3, 0), (0, 1), (0, 3)],
                 (1, 1): [(1, 1), (3, 3), (1, 3), (3, 1)], (1, 2): [(1, 2), (3, 2), (2, 1), (2, 3)]}[rep]
        if k in stars: STAR[k] = rep
clusters = []; i = 0
while i < len(E):
    j = i
    while j + 1 < len(E) and E[j + 1] - E[i] < 1e-8: j += 1
    clusters.append((i, j)); i = j + 1
clusters = clusters[:-1]
S2 = T.ham([(a, b) for a in range(T.N) for b in range(a + 1, T.N)]) * 2 + 0.75 * T.N * T.sp.identity(T.D)
for (i, j) in clusters:
    Ub = U[:, i:j + 1]
    w = {}
    for k in T.KS:
        x = np.linalg.norm(Vk[k].conj().T @ Ub) ** 2
        if x > 1e-8: w[STAR[k]] = w.get(STAR[k], 0) + x
    s2 = np.linalg.eigvalsh(Ub.T @ S2 @ Ub)
    PU = Psig @ Ub
    inv = np.linalg.norm(PU - Ub @ (Ub.T @ PU))
    # mixing: project Ub onto one star, apply sigma, measure weight on the other stars
    mix = ""
    if len(w) > 1:
        st = sorted(w)
        Pa = sum((Vk[k] @ (Vk[k].conj().T @ Ub)) for k in T.KS if STAR[k] == st[0])
        SPa = Psig @ Pa
        tot = np.linalg.norm(SPa) ** 2
        other = sum(np.linalg.norm(Vk[k].conj().T @ SPa) ** 2 for k in T.KS if STAR[k] != st[0])
        mix = " | sigma maps %.3f of the star-%s part into other stars" % (other / tot, st[0])
    print("E=%.10f  Sz=0 dim=%d  S=%s  star weights %s  ||(1-Pi)P_sigma Pi||=%.1e%s" % (
        E[i], j - i + 1, sorted(set(int(round((-1 + np.sqrt(1 + 4 * max(v, 0))) / 2)) for v in s2)),
        {k: round(v, 3) for k, v in w.items()}, inv, mix))
