import sys, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
import slipcheck as S, fullload as FL
h = float(sys.argv[1])
M = S.build(h); nn = M['nn']; keep = M['keep']
K = M['K'][keep][:, keep].tocsc()
d = 1 / np.sqrt(abs(K.diagonal())); D = sp.diags(d)
Ks = (D @ K @ D).tocsc(); lu = spl.splu(Ks)
def sol(b):
    y = lu.solve(d * b)
    for _ in range(3):
        y = y + lu.solve(d * b - Ks @ y)
    return d * y
x0 = np.zeros(M['N']); x0[keep] = sol(M['F'][keep])
F1 = FL.load(M, x0)
dx = np.zeros(M['N']); dx[keep] = sol(F1[keep])
e1 = np.zeros(M['N']); e1[nn - 1] = 1.0
W = np.zeros(M['N']); W[keep] = sol(e1[keep])
print('h', h, 'K_free_direct', repr(dx[nn - 1]), 'K_free_adjoint', repr(F1 @ W))
