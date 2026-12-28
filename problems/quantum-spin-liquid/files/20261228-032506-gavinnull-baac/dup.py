"""Duplicate-bond control: add NN bond (0,1) or (0,4) a second time; Sz=0 Lanczos ground energy."""
import numpy as np
from scipy.sparse.linalg import eigsh
import ed_torus as T
nn, nnn = T.bonds_torus()
H2 = T.ham(nnn)
v0 = np.random.default_rng(1).standard_normal(T.D)
for extra in [(0, 1), (0, 4)]:
    Hd = T.ham(nn + [extra])
    print("extra bond", extra, " ".join("g=%.2f E0=%.12f" % (g, eigsh((Hd + g * H2).tocsr(), k=1, which="SA", v0=v0, tol=0)[0][0]) for g in [0.0, 0.5, 0.55]))
