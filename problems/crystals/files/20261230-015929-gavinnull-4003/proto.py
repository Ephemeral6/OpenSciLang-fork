import numpy as np, itertools, sys

def gram(x):
    b, c, d, e, f = x
    return np.array([[1, f, e], [f, b, d], [e, d, c]], float)

def enum(x, rho):
    G = gram(x); Gi = np.linalg.inv(G)
    m = [int(np.ceil(rho * np.sqrt(Gi[i, i]))) for i in range(3)]
    r = [np.arange(-k, k + 1) for k in m]
    N = np.array(np.meshgrid(*r, indexing="ij")).reshape(3, -1).T
    q = np.einsum("ni,ij,nj->n", N, G, N)
    N = N[(q <= rho * rho) & (q > 0)]
    return N

def coeffs(N):
    n1, n2, n3 = N.T.astype(float)
    A = np.stack([n2 * n2, n3 * n3, 2 * n2 * n3, 2 * n1 * n3, 2 * n1 * n2], 1)
    return n1 * n1, A

def FH(x, rho=14.0):
    N = enum(x, rho); c0, A = coeffs(N)
    q = c0 + A @ np.asarray(x, float)
    V = np.sqrt(np.linalg.det(gram(x)))
    out = []
    for s in (3, 6):
        Z = np.sum(q ** -s)
        if s == 3:
            Z += 4 * np.pi / (3 * V) * rho ** -3  # integral tail approx
        g = -s * (q ** (-s - 1)) @ A
        H = s * (s + 1) * (A * (q ** (-s - 2))[:, None]).T @ A
        out.append((Z, g, H))
    (Z6, g6, H6), (Z12, g12, H12) = out
    F = Z6 ** 2 / Z12
    gF = 2 * Z6 * g6 / Z12 - Z6 ** 2 * g12 / Z12 ** 2
    HF = (2 * (np.outer(g6, g6) + Z6 * H6) / Z12
          - 2 * Z6 * (np.outer(g6, g12) + np.outer(g12, g6)) / Z12 ** 2
          - Z6 ** 2 * H12 / Z12 ** 2 + 2 * Z6 ** 2 * np.outer(g12, g12) / Z12 ** 3)
    return F, gF, HF

reps = [(1, 1, .5, .5, .5), (1, 1, 0, .5, .5), (1, 1, -.5, 0, .5), (1, 1, -.5, .5, 0), (1, 1, .5, 0, .5), (1, 1, .5, .5, 0)]
if __name__ == "__main__":
    rng = np.random.default_rng(1)
    for x0 in reps:
        F, g, H = FH(x0)
        print(x0, "F=%.9f" % F, "|g|=%.2e" % np.abs(g).max(), "eig", np.round(np.linalg.eigvalsh(H), 2))
        for t in (0.02, 0.05, 0.08, 0.12, 0.16):
            worst = -1e9
            for k in range(60):
                v = rng.choice([-1.0, 1.0], 5) if k < 32 else rng.uniform(-1, 1, 5)
                _, _, Hx = FH(np.array(x0) + t * v)
                worst = max(worst, np.linalg.eigvalsh(Hx).max())
            print("   t=%.2f max eig over samples %.3f" % (t, worst))
        sys.stdout.flush()
