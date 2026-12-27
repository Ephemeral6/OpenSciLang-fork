"""Independent rigid TIP4P-family energy, rigid-body relaxation and CHILL+ ice core (numpy/scipy).
Written from the model definitions (Jorgensen 1983; Abascal & Vega 2005; Abascal et al. 2005) and the
CHILL+ definition (Nguyen & Molinero 2014) as summarised in the topic's water.py docstring.
usage: python myrig.py FILE.xyz [--model M] [--relax]
"""
import sys, math, numpy as np
from scipy.optimize import minimize
try:
    from scipy.special import sph_harm_y
    def Y3(m, ph, th): return sph_harm_y(3, m, th, ph)  # (n, m, polar, azimuth)
except ImportError:
    from scipy.special import sph_harm
    def Y3(m, ph, th): return sph_harm(m, 3, ph, th)  # (m, n, azimuth, polar)

KB = 0.00831446262  # kJ/mol/K
COUL = 1389.3526    # kJ/mol A e^-2


def lj(eps_K, sigma):
    e = 4 * eps_K * KB
    return e * sigma**12, e * sigma**6


MODELS = {
    "tip4p": (0.52, 0.15, 600e3 * 4.184, 610.0 * 4.184),  # A=600 kcal A^12/mol, C=610 kcal A^6/mol
    "tip4p-2005": (0.5564, 0.1546) + lj(93.2, 3.1589),
    "tip4p-ice": (0.5897, 0.1577) + lj(106.1, 3.1668),
}


def read_xyz(path):
    L = open(path, encoding="utf-8").read().splitlines()
    n = int(L[0]); com = L[1]
    X = np.array([[float(v) for v in r.split()[1:4]] for r in L[2:2 + n]])
    names = [r.split()[0] for r in L[2:2 + n]]
    assert names == ["O", "H", "H"] * (n // 3)
    model = "tip4p"
    for w in com.split():
        if w.startswith("model="): model = w[6:]
    return X.reshape(-1, 3, 3), model, com


def sites(W, d):
    O, H1, H2 = W[:, 0], W[:, 1], W[:, 2]
    b = H1 + H2 - 2 * O
    a = d / np.linalg.norm(b, axis=1)
    M = O + a[:, None] * b
    return M, a


def energy_forces(W, model):
    q, d, A, C = MODELS[model]
    n = len(W)
    M, a = sites(W, d)
    P = np.concatenate([W[:, 1], W[:, 2], M])          # charge sites
    Q = np.concatenate([np.full(n, q), np.full(n, q), np.full(n, -2 * q)])
    mol = np.concatenate([np.arange(n)] * 3)
    D = P[:, None, :] - P[None, :, :]
    r = np.linalg.norm(D, axis=2)
    mask = mol[:, None] != mol[None, :]
    rinv = np.where(mask, 1.0 / np.where(mask, r, 1.0), 0.0)
    QQ = COUL * Q[:, None] * Q[None, :]
    Ec = 0.5 * np.sum(QQ * rinv)
    Fs = np.sum((QQ * rinv**3)[:, :, None] * D, axis=1)  # force on each site
    O = W[:, 0]
    DO = O[:, None] - O[None, :]
    R2 = np.sum(DO**2, axis=2); np.fill_diagonal(R2, 1.0)
    R6i = 1 / R2**3; R12i = R6i**2
    np.fill_diagonal(R6i, 0); np.fill_diagonal(R12i, 0)
    Elj = 0.5 * np.sum(A * R12i - C * R6i)
    FO = np.sum(((12 * A * R12i - 6 * C * R6i) / R2)[:, :, None] * DO, axis=1)
    F = np.zeros_like(W)
    F[:, 0] = FO
    F[:, 1] += Fs[:n]; F[:, 2] += Fs[n:2 * n]
    FM = Fs[2 * n:]
    # M = O + a (H1 + H2 - 2 O), a fixed for a rigid molecule (|b| constant)
    F[:, 0] += (1 - 2 * a)[:, None] * FM
    F[:, 1] += a[:, None] * FM; F[:, 2] += a[:, None] * FM
    return Ec + Elj, F


def rigid_grad(W, F):
    """net force and torque about O for each molecule"""
    f = F.sum(axis=1)
    t = np.sum(np.cross(W - W[:, :1], F), axis=1)
    return f, t


def rotm(w):
    th = np.linalg.norm(w)
    K = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
    if th < 1e-12: return np.eye(3) + K
    return np.eye(3) + math.sin(th) / th * K + (1 - math.cos(th)) / th**2 * K @ K


def jl(w):
    th = np.linalg.norm(w)
    K = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
    if th < 1e-8: return np.eye(3) + 0.5 * K
    return np.eye(3) + (1 - math.cos(th)) / th**2 * K + (th - math.sin(th)) / th**3 * K @ K


def relax(W0, model, gtol=1e-6, maxiter=20000):
    n = len(W0)
    O0 = W0[:, 0].copy(); B = W0 - O0[:, None, :]

    def coef(w):
        th = np.linalg.norm(w, axis=1); s = th > 1e-6; t = np.where(s, th, 1.0)
        K = np.zeros((n, 3, 3))
        K[:, 0, 1], K[:, 0, 2], K[:, 1, 2] = -w[:, 2], w[:, 1], -w[:, 0]
        K[:, 1, 0], K[:, 2, 0], K[:, 2, 1] = w[:, 2], -w[:, 1], w[:, 0]
        a = np.where(s, np.sin(t) / t, 1 - th**2 / 6)
        b = np.where(s, (1 - np.cos(t)) / t**2, 0.5 - th**2 / 24)
        c = np.where(s, (t - np.sin(t)) / t**3, 1 / 6 - th**2 / 120)
        return K, K @ K, a, b, c

    def build(x):
        x = x.reshape(n, 6)
        K, K2, a, b, c = coef(x[:, 3:])
        R = np.eye(3) + a[:, None, None] * K + b[:, None, None] * K2
        return x[:, None, :3] + np.einsum("nij,naj->nai", R, B)

    def fg(x):
        W = build(x)
        E, F = energy_forces(W, model)
        f, t = rigid_grad(W, F)
        xr = x.reshape(n, 6)
        K, K2, a, b, c = coef(xr[:, 3:])
        J = np.eye(3) + b[:, None, None] * K + c[:, None, None] * K2   # left Jacobian of SO(3)
        g = np.empty((n, 6))
        g[:, :3] = -f
        g[:, 3:] = -np.einsum("nji,nj->ni", J, t)
        return E, g.ravel()

    x0 = np.concatenate([O0, np.zeros((n, 3))], axis=1).ravel()
    res = minimize(fg, x0, jac=True, method="L-BFGS-B",
                   options=dict(maxiter=maxiter, maxcor=30, gtol=gtol, ftol=1e-16))
    return build(res.x), res.fun, res


def geometry(W):
    oh = np.linalg.norm(W[:, 1:] - W[:, :1], axis=2)
    v1 = W[:, 1] - W[:, 0]; v2 = W[:, 2] - W[:, 0]
    ang = np.degrees(np.arccos(np.sum(v1 * v2, 1) / np.linalg.norm(v1, axis=1) / np.linalg.norm(v2, axis=1)))
    return np.max(np.abs(oh - 0.9572)), np.max(np.abs(ang - 104.52))


def chill(W, near=3.5):
    """CHILL+ ice core size (largest connected set of Ic/Ih molecules); 4 nearest O within `near`."""
    O = W[:, 0]; n = len(O)
    D = np.linalg.norm(O[:, None] - O[None], axis=2); np.fill_diagonal(D, np.inf)
    nb = []
    for i in range(n):
        idx = [j for j in np.argsort(D[i])[:4] if D[i, j] <= near]
        nb.append(idx)
    q = np.zeros((n, 7), complex)
    for i in range(n):
        for j in nb[i]:
            v = O[j] - O[i]; r = np.linalg.norm(v)
            th = math.acos(max(-1, min(1, v[2] / r))); ph = math.atan2(v[1], v[0])
            for k, m in enumerate(range(-3, 4)):
                q[i, k] += Y3(m, ph, th)
    norm = np.linalg.norm(q, axis=1)
    kind = [None] * n
    for i in range(n):
        if len(nb[i]) < 4: continue
        st = ec = 0
        for j in nb[i]:
            c = np.real(np.vdot(q[j], q[i])) / (norm[i] * norm[j]) if norm[j] > 0 else 0
            if c <= -0.8: st += 1
            elif -0.35 <= c <= 0.25: ec += 1
        if st == 4: kind[i] = "Ic"
        elif st == 3 and ec == 1: kind[i] = "Ih"
    ice = {i for i in range(n) if kind[i]}
    best = 0; seen = set()
    for s in ice:
        if s in seen: continue
        stack = [s]; seen.add(s); size = 0
        while stack:
            i = stack.pop(); size += 1
            for j in set(nb[i]) | {k for k in ice if i in nb[k]}:
                if j in ice and j not in seen:
                    seen.add(j); stack.append(j)
        best = max(best, size)
    return best, sum(1 for k in kind if k)


def main():
    args = sys.argv[1:]
    do_relax = "--relax" in args
    files = [a for a in args if not a.startswith("--")]
    for f in files:
        W, model, com = read_xyz(f)
        E, F = energy_forces(W, model)
        fn, tq = rigid_grad(W, F)
        go, ga = geometry(W)
        O = W[:, 0]
        D = np.linalg.norm(O[:, None] - O[None], axis=2); np.fill_diagonal(D, np.inf)
        core, nice = chill(W)
        out = f"{f.split('/')[-1]:40s} {model:10s} n={len(W)} E={E:.4f} maxF={np.abs(fn).max():.2e} maxTau={np.abs(tq).max():.2e} " \
              f"dOH={go:.1e} dAng={ga:.1e} minOO={D.min():.3f} maxNN={D.min(1).max():.3f} core={core} iceMol={nice}"
        if do_relax:
            W2, E2, res = relax(W, model)
            fn2, tq2 = rigid_grad(W2, energy_forces(W2, model)[1])
            out += f" Erelax={E2:.4f} dE={E2 - E:.2e} maxF2={np.abs(fn2).max():.1e} maxTau2={np.abs(tq2).max():.1e} core2={chill(W2)[0]}"
        print(out, flush=True)


if __name__ == "__main__":
    main()
