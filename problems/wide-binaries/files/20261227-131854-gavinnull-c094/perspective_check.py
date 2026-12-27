"""Independent check of the perspective (different lines of sight) velocity difference
for two stars with identical 3D velocity V at a common distance d.

Conventions
- Heliocentric equatorial Cartesian frame; star i at d*n_i, angular separation theta = s/d
  (projected separation s = d*theta, as in El-Badry 2019 Sec. 2).
- Sky-plane velocity of star i: v_i = V - (V.n_i) n_i (exact, no small-angle approximation).
- Three ways to compare the two sky-plane vectors (they live in different tangent planes):
  A   : |v_1 - v_2| as 3D vectors.
  PT  : parallel-transport v_2 along the great circle to n_1 (rigid rotation n_2 -> n_1), then
        take the norm of the difference. First order: theta*|V.n|.
  RD  : difference of (v.e_alpha, v.e_delta) components taken in each star's own RA/Dec basis,
        i.e. direct comparison of mu_alpha* and mu_delta times d (El-Badry 2019 Eq. 1).
- Ratio = dv / sqrt(G M / s).
Velocity models: (a) |V| = 40 km/s isotropic direction; (b) 3D isotropic Gaussian with
sigma_1D = 25 km/s (the value used by El-Badry 2019 Sec. 2, citing Sharma et al. 2014).
Sky positions isotropic, position angle of the pair uniform.
"""
import numpy as np

GM_SUN = 1.32712440018e20  # m^3 s^-2
AU = 1.495978707e11        # m
PC_AU = 648000.0 / np.pi   # au per pc
SEED = 20261227
N = 200_000


def vc_kms(M, s_kau):
    return np.sqrt(GM_SUN * M / (s_kau * 1e3 * AU)) / 1e3


def unit(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def radec_basis(n):
    x, y, z = n[..., 0], n[..., 1], n[..., 2]
    rxy = np.hypot(x, y)
    ea = np.stack([-y / rxy, x / rxy, np.zeros_like(x)], -1)
    ed = np.stack([-z * x / rxy, -z * y / rxy, rxy], -1)
    return ea, ed


def geometry(rng, n, theta):
    n1 = unit(rng.normal(size=(n, 3)))
    ea, ed = radec_basis(n1)
    phi = rng.uniform(0, 2 * np.pi, n)
    t = np.cos(phi)[:, None] * ed + np.sin(phi)[:, None] * ea
    n2 = np.cos(theta)[..., None] * n1 + np.sin(theta)[..., None] * t
    return n1, n2, t


def skyv(V, n):
    return V - np.sum(V * n, -1, keepdims=True) * n


def rotate(v, k, ang):
    c, s = np.cos(ang)[..., None], np.sin(ang)[..., None]
    return v * c + np.cross(k, v) * s + k * np.sum(k * v, -1, keepdims=True) * (1 - c)


def dv_all(V, n1, n2):
    v1, v2 = skyv(V, n1), skyv(V, n2)
    A = np.linalg.norm(v1 - v2, axis=-1)
    k = np.cross(n2, n1)
    sinang = np.linalg.norm(k, axis=-1)
    k = k / sinang[:, None]
    ang = np.arctan2(sinang, np.sum(n1 * n2, -1))
    PT = np.linalg.norm(v1 - rotate(v2, k, ang), axis=-1)
    ea1, ed1 = radec_basis(n1)
    ea2, ed2 = radec_basis(n2)
    da = np.sum(v1 * ea1, -1) - np.sum(v2 * ea2, -1)
    dd = np.sum(v1 * ed1, -1) - np.sum(v2 * ed2, -1)
    RD = np.hypot(da, dd)
    return A, PT, RD


def sample_V(rng, n, model):
    if model == "a":
        return 40.0 * unit(rng.normal(size=(n, 3)))
    return 25.0 * rng.normal(size=(n, 3))


def controls(rng):
    out = []
    th = np.full(1000, 20.0 / (100 * PC_AU) * 1e3)
    n1, n2, t = geometry(rng, 1000, th)
    A, PT, RD = dv_all(np.zeros((1000, 3)), n1, n2)
    out.append(("V=0", max(A.max(), PT.max(), RD.max())))
    Vperp = 40.0 * unit(np.cross(n1, n2))
    A, PT, RD = dv_all(Vperp, n1, n2)
    out.append(("V perp to plane(n1,n2), A max", A.max()))
    out.append(("V perp to plane(n1,n2), PT max", PT.max()))
    # RA/Dec components: nonzero because the e_alpha/e_delta bases of the two stars are rotated
    # relative to each other (meridian convergence), even though v_1 = v_2 = V here.
    out.append(("V perp to plane(n1,n2), RD median km/s", np.median(RD)))
    V = 40.0 * n1  # along line of sight of star 1
    A1, PT1, _ = dv_all(V, n1, n2)
    n2b = np.cos(2 * th)[:, None] * n1 + np.sin(2 * th)[:, None] * t
    A2, PT2, _ = dv_all(V, n1, n2b)
    out.append(("theta x2 ratio A (V along n1), max|r-2|", np.abs(A2 / A1 - 2).max()))
    out.append(("theta x2 ratio PT (V along n1), max|r-2|", np.abs(PT2 / PT1 - 2).max()))
    V = sample_V(rng, 1000, "a")
    _, PT, _ = dv_all(V, n1, n2)
    first = th * np.abs(np.sum(V * unit(n1 + n2), -1))
    out.append(("PT vs theta*|V.n_mid| max rel err", np.abs(PT / first - 1).max()))
    A, _, _ = dv_all(V, n1, n2)
    firstA = th * np.sqrt(np.sum(V * unit(n1 + n2), -1) ** 2 + np.sum(V * unit(n2 - n1), -1) ** 2)
    out.append(("A vs theta*sqrt(V_r^2+V_sep^2) max rel err", np.abs(A / firstA - 1).max()))
    return out


def main():
    rng = np.random.default_rng(SEED)
    for name, val in controls(rng):
        print(f"control  {name}: {val:.3e}")
    s_grid = [1, 2, 5, 10, 20, 30, 50]
    d_grid = [10, 25, 50, 100, 150, 200, 250]
    M_grid = [0.5, 1.0, 1.5, 2.0]
    print("model s_kau d_pc M  vc  | A: med p90 | PT: med p90 | RD: med p90")
    table = []
    for model in ("a", "b"):
        for M in M_grid:
            for s in s_grid:
                for d in d_grid:
                    th = np.full(N, s * 1e3 / (d * PC_AU))
                    n1, n2, _ = geometry(rng, N, th)
                    V = sample_V(rng, N, model)
                    vc = vc_kms(M, s)
                    res = [np.percentile(x / vc, [50, 90]) for x in dv_all(V, n1, n2)]
                    print(f"{model} {s:3d} {d:3d} {M:.1f} {vc:.4f} | "
                          + " | ".join(f"{m:.4f} {p:.4f}" for m, p in res))
                    table.append((model, s, d, M, res))
    # power-law fit of the PT median ratio: log r = c + a log s + b log d + g log M
    for model in ("a", "b"):
        rows = [r for r in table if r[0] == model]
        X = np.array([[1, np.log(s), np.log(d), np.log(M)] for _, s, d, M, _ in rows])
        y = np.log([res[1][0] for *_, res in rows])
        coef = np.linalg.lstsq(X, y, rcond=None)[0]
        print(f"fit PT median model {model}: exponents s {coef[1]:.4f} d {coef[2]:.4f} M {coef[3]:.4f}")


if __name__ == "__main__":
    main()
