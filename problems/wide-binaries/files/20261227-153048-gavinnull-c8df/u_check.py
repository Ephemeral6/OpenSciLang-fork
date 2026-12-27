"""Independent re-check of projection-only u = v_perp / sqrt(G M / s) for Newtonian binaries.
Own implementation: orbit normal drawn uniformly on the sphere, periapsis direction uniform in the
orbital plane, mean anomaly uniform; observables formed in arcsec and mas/yr and inverted back."""
import sys
import numpy as np
from scipy.integrate import solve_ivp

GM_SUN = 1.32712440018e20      # m^3 s^-2
AU = 1.495978707e11            # m
YR = 365.25 * 86400.0          # s
K = AU / YR / 1e3              # km/s per au/yr = 4.740470...


def kepler_E(Mean, e):
    E = np.where(e < 0.8, Mean, np.pi * np.ones_like(Mean))
    for _ in range(100):
        f = E - e * np.sin(E) - Mean
        E_new = E - f / (1 - e * np.cos(E))
        if np.max(np.abs(E_new - E)) < 1e-14:
            E = E_new
            break
        E = E_new
    res = np.max(np.abs(E - e * np.sin(E) - Mean))
    return E, res


def random_unit(rng, n):
    z = rng.uniform(-1, 1, n)
    ph = rng.uniform(0, 2 * np.pi, n)
    r = np.sqrt(1 - z * z)
    return np.stack([r * np.cos(ph), r * np.sin(ph), z], axis=1)


def orbit_states(rng, n, e, M, a_au, phase="mean", normal=None):
    """Return relative position (au) and velocity (km/s) in frame x,y = sky, z = line of sight."""
    a = a_au * AU
    if normal is None:
        nhat = random_unit(rng, n)
    else:
        nhat = np.tile(normal, (n, 1))
    # in-plane orthonormal basis (p, q), periapsis direction random in plane
    tmp = np.where(np.abs(nhat[:, [0]]) < 0.9, np.array([[1.0, 0, 0]]), np.array([[0, 1.0, 0]]))
    b1 = np.cross(nhat, tmp); b1 /= np.linalg.norm(b1, axis=1, keepdims=True)
    b2 = np.cross(nhat, b1)
    w = rng.uniform(0, 2 * np.pi, n)
    P = np.cos(w)[:, None] * b1 + np.sin(w)[:, None] * b2
    Q = np.cross(nhat, P)
    if phase == "mean":
        Mn = rng.uniform(0, 2 * np.pi, n)
        E, res = kepler_E(Mn, e)
        cosnu = (np.cos(E) - e) / (1 - e * np.cos(E))
        sinnu = np.sqrt(1 - e * e) * np.sin(E) / (1 - e * np.cos(E))
    else:  # true anomaly uniform (not a random observing time)
        nu = rng.uniform(0, 2 * np.pi, n)
        cosnu, sinnu = np.cos(nu), np.sin(nu); res = 0.0
    p = a * (1 - e * e)
    r = p / (1 + e * cosnu)
    h = np.sqrt(GM_SUN * M * p)
    pos = (r * cosnu)[:, None] * P + (r * sinnu)[:, None] * Q
    vel = (-(GM_SUN * M / h) * sinnu)[:, None] * P + ((GM_SUN * M / h) * (e + cosnu))[:, None] * Q
    return pos / AU, vel / 1e3, res


def observe_and_invert(pos_au, vel_kms, d_pc, M_est, d_est):
    # observables: angular offsets (arcsec) and proper-motion differences (mas/yr)
    dra = pos_au[:, 0] / d_pc; ddec = pos_au[:, 1] / d_pc
    dpmra = vel_kms[:, 0] / (K * d_pc) * 1e3; dpmdec = vel_kms[:, 1] / (K * d_pc) * 1e3
    s_au = np.hypot(dra, ddec) * d_est
    vperp = np.hypot(dpmra, dpmdec) / 1e3 * K * d_est
    vc = np.sqrt(GM_SUN * M_est / (s_au * AU)) / 1e3
    return vperp / vc


def sample_e(rng, n, kind):
    if kind == "circular":
        return np.zeros(n)
    if kind == "thermal":
        return np.minimum(np.sqrt(rng.uniform(0, 1, n)), 0.999)
    if kind == "uniform":
        return np.minimum(rng.uniform(0, 1, n), 0.999)
    raise ValueError(kind)


QS = [0.05, 0.16, 0.25, 0.5, 0.75, 0.84, 0.95]


def main():
    out = []
    pr = lambda *x: out.append(" ".join(str(y) for y in x))
    rng = np.random.default_rng(777)
    n = 1000
    M = rng.uniform(0.2, 3.0, n); a = 10 ** rng.uniform(2, 5, n); d = rng.uniform(10, 300, n)
    pos, vel, res = orbit_states(rng, n, np.zeros(n), M, a, normal=np.array([0, 0, 1.0]))
    uA = observe_and_invert(pos, vel, d, M, d)
    uB = observe_and_invert(pos, vel, d, 4 * M, d)
    uB2 = observe_and_invert(pos, vel, d, M, 1.1 * d)
    pr("K km/s per au/yr =", f"{K:.7f}")
    pr("A face-on circular: max|u-1| =", f"{np.max(np.abs(uA-1)):.3e}")
    pr("B mass x4: max|u-0.5| =", f"{np.max(np.abs(uB-0.5)):.3e}")
    pr("B2 d x1.1: max|u/uA - 1.1^1.5| =", f"{np.max(np.abs(uB2/uA-1.1**1.5)):.3e}", "1.1^1.5 =", f"{1.1**1.5:.7f}")
    # face-on eccentric negative control: u should NOT be 1
    pos, vel, _ = orbit_states(rng, n, np.full(n, 0.5), M, a, normal=np.array([0, 0, 1.0]))
    uE = observe_and_invert(pos, vel, d, M, d)
    pr("neg ctrl face-on e=0.5: min/max u =", f"{uE.min():.4f} {uE.max():.4f}")

    # A' : direct integration of an inclined eccentric orbit vs Kepler solution
    e0, inc, M0, a0 = 0.7, 1.1, 1.0, 1.0
    mu = GM_SUN * M0; aa = a0 * AU; T = 2 * np.pi * np.sqrt(aa ** 3 / mu)
    def kstate(t):
        Mn = np.array([2 * np.pi * t / T]); E, _ = kepler_E(Mn, np.array([e0]))
        x = aa * (np.cos(E) - e0); y = aa * np.sqrt(1 - e0 ** 2) * np.sin(E)
        rr = aa * (1 - e0 * np.cos(E)); Edot = np.sqrt(mu / aa ** 3) / (1 - e0 * np.cos(E))
        vx = -aa * np.sin(E) * Edot; vy = aa * np.sqrt(1 - e0 ** 2) * np.cos(E) * Edot
        R = np.array([[1, 0, 0], [0, np.cos(inc), -np.sin(inc)], [0, np.sin(inc), np.cos(inc)]])
        return np.concatenate([R @ np.array([x[0], y[0], 0]), R @ np.array([vx[0], vy[0], 0])])
    def rhs(t, s):
        r = s[:3]; return np.concatenate([s[3:], -mu * r / np.linalg.norm(r) ** 3])
    sol = solve_ivp(rhs, [0, 0.37 * T], kstate(0.0), method="DOP853", rtol=1e-12, atol=1e-12 * aa)
    ke = kstate(0.37 * T); ie = sol.y[:, -1]
    pr("A' rel pos err =", f"{np.linalg.norm(ie[:3]-ke[:3])/np.linalg.norm(ke[:3]):.2e}",
       "rel vel err =", f"{np.linalg.norm(ie[3:]-ke[3:])/np.linalg.norm(ke[3:]):.2e}")

    # projection-only distributions
    N = 10 ** 6
    pr("config seed median q05 q16 q25 q75 q84 q95 max frac>1 frac>1.2 kepler_res")
    for kind, phase in [("circular", "mean"), ("thermal", "mean"), ("uniform", "mean"), ("thermal", "true")]:
        for seed in (11, 12, 13):
            r = np.random.default_rng(seed)
            Mi = r.uniform(0.2, 3.0, N); ai = 10 ** r.uniform(2, 5, N); di = r.uniform(10, 300, N)
            e = sample_e(r, N, kind)
            pos, vel, res = orbit_states(r, N, e, Mi, ai, phase=phase)
            u = observe_and_invert(pos, vel, di, Mi, di)
            q = np.quantile(u, QS)
            pr(f"{kind}/{phase}", seed, f"{q[3]:.4f}", " ".join(f"{x:.4f}" for x in q[[0,1,2,4,5,6]]),
               f"{u.max():.4f}", f"{np.mean(u>1):.4f}", f"{np.mean(u>1.2):.5f}", f"{res:.1e}")

    # circular analytic midpoint grid in (cos i, phi)
    G = 3000
    ci = (np.arange(G) + 0.5) / G          # cos i in (0,1) suffices by symmetry
    ph = (np.arange(G) + 0.5) / G * (np.pi / 2)
    C, PH = np.meshgrid(ci, ph, indexing="ij")
    c2 = C * C
    ug = np.sqrt(np.sin(PH) ** 2 + np.cos(PH) ** 2 * c2) * (np.cos(PH) ** 2 + np.sin(PH) ** 2 * c2) ** 0.25
    qg = np.quantile(ug.ravel(), QS)
    pr("circular grid quantiles", " ".join(f"{x:.4f}" for x in qg), "max", f"{ug.max():.6f}")
    print("\n".join(out))


if __name__ == "__main__":
    main()
