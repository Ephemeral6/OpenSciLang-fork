"""Scale-free Keplerian kernel: joint histogram of x = |z|/s and u = v_sky / sqrt(GM/s).

Orbits are drawn with a = 1, GM = 1 (random phase, isotropic orientation, observer on +z).
For a power law dN/da ~ a^-gamma with no cut-offs, the systems seen at a fixed projected
separation s weight each unit-orbit sample by s'^(gamma-1), where s' is its projected
separation in units of a. Then x = |z'|/s', u = v_sky' * sqrt(s').
Usage: python kernel.py OUT.npz GAMMA ECC(thermal|thermal_trunc|uniform) N SEED
"""
import sys, json
import numpy as np
from scipy.special import ndtr

XE = np.concatenate([[0.0], np.logspace(-5, 4, 541)])   # x bin edges; last bin open-ended
UE = np.linspace(0.0, 1.5, 751)                           # u bin edges (bound orbits: u < sqrt 2)
TEST_ETA = [0.5, 1.37, 2.74, 5.49, 10.97]


def rot(rng, n):
    q = rng.normal(size=(n, 4)); q /= np.linalg.norm(q, axis=1, keepdims=True)
    w, x, y, z = q.T
    return np.stack([
        np.stack([1 - 2*(y*y + z*z), 2*(x*y - z*w), 2*(x*z + y*w)], 1),
        np.stack([2*(x*y + z*w), 1 - 2*(x*x + z*z), 2*(y*z - x*w)], 1),
        np.stack([2*(x*z - y*w), 2*(y*z + x*w), 1 - 2*(x*x + y*y)], 1)], 1)


def chunk(rng, n, ecc):
    if ecc == 'thermal':          # p(e) = 2e, values above 0.999 set to 0.999 (as in a3a9)
        e = np.minimum(np.sqrt(rng.random(n)), 0.999)
    elif ecc == 'thermal_trunc':  # p(e) = 2e renormalised on [0, 0.999] (as in wide-high-acc)
        e = 0.999 * np.sqrt(rng.random(n))
    else:                         # uniform on [0, 1), values above 0.999 set to 0.999 (capped)
        e = np.minimum(rng.random(n), 0.999)
    M = rng.random(n) * 2 * np.pi
    E = np.where(e > 0.8, np.pi, M + e * np.sin(M))
    for _ in range(60):
        E = E - (E - e*np.sin(E) - M) / (1 - e*np.cos(E))
    res = np.max(np.abs(E - e*np.sin(E) - M))
    b = np.sqrt(1 - e*e); den = 1 - e*np.cos(E)
    r = np.stack([np.cos(E) - e, b*np.sin(E), np.zeros(n)], 1)
    v = np.stack([-np.sin(E)/den, b*np.cos(E)/den, np.zeros(n)], 1)
    R = rot(rng, n)
    r = np.einsum('nij,nj->ni', R, r); v = np.einsum('nij,nj->ni', R, v)
    s = np.hypot(r[:, 0], r[:, 1])
    x = np.abs(r[:, 2]) / s
    u = np.hypot(v[:, 0], v[:, 1]) * np.sqrt(s)
    return s, x, u, res


def retain(x, eta, b=3.0, rho=1.0):
    return ndtr((b - eta*x)/rho) - ndtr((-b - eta*x)/rho)


def main():
    out, gamma, ecc, N, seed = sys.argv[1], float(sys.argv[2]), sys.argv[3], int(float(sys.argv[4])), int(sys.argv[5])
    rng = np.random.default_rng(seed)
    H = np.zeros((len(XE) - 1, len(UE) - 1)); W2 = 0.0; W = 0.0
    direct = {eta: np.zeros(4) for eta in TEST_ETA + [0.0]}  # sum w, w*1(u>1), w*1(u>1.2), w*x
    n_done, maxres, umax = 0, 0.0, 0.0
    while n_done < N:
        m = min(2_000_000, N - n_done)
        s, x, u, res = chunk(rng, m, ecc)
        wt = s ** (gamma - 1.0)
        maxres = max(maxres, res); umax = max(umax, float(u.max()))
        ix = np.clip(np.searchsorted(XE, x, side='right') - 1, 0, len(XE) - 2)
        iu = np.clip(np.searchsorted(UE, u, side='right') - 1, 0, len(UE) - 2)
        H += np.bincount(ix*H.shape[1] + iu, weights=wt, minlength=H.size).reshape(H.shape)
        W += wt.sum(); W2 += (wt*wt).sum()
        for eta in direct:
            g = wt * (retain(x, eta) if eta > 0 else 1.0)
            direct[eta] += [g.sum(), g[u > 1].sum(), g[u > 1.2].sum(), (g*x).sum()]
        n_done += m
    np.savez_compressed(out, H=H, XE=XE, UE=UE)
    meta = dict(gamma=gamma, ecc=ecc, N=N, seed=seed, kepler_maxres=maxres, umax=umax,
                n_eff=W*W/W2,
                direct={str(k): dict(retain_sum=v[0]/W, P1=v[1]/v[0], P12=v[2]/v[0]) for k, v in direct.items()})
    json.dump(meta, open(out.replace('.npz', '.json'), 'w'), indent=1)
    print(json.dumps(meta, indent=1))


if __name__ == '__main__':
    main()
