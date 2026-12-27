# Same orbit sampler as mc.py, for a given array of eccentricities (a = GM = 1).
import math
import numpy as np


def kepler(M, e):
    E = M + 0.85 * e * np.sign(np.sin(M))
    for _ in range(60):
        dE = (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        E -= dE
        if np.max(np.abs(dE)) < 1e-14:
            break
    return E


def orbit_sample(rng, e):
    n = len(e)
    E = kepler(rng.uniform(-math.pi, math.pi, n), e)
    R = 1 - e * np.cos(E)
    q = np.sqrt(1 - e * e)
    x, y = np.cos(E) - e, q * np.sin(E)
    vx, vy = -np.sin(E) / R, q * np.cos(E) / R
    ct = rng.uniform(-1, 1, n); st = np.sqrt(1 - ct * ct); ph = rng.uniform(0, 2 * math.pi, n)
    nx, ny = st * np.cos(ph), st * np.sin(ph)
    rn, vn = x * nx + y * ny, vx * nx + vy * ny
    s = np.sqrt(np.maximum(x * x + y * y - rn * rn, 0))
    return s, (vx * vx + vy * vy - vn * vn) * s
