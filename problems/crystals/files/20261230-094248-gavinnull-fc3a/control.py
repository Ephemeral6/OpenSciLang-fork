"""Float control (not part of the proof): random periodic stackings of flat triangular layers
in a window; compare the interlayer energy per atom with the right-hand side of the
proved inequality
    E - E_HCP(a, hbar) >= cu <d^2> + ch <(h - hbar)^2> + cD f.
The in-layer energy is the same on both sides and is omitted.  Layer sums use the
Fourier-Bessel form (zero mode + reciprocal rings up to RMAX); a real-space spot check of
U is printed first.
Usage: python3 control.py ALO AHI HLO HHI cu ch cD NSAMPLES SEED
"""
import sys
import numpy as np
from scipy.special import kv, gamma

SQ3 = np.sqrt(3.0)
RMAX = 8


def rec(a):
    K0 = 4 * np.pi / (SQ3 * a)
    b1 = K0 * np.array([SQ3 / 2, -0.5]); b2 = K0 * np.array([0.0, 1.0])
    return np.array([m * b1 + n * b2 for m in range(-RMAX, RMAX + 1) for n in range(-RMAX, RMAX + 1)
                     if (m, n) != (0, 0) and max(abs(m), abs(n), abs(m - n)) <= RMAX])


def F(s, K, z):
    return 2 * np.pi / gamma(s) * (K / (2 * z)) ** (s - 1) * kv(s - 1, K * z)


def U(a, ks, S, z):
    """Layer sum for offsets S (n,2) at heights z (n,)."""
    A = SQ3 * a * a / 2
    K = np.linalg.norm(ks, axis=1)
    out = (np.pi / A) * (z ** -10 / 5 - z ** -4)
    near = z < 12
    if near.any():
        zz = z[near][:, None]
        c = (F(6, K[None, :], zz) - 2 * F(3, K[None, :], zz)) / A
        out[near] += np.sum(c * np.cos(S[near] @ ks.T), axis=1)
    return out


def Ureal(a, s, z, R=80):
    i, j = np.meshgrid(np.arange(-R, R + 1), np.arange(-R, R + 1))
    x = a * (i + j / 2) + s[0]; y = a * j * SQ3 / 2 + s[1]
    r2 = x * x + y * y + z * z
    return np.sum(r2 ** -6 - 2 * r2 ** -3)


def inter(a, ks, steps, hs, J=400):
    """(1/p) sum_i sum_{j<=J} U(S_ij, Z_ij) + far tail of the zero mode (integral bound)."""
    p = len(hs)
    tot = 0.0
    S = np.zeros((p, 2)); Z = np.zeros(p)
    for j in range(1, J + 1):
        S = S + steps[(np.arange(p) + j - 1) % p]
        Z = Z + hs[(np.arange(p) + j - 1) % p]
        tot += U(a, ks, S, Z).sum()
    hb = hs.mean(); A = SQ3 * a * a / 2
    zJ = J * hb  # sum_{j>J} -(pi/A) (j hb)^-4 ~ -(pi/A) hb^-4 /(3 J^3)
    return tot / p - (np.pi / A) * hb ** -4 / (3 * J ** 3)


def main():
    al, ah, hl, hh, cu, ch, cD = map(float, sys.argv[1:8])
    ns, seed = int(sys.argv[8]), int(sys.argv[9])
    rng = np.random.default_rng(seed)
    a0 = 0.97; ks0 = rec(a0); w0 = a0 * np.array([0.5, SQ3 / 6])
    for z in (0.8, 1.6):
        uf = U(a0, ks0, w0[None, :], np.array([z]))[0]
        print('spot check U(w,%.1f) a=0.97: Fourier %.10f real-space(R=80) %.10f' % (z, uf, Ureal(a0, w0, z)))
    worst = None
    for t in range(ns):
        a = rng.uniform(al, ah); ks = rec(a)
        w = a * np.array([0.5, SQ3 / 6])               # hollow (e1+e2)/3
        p = int(rng.integers(2, 9))
        hs = rng.uniform(hl, hh, p)
        if t % 3 == 0:                                   # near-HCP samples
            hs = np.clip(0.7929 + rng.normal(0, 0.01, p), hl, hh)
        eps = rng.choice([-1, 1], p)
        if t % 2 == 0:
            eps = np.array([(-1) ** i for i in range(p)])
            if p % 2 == 1:
                eps[-1] = eps[-2]
        # u uniform-ish in the triangle around eps*w: barycentric sample scaled by a random factor
        scale = rng.choice([0.0, 0.02, 0.1, 1.0], p)
        b = rng.dirichlet([1, 1, 1], p)
        tri = np.array([[0, 0], [a, 0], [a / 2, a * SQ3 / 2]])  # triangle with centroid w
        pts = b @ tri
        u = (pts - w) * scale[:, None]
        u = u * eps[:, None]                             # triangle around -w is the inverted one
        steps = eps[:, None] * w + u
        d2 = np.mean(np.sum(u * u, axis=1))
        f = np.mean(eps == np.roll(eps, -1))
        hb = hs.mean()
        E = inter(a, ks, steps, hs)
        alt = np.array([w, -w])
        E0 = inter(a, ks, alt, np.array([hb, hb]))
        rhs = cu * d2 + ch * np.mean((hs - hb) ** 2) + cD * f
        gap = (E - E0) - rhs
        if worst is None or gap < worst[0]:
            worst = (gap, p, a, hs.round(4).tolist(), eps.tolist(), scale.tolist())
        if gap < -1e-9:
            print('VIOLATION', gap, p, a, hs, eps, scale)
    print('samples %d  min (E - E_HCP(a,hbar)) - rhs = %.3e' % (ns, worst[0]))
    print('worst sample: p=%d a=%.4f h=%s eps=%s scale=%s' % worst[1:])


if __name__ == '__main__':
    main()
