"""Parallax-consistency cut vs. line-of-sight depth term (simulation only).

Units: lengths in au, velocities in km/s, distances given in pc and converted.
Usage: python plxcut.py OUTDIR [NSYS_PER_D]
"""
import sys, os, math, json
import numpy as np
from scipy.special import erf

PC_AU = 206264.806247
GM_SUN = 1.32712440018e20
AU_M = 1.495978707e11
V1AU = math.sqrt(GM_SUN / AU_M) / 1000.0  # circular speed at 1 au for 1 Msun, km/s

M = 1.0
A_LO, A_HI, GAMMA = 2e3, 1e5, 1.6
S_LO, S_HI = 18e3, 22e3
SIG_V = 25.0
DISTS = [25, 50, 100, 200]
SIGS = [0.01, 0.02, 0.05, 0.1]
NS = [2, 3, 6]


def unit(v):
    return v / np.linalg.norm(v, axis=1, keepdims=True)


def rand_unit(rng, n):
    return unit(rng.normal(size=(n, 3)))


def rand_rot(rng, n):
    q = unit(rng.normal(size=(n, 4)))
    w, x, y, z = q.T
    R = np.empty((n, 3, 3))
    R[:, 0, 0] = 1 - 2 * (y * y + z * z); R[:, 0, 1] = 2 * (x * y - z * w); R[:, 0, 2] = 2 * (x * z + y * w)
    R[:, 1, 0] = 2 * (x * y + z * w); R[:, 1, 1] = 1 - 2 * (x * x + z * z); R[:, 1, 2] = 2 * (y * z - x * w)
    R[:, 2, 0] = 2 * (x * z - y * w); R[:, 2, 1] = 2 * (y * z + x * w); R[:, 2, 2] = 1 - 2 * (x * x + y * y)
    return R


def sample_a(rng, n):
    g = 1 - GAMMA
    u = rng.random(n)
    return (A_LO ** g + u * (A_HI ** g - A_LO ** g)) ** (1 / g)


def kepler_E(Mn, e):
    E = Mn + e * np.sin(Mn)
    E = np.where(e > 0.8, np.pi * np.ones_like(Mn), E)
    for _ in range(60):
        f = E - e * np.sin(E) - Mn
        E = E - f / (1 - e * np.cos(E))
    return E


def orbits(rng, n):
    a = sample_a(rng, n)
    e = np.sqrt(rng.random(n))  # thermal p(e)=2e
    e = np.minimum(e, 0.999)
    Mn = rng.random(n) * 2 * np.pi
    E = kepler_E(Mn, e)
    res = np.max(np.abs(E - e * np.sin(E) - Mn))
    b = np.sqrt(1 - e * e)
    x = a * (np.cos(E) - e); y = a * b * np.sin(E)
    nmean = V1AU * np.sqrt(M / a) / a  # km/s per au -> mean motion * a gives speed
    fac = nmean * a / (1 - e * np.cos(E))
    vx = -fac * np.sin(E); vy = fac * b * np.cos(E)
    r = np.stack([x, y, np.zeros(n)], 1)
    v = np.stack([vx, vy, np.zeros(n)], 1)
    R = rand_rot(rng, n)
    return np.einsum('nij,nj->ni', R, r), np.einsum('nij,nj->ni', R, v), res


def tangent(w, nm):
    return w - np.sum(w * nm, 1, keepdims=True) * nm


def one_chunk(rng, n, d_pc, flat_z=False, plx_unit=1000.0):
    r, dv, res = orbits(rng, n)
    n1 = rand_unit(rng, n)
    d1 = d_pc * PC_AU
    P1 = d1 * n1
    if flat_z:  # put star 2 at the same distance, same direction as P1+r
        P2 = unit(P1 + r) * d1
    else:
        P2 = P1 + r
    d2 = np.linalg.norm(P2, axis=1)
    n2 = P2 / d2[:, None]
    cosang = np.clip(np.sum(n1 * n2, 1), -1, 1)
    ang = np.arccos(cosang)
    s_obs = d1 * ang
    keep = (s_obs > S_LO) & (s_obs < S_HI)
    idx = np.nonzero(keep)[0]
    n1, n2, d2, r, dv, s_obs = n1[idx], n2[idx], d2[idx], r[idx], dv[idx], s_obs[idx]
    m = len(idx)
    V = rng.normal(scale=SIG_V, size=(m, 3))
    v1, v2 = V, V + dv
    mu1 = (v1 - np.sum(v1 * n1, 1, keepdims=True) * n1) / d1
    mu2 = (v2 - np.sum(v2 * n2, 1, keepdims=True) * n2) / d2[:, None]
    nm = unit(n1 + n2)
    true_sky = tangent(dv, nm)
    est = tangent(d1 * (mu2 - mu1), nm)
    # exact equal-distance term for system velocity V (what an exact V_r removes)
    Eterm = tangent(np.sum(V * n1, 1, keepdims=True) * n1 - np.sum(V * n2, 1, keepdims=True) * n2, nm)
    est_vr = est - Eterm
    # pure-V depth term: same geometry, dv=0
    T_V = tangent(d1 * ((V - np.sum(V * n2, 1, keepdims=True) * n2) / d2[:, None]
                        - (V - np.sum(V * n1, 1, keepdims=True) * n1) / d1), nm)
    Zterm = np.linalg.norm(T_V - Eterm, axis=1)
    vc = V1AU * np.sqrt(M / s_obs)
    zlos = np.sum(r * n1, 1)
    d1pc = d_pc
    d2pc = d2 / PC_AU
    plx1 = plx_unit / d1pc
    plx2 = plx_unit / d2pc
    # own measured distances need noise; store noise-free pieces and the unit normals
    out = dict(
        u_none=np.linalg.norm(true_sky, axis=1) / vc,
        u_cd=np.linalg.norm(est, axis=1) / vc,
        u_vr=np.linalg.norm(est_vr, axis=1) / vc,
        kZ=Zterm / vc * d_pc / (s_obs / 1e4) ** 1.5 * math.sqrt(M),
        xz=np.abs(zlos) / s_obs,
        dplx=plx2 - plx1,
        dplx_lin=-1000.0 * (zlos / PC_AU) / d_pc ** 2,
        # for own-distance variant
        mu1=mu1, mu2=mu2, nm=nm, E=Eterm, vc=vc, plx1=np.full(m, plx1), plx2=plx2,
    )
    return out, res


def simulate(d_pc, nsys, seed, chunk=2_000_000, **kw):
    rng = np.random.default_rng(seed)
    parts = []
    maxres = 0.0
    done = 0
    while done < nsys:
        c = min(chunk, nsys - done)
        o, res = one_chunk(rng, c, d_pc, **kw)
        parts.append(o)
        maxres = max(maxres, res)
        done += c
    out = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}
    return out, maxres, rng


def stats(o, mask):
    u = o['u_none'][mask]; c = o['u_cd'][mask]; v = o['u_vr'][mask]
    return dict(
        N=int(mask.sum()),
        kZ_med=float(np.median(o['kZ'][mask])), kZ_p90=float(np.quantile(o['kZ'][mask], 0.9)),
        xz_med=float(np.median(o['xz'][mask])), xz_p90=float(np.quantile(o['xz'][mask], 0.9)),
        P1_none=float(np.mean(u > 1)), P1_cd=float(np.mean(c > 1)), P1_vr=float(np.mean(v > 1)),
        Pr2_none=float(np.mean(u > math.sqrt(2))), Pr2_cd=float(np.mean(c > math.sqrt(2))),
        med_none=float(np.median(u)), med_cd=float(np.median(c)),
    )


def own_distance_u(o, mask, plx1m, plx2m, sub_vr=False):
    d1m = 1000.0 / plx1m[mask] * PC_AU
    d2m = 1000.0 / plx2m[mask] * PC_AU
    w = d2m[:, None] * o['mu2'][mask] - d1m[:, None] * o['mu1'][mask]
    w = tangent(w, o['nm'][mask])
    if sub_vr:
        w = w - o['E'][mask]
    return np.linalg.norm(w, axis=1) / o['vc'][mask]
