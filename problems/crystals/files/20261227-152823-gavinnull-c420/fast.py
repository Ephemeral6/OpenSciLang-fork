"""Double-precision version of lj.py for adversarial searches (same formulas)."""
import numpy as np
from math import factorial, pi, sqrt
from scipy.special import kv, zeta as hzeta

NMAX = 40
_sh = {}
for n1 in range(-NMAX, NMAX + 1):
    for n2 in range(-NMAX, NMAX + 1):
        if n1 or n2:
            Q = n1 * n1 + n2 * n2 - n1 * n2
            t, d = _sh.get(Q, (0, 0))
            _sh[Q] = (t + 1, d + (1 if (n1 + n2) % 3 else 0))
_qs = sorted(q for q in _sh if q <= NMAX * NMAX * 3 // 4)
SQ = np.sqrt(np.array(_qs, float)); CT = np.array([_sh[q][0] for q in _qs], float); CD = np.array([_sh[q][1] for q in _qs], float)


def _osc(p, a, z):
    """returns (sum_g fhat, sum_{n1+n2!=0} fhat) / A for array z."""
    z = np.atleast_1d(np.asarray(z, float))
    A = sqrt(3) / 2 * a * a
    g = 4 * pi / (sqrt(3) * a) * SQ
    x = np.outer(z, g)
    with np.errstate(under='ignore'):
        f = 2 * pi / factorial(p - 1) * (x / (2 * z[:, None] ** 2)) ** (p - 1) * kv(p - 1, x)
    f[x > 700] = 0.0
    return (f * CT).sum(1) / A, (f * CD).sum(1) / A


def F(p, a, z):
    return 1.5 * _osc(p, a, z)[1]


def G(a, z):
    return 2 * F(3, a, z) - F(6, a, z)


def windows(eps, h, alt_ref=True, zcut=8.0):
    """list of (start, k, z, orig_same, alt_same) over the common period."""
    n = len(eps); per = n if n % 2 == 0 else 2 * n
    out = []
    for i in range(per):
        so = 0; z = 0.0; k = 0
        while True:
            j = (i + k) % n
            so += eps[j]; z += h[j]; k += 1
            if z > zcut:
                break
            out.append((i, k, z, so % 3 == 0, k % 2 == 0))
    return per, out


def seq_diff(a, eps, h):
    per, w = windows(eps, h)
    c = np.array([int(al) - int(o) for (_, k, _, o, al) in w if k >= 2], float)
    z = np.array([z for (_, k, z, o, al) in w if k >= 2])
    if not len(z):
        return 0.0
    return float((c * G(a, z)).sum() / per)


def _inplane(p):  # sum over unit triangular lattice of |x|^-2p
    import mpmath as mp
    return float(6 * mp.zeta(p) * mp.dirichlet(p, [0, 1, -1]))
IN = {3: _inplane(3), 6: _inplane(6)}


def moments(a, eps, h, alt=False, zcut=8.0):
    n = len(eps); per = n if n % 2 == 0 else 2 * n
    hs = np.array([h[j % n] for j in range(per)], float); H = hs.sum()
    e = np.array([((1 if j % 2 == 0 else -1) if alt else eps[j % n]) for j in range(per)])
    A = sqrt(3) / 2 * a * a
    res = []
    for p in (3, 6):
        q = 2 * p - 2
        tot = IN[p] * a ** (-2 * p) / 2 * per
        zs_all = []; cls_all = []
        for i in range(per):
            z = np.cumsum(np.roll(hs, -i))
            tot += pi / (A * (p - 1)) * H ** (-q) * hzeta(q, z / H).sum()
            # oscillating part up to zcut, cycling through periods
            so = 0; zz = 0.0; k = 0
            while True:
                j = (i + k) % per
                so += e[j]; zz += hs[j]; k += 1
                if zz > zcut:
                    break
                zs_all.append(zz); cls_all.append(so % 3 != 0)
        zs = np.array(zs_all); cl = np.array(cls_all)
        sa, sd = _osc(p, a, zs)
        osc = np.where(cl, sa - 1.5 * sd, sa)
        tot += osc.sum()
        res.append(tot / per)
    return res[0], res[1]


def eopt(a, eps, h, alt=False):
    m6, m12 = moments(a, eps, h, alt)
    return -m6 * m6 / m12
