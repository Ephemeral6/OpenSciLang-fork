"""Independent high-precision layer sums for V(r)=r^-12-2r^-6 on stacked triangular layers.

Triangular lattice P with side a, basis v1,v2 at 60 deg, w=(v1+v2)/3.
2D Poisson summation of f(x)=(|x|^2+z^2)^-p:
  sum_x f(x+c) = (1/A)[ pi/((p-1) z^(2p-2)) + sum_{g!=0} fhat(g) cos(g.c) ],
  fhat(g) = 2 pi/(p-1)! * (|g|/(2z))^(p-1) K_{p-1}(|g| z).
Reciprocal basis b1,b2 (120 deg), |b|=G0=4pi/(sqrt3 a), |n1 b1+n2 b2|^2=G0^2 (n1^2+n2^2-n1 n2),
g.w = 2pi(n1+n2)/3, so 1-cos(g.w) = 3/2 unless n1+n2 = 0 mod 3.
"""
import mpmath as mp
from functools import lru_cache

mp.mp.dps = 45
NMAX = 70

# shells: Q -> (total count, count with n1+n2 != 0 mod 3)
_SH = {}
for n1 in range(-NMAX, NMAX + 1):
    for n2 in range(-NMAX, NMAX + 1):
        if n1 == 0 and n2 == 0:
            continue
        Q = n1 * n1 + n2 * n2 - n1 * n2
        t, d = _SH.get(Q, (0, 0))
        _SH[Q] = (t + 1, d + (1 if (n1 + n2) % 3 else 0))
QMAX_SAFE = NMAX * NMAX * 3 // 4  # every Q below this is complete
SHELLS = sorted((Q, t, d) for Q, (t, d) in _SH.items() if Q <= QMAX_SAFE)


def _key(x):
    return mp.nstr(mp.mpf(x), 40)


@lru_cache(maxsize=None)
def _parts(p, a_s, z_s):
    """returns (A, zero-term, sum_g fhat (cos=1 part), sum_g fhat over n1+n2!=0 mod 3)."""
    a = mp.mpf(a_s); z = mp.mpf(z_s)
    A = mp.sqrt(3) / 2 * a * a
    G0 = 4 * mp.pi / (mp.sqrt(3) * a)
    zero = mp.pi / ((p - 1) * z ** (2 * p - 2))
    pref = 2 * mp.pi / mp.factorial(p - 1)
    s_all = mp.mpf(0); s_d = mp.mpf(0)
    for Q, t, d in SHELLS:
        g = G0 * mp.sqrt(Q)
        if g * z > 160:
            break
        f = pref * (g / (2 * z)) ** (p - 1) * mp.besselk(p - 1, g * z)
        s_all += t * f
        s_d += d * f
    else:
        raise ValueError("shell list too short for z=%s" % z_s)
    return A, zero, s_all, s_d


def F(p, a, z):
    """same-site minus hollow-site layer sum difference F_p(z)."""
    A, zero, s_all, s_d = _parts(p, _key(a), _key(z))
    return mp.mpf(3) / 2 * s_d / A


def S(p, a, z, cls):
    """full layer sum sum_x (|x+c|^2+z^2)^-p ; cls 0 = same site (c=0), 1 = hollow (c=w)."""
    A, zero, s_all, s_d = _parts(p, _key(a), _key(z))
    if cls == 0:
        return (zero + s_all) / A
    # cos = 1 for n1+n2=0 mod 3, -1/2 otherwise
    return (zero + (s_all - s_d) - s_d / 2) / A


def T(a, z):
    return 2 * F(3, a, z)


def G(a, z):
    return 2 * F(3, a, z) - F(6, a, z)


def Gz(a, z):
    # dG/dz = 12 z (F7 - F4), since d/dz (|x|^2+z^2)^-p = -2pz (..)^-(p+1)
    return 12 * z * (F(7, a, z) - F(4, a, z))


def Ga(a, z):
    return 12 / mp.mpf(a) * (F(6, a, z) - F(3, a, z) + z * z * (F(4, a, z) - F(7, a, z)))


def inplane(p, a):
    """sum_{x in P, x!=0} |x|^-2p = a^-2p * 6 zeta(p) L_{-3}(p)."""
    return mp.mpf(a) ** (-2 * p) * 6 * mp.zeta(p) * mp.dirichlet(p, [0, 1, -1])


def B(a, l, kmax=None):
    """equal-height ABC minus ABAB per atom: sum_k (1_{2|k}-1_{3|k}) G(k l)."""
    l = mp.mpf(l); s = mp.mpf(0); k = 2
    while True:
        c = (1 if k % 2 == 0 else 0) - (1 if k % 3 == 0 else 0)
        if c:
            g = G(a, k * l)
            s += c * g
            if abs(g) < mp.mpf(10) ** -42:
                break
        k += 1
    return s


def seq_diff(a, eps, h, zcut=14):
    """per-atom energy (orig - alt) for periodic steps (eps_i, h_i); alt = alternating signs, same h.
    Averages over a common period lcm(n,2)."""
    n = len(eps)
    per = n if n % 2 == 0 else 2 * n
    tot = mp.mpf(0)
    for i in range(per):
        so = 0; z = mp.mpf(0); k = 0
        while True:
            j = (i + k) % n
            so += eps[j]; z += mp.mpf(h[j]); k += 1
            if z > zcut:
                break
            if k < 2:
                continue
            orig_same = (so % 3 == 0)
            alt_same = (k % 2 == 0)
            c = int(alt_same) - int(orig_same)
            if c:
                tot += c * G(a, z)
    return tot / per


def moments(a, eps, h, alt=False, zcut=14):
    """per-atom M6, M12 (sums of r^-6, r^-12 over unordered pairs), exact g=0 part by Hurwitz zeta."""
    n = len(eps)
    per = n if n % 2 == 0 else 2 * n
    hs = [mp.mpf(h[j % n]) for j in range(per)]
    H = sum(hs)
    out = []
    for p in (3, 6):
        A = mp.sqrt(3) / 2 * mp.mpf(a) ** 2
        tot = inplane(p, a) / 2 * per
        q = 2 * p - 2
        for i in range(per):
            # g=0 term: sum_{k>=1} pi/(A(p-1)) z_k^-q, z_{k+per}=z_k+H
            z = mp.mpf(0)
            for r in range(per):
                z += hs[(i + r) % per]
                tot += mp.pi / (A * (p - 1)) * H ** (-q) * mp.zeta(q, z / H)
            # oscillating part
            so = 0; z = mp.mpf(0); k = 0
            while True:
                j = (i + k) % per
                e = (1 if (j % 2 == 0) else -1) if alt else eps[j % n]
                so += e; z += hs[j]; k += 1
                if z > zcut:
                    break
                cls = 0 if so % 3 == 0 else 1
                tot += S(p, a, z, cls) - mp.pi / (A * (p - 1)) / z ** q
        out.append(tot / per)
    return out[0], out[1]
