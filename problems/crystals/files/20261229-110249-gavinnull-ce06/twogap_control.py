# Numerical controls (float64, not a proof) for the two-gap comparison.
#  (1) P_d(x) majorant / minorant of K_d(x)/(sqrt(pi/2x)e^-x) against scipy.
#  (2) Plane sum F(s,z) by Fourier-Bessel series vs direct real-space sum.
#  (3) For random two-site crystals in the lemma's range, the area-scaled
#      difference A*[E - (E_B(p,h)+E_B(q,h'))/2] computed
#        (a) by direct 3D lattice sums (cutoff RC plus continuum tail), and
#        (b) by the layer/Fourier formula,
#      compared with the certified lower bound cS_j*S + cD_j*D^2.
# usage: python3 twogap_control.py NCONF SEED
import sys
import numpy as np
from scipy.special import kv

NCONF = int(sys.argv[1]) if len(sys.argv) > 1 else 40
SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 1
rng = np.random.default_rng(SEED)
# lower endpoints certified by twogap_cert.py (outward rounded), slabs j=0..5
CS = [0.1208434943, 0.1136833928, 0.1020618461, 0.08636988591, 0.06697006035, 0.04421878265]
CD = [1.356150896, 1.238580475, 1.114530504, 0.9838670445, 0.8464632808, 0.7022004225]
A0 = 0.855


def Pd(d, x, drop_last=False):
    tot, term = 1.0, 1.0
    top = d - 1 if drop_last else d
    for i in range(1, top + 1):
        term *= (4 * d * d - (2 * i - 1) ** 2) / (8 * i * x)
        tot += term
    return tot


print("(1) Bessel bounds: lower <= K_d ratio <= upper")
worst = np.inf
for d in (2, 3, 4, 5, 6, 7):
    for x in np.linspace(5, 80, 151):
        ratio = kv(d, x) / (np.sqrt(np.pi / (2 * x)) * np.exp(-x))
        up, lo = Pd(d, x), Pd(d, x, True)
        worst = min(worst, up - ratio, ratio - lo)
print("   min(upper-ratio, ratio-lower) over d=2..7, x in [5,80]:", worst)


def basis(a, b, m):
    u = np.array([np.sqrt(a), 0.0])
    v = np.array([m / np.sqrt(a), np.sqrt(a * b - m * m) / np.sqrt(a)])
    return u, v


def V(r2):
    i6 = 1.0 / r2 ** 3
    return i6 * i6 - 2 * i6


def ft(t, z):
    x = 2 * np.pi * t * z
    return 2 * np.pi * ((np.pi * t / z) ** 5 * kv(5, x) / 120 - (np.pi * t / z) ** 2 * kv(2, x))


def F_fourier(s, z, u, v, A, KM=8):
    G = np.array([u, v])
    D = np.linalg.inv(G).T          # rows u*, v*
    tot = np.pi / (5 * z ** 10) - np.pi / z ** 4
    for i in range(-KM, KM + 1):
        for j in range(-KM, KM + 1):
            if i == 0 and j == 0:
                continue
            k = i * D[0] + j * D[1]
            t = np.linalg.norm(k)
            tot += ft(t, z) * np.cos(2 * np.pi * k @ s)
    return tot


def F_direct(s, z, u, v, A, N=400):
    i, j = np.meshgrid(np.arange(-N, N + 1), np.arange(-N, N + 1), indexing="ij")
    pts = i[..., None] * u + j[..., None] * v + s
    r2 = (pts ** 2).sum(-1) + z * z
    return A * V(r2).sum()


print("(2) plane sum F(s,z): Fourier vs direct (N=400 square of indices)")
for (a, b, m, s, z) in [(0.9, 0.95, 0.3, (0.21, 0.13), 0.7), (1.0, 1.02, 0.5, (0.5, 0.29), 1.3),
                        (0.86, 1.03, 0.0, (0.1, 0.4), 0.62)]:
    u, v = basis(a, b, m)
    A = np.sqrt(a * b - m * m)
    s = np.array(s)
    f1, f2 = F_fourier(s, z, u, v, A), F_direct(s, z, u, v, A)
    print("   a=%.3f b=%.3f m=%.3f z=%.2f  Fourier=%.12f direct=%.12f diff=%.2e" % (a, b, m, z, f1, f2, f1 - f2))


def energy_direct(u, v, sH, t, RC):
    """E = 1/2 sum_{v in Lam\\0} V(|v|) + 1/2 sum_{v in Lam} V(|v+t|), Lam = P + Z(sH)."""
    A = abs(u[0] * v[1] - u[1] * v[0])
    H = sH[2]
    nmax = int(RC / H) + 2
    G = np.array([u, v]); Gi = np.linalg.inv(G)       # rows u*, v* are columns of Gi
    # index half-width covering a disc of radius RC: |coef_k| <= RC*|dual_k|
    M = int(np.ceil(RC * np.linalg.norm(Gi, axis=0).max())) + 2
    tot = 0.0
    for n in range(-nmax, nmax + 1):
        base = n * sH
        for shift, excl0 in ((np.zeros(3), True), (t, False)):
            off = base[:2] + shift[:2]
            # in-plane indices centred on the shifted layer (point nearest -off)
            c0 = np.rint(-off @ Gi).astype(int)
            i, j = np.meshgrid(np.arange(c0[0] - M, c0[0] + M + 1),
                               np.arange(c0[1] - M, c0[1] + M + 1), indexing="ij")
            pl = i[..., None] * u + j[..., None] * v
            x = pl[..., 0] + off[0]
            y = pl[..., 1] + off[1]
            zz = base[2] + shift[2]
            r2 = x * x + y * y + zz * zz
            mask = r2 < RC * RC
            if excl0 and n == 0:
                mask &= r2 > 1e-12
            tot += 0.5 * V(r2[mask]).sum()
    # continuum tail of the attraction beyond RC: number density 2/(A*H) of the
    # whole crystal seen from a site; repulsion tail negligible
    rho = 2.0 / (A * H)
    tot += -2.0 * 0.5 * rho * 4 * np.pi / (3 * RC ** 3) + 0.5 * rho * 4 * np.pi / (9 * RC ** 9)
    return tot


def delta_fourier(u, v, A, p, q, h, hp, NM=40):
    """A*Delta by the layer formula of the record (F = A * plane sum)."""
    H = (h + hp) / 2; D = (hp - h) / 2
    tot = 0.0
    for n in range(2, NM + 1):
        if n % 2 == 0:
            mm = n // 2
            tot += F_fourier(mm * (p + q), n * H, u, v, A, 6) - 0.5 * (F_fourier(0 * p, n * h, u, v, A, 6)
                                                                      + F_fourier(0 * p, n * hp, u, v, A, 6))
        else:
            mm = (n - 1) // 2
            tot += 0.5 * (F_fourier(mm * (p + q) + p, n * H - D, u, v, A, 6)
                          + F_fourier(mm * (p + q) + q, n * H + D, u, v, A, 6)
                          - F_fourier(p, n * h, u, v, A, 6) - F_fourier(q, n * hp, u, v, A, 6))
    return tot


def Wf(t, z):
    return np.pi ** 3 * (t / z) ** 2 / np.sqrt(t * z) * np.exp(-2 * np.pi * t * z)


print("(3) random crystals: A*Delta (direct 3D, RC=%d) vs layer formula vs bound" % 18)
minratio = np.inf; maxdev = 0.0; nviol = 0
for c in range(NCONF):
    while True:
        a, b = np.sort(rng.uniform(0.855, 1.032, 2))
        m = rng.uniform(0, a / 2)
        if a + b - 2 * m >= b:
            break
    h, hp = rng.uniform(0.62, 0.90, 2)
    u, v = basis(a, b, m)
    A = np.sqrt(a * b - m * m)
    if c % 2 == 0:   # half of the cases close to the equality case p+q in P, h=h'
        p = rng.uniform(0, 1, 2) @ np.array([u, v])
        q = -p + rng.normal(0, 0.03, 2)
        hp = min(0.9, max(0.62, h + rng.normal(0, 0.02)))
    else:
        p, q = rng.uniform(0, 1, 2) @ np.array([u, v]), rng.uniform(0, 1, 2) @ np.array([u, v])
    H = (h + hp) / 2; D = (hp - h) / 2
    G = np.array([u, v]); Dual = np.linalg.inv(G).T
    g1 = 2 * np.pi * Dual[0] @ (p + q); g2 = 2 * np.pi * Dual[1] @ (p + q)
    t1, t2 = np.linalg.norm(Dual[0]), np.linalg.norm(Dual[1])
    S = Wf(t1, 2 * H) * (1 - np.cos(g1)) + Wf(t2, 2 * H) * (1 - np.cos(g2))
    j = min(5, int((b - A0) / (0.177 / 6)))
    bound = CS[j] * S + CD[j] * D * D
    lf = delta_fourier(u, v, A, p, q, h, hp)
    if c < 8:
        P3 = lambda x: np.array([x[0], x[1], 0.0])
        Ecr = energy_direct(u, v, np.array([*(p + q), 2 * H]), np.array([*p, h]), 18.0)
        EB1 = energy_direct(u, v, np.array([0, 0, 2 * h]), np.array([*p, h]), 18.0)
        EB2 = energy_direct(u, v, np.array([0, 0, 2 * hp]), np.array([*q, hp]), 18.0)
        dd = A * (Ecr - 0.5 * (EB1 + EB2))
        maxdev = max(maxdev, abs(dd - lf))
        extra = "  direct=%.8f (diff %.1e)" % (dd, dd - lf)
    else:
        extra = ""
    ratio = lf / bound if bound > 0 else np.inf
    minratio = min(minratio, ratio)
    if lf < bound:
        nviol += 1
    print("   #%02d slab %d S=%.3e D=%.4f  layer=%.8f  bound=%.8f  ratio=%.2f%s" % (c, j, S, D, lf, bound, ratio, extra))
print("   max |direct - layer| over first 8:", maxdev)
print("   min layer/bound:", minratio, " violations:", nviol)
