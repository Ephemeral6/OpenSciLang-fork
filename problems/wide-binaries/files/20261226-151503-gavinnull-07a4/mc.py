# Monte Carlo control from explicit 3D Kepler orbits (does not use the
# velocity-isotropy shortcut of quad.py).  Units a = GM = 1; g = s/a = s,
# u^2 = v_perp^2 * s.  Weight g^(-1-gamma) at fixed observed s; cutoff g >= x.
# Usage: python mc.py SEED
import sys, json, math
import numpy as np
import quad

SEED = int(sys.argv[1]) if len(sys.argv) > 1 else 20261226
rng = np.random.default_rng(SEED)
NB, NPER = 20, 5_000_000


def kepler(M, e):
    E = M + 0.85 * e * np.sign(np.sin(M))
    for _ in range(60):
        f = E - e * np.sin(E) - M
        dE = f / (1 - e * np.cos(E))
        E -= dE
        if np.max(np.abs(dE)) < 1e-14:
            break
    return E


def sample(n, e2lo=0.0, e2hi=1.0, time_weight=True):
    e = np.sqrt(rng.uniform(e2lo, e2hi, n))          # f(e) = 2e restricted to e^2 in [e2lo, e2hi]
    if time_weight:
        E = kepler(rng.uniform(-math.pi, math.pi, n), e)  # uniform mean anomaly
    else:
        E = rng.uniform(-math.pi, math.pi, n)              # deliberate error: uniform E
    R = 1 - e * np.cos(E)
    q = np.sqrt(1 - e * e)
    x, y = np.cos(E) - e, q * np.sin(E)
    vx, vy = -np.sin(E) / R, q * np.cos(E) / R
    ct = rng.uniform(-1, 1, n); st = np.sqrt(1 - ct * ct); ph = rng.uniform(0, 2 * math.pi, n)
    nx, ny = st * np.cos(ph), st * np.sin(ph)
    rn, vn = x * nx + y * ny, vx * nx + vy * ny
    s = np.sqrt(np.maximum(x * x + y * y - rn * rn, 0))
    vp2 = vx * vx + vy * vy - vn * vn
    return s, vp2 * s


def sums(g, u2, gam, d, xs):
    w = g ** (-1 - gam)
    hi = u2 > d
    return [(np.sum(w * (g >= x) * hi), np.sum(w * (g >= x))) for x in xs]


out = {'seed': SEED, 'n': NB * NPER}

# A. full thermal, gamma in {-1/2,-1}, thresholds u>1, u>1.2; rise at x vs x=0
cases = [(-0.5, 1.0, 0.049), (-0.5, 1.44, 0.0064), (-1.0, 1.0, 0.029), (-1.0, 1.0, 0.1),
         (-1.0, 1.0, 0.5), (-1.0, 1.44, 0.3)]
acc = {c: [] for c in cases}
eps = []
for b in range(NB):
    g, u2 = sample(NPER)
    for c in cases:
        (n0, d0), (n1, d1) = sums(g, u2, c[0], c[1], [0.0, c[2]])
        acc[c].append((n0, d0, n1, d1))
    w = g ** 0.0  # gamma=-1 -> weight g^0
    eps.append((np.sum(w * (g < 0.1)), np.sum(w)))
res = []
for c, rows in acc.items():
    a = np.array(rows)
    tot = a.sum(0)
    T0, Tx = tot[0] / tot[1], tot[2] / tot[3]
    # jackknife over batches for the rise
    jk = []
    for i in range(NB):
        t = tot - a[i]
        jk.append((t[2] / t[3]) / (t[0] / t[1]) - 1)
    jk = np.array(jk)
    se = math.sqrt((NB - 1) / NB * np.sum((jk - jk.mean()) ** 2))
    m = quad.Model(c[0], c[1])
    res.append(dict(gamma=c[0], d=c[1], x=c[2], T0_mc=T0, T0_quad=m.T0, Tx_mc=Tx, Tx_quad=m.T(c[2]),
                    rise_mc=Tx / T0 - 1, rise_se=se, rise_quad=m.rise(c[2])))
    print(json.dumps(res[-1]), flush=True)
out['full_thermal'] = res
e = np.array(eps).sum(0)
out['eps_g-1_x0.1_mc'] = e[0] / e[1]
print('eps', e[0] / e[1], flush=True)

# B. deliberate error: uniform eccentric anomaly instead of uniform mean anomaly
g, u2 = sample(NPER, time_weight=False)
(n0, d0), = sums(g, u2, -1.0, 1.0, [0.0])
out['no_R_g-1_u1_T0'] = n0 / d0
print('no R', n0 / d0, flush=True)

# C. thermal truncated at e <= 0.999: full-thermal quadrature minus the e>0.999 sliver (MC)
P_HI = 1 - 0.999 ** 2
tr = []
for gam, d, x in [(-0.5, 1.0, 0.05), (-0.5, 1.44, 0.0075)]:
    hs = np.zeros(4)
    for b in range(NB):
        g, u2 = sample(NPER, 0.999 ** 2, 1.0)
        (n0, d0), (n1, d1) = sums(g, u2, gam, d, [0.0, x])
        hs += (n0, d0, n1, d1)
    hs /= NB * NPER                       # E_hi[...] per system in the sliver
    c = 2 / math.pi
    Nf0, Df0 = c * quad.integ(gam, d, 0, 2), c * quad.integ(gam, 0, 0, 2)
    Nfx, Dfx = c * quad.integ(gam, d, x, 2), c * quad.integ(gam, 0, x, 2)
    T0 = (Nf0 - P_HI * hs[0]) / (Df0 - P_HI * hs[1])
    Tx = (Nfx - P_HI * hs[2]) / (Dfx - P_HI * hs[3])
    full = quad.Model(gam, d).rise(x)
    tr.append(dict(gamma=gam, d=d, x=x, rise_trunc=Tx / T0 - 1, rise_full=full,
                   T0_trunc=T0, sliver=hs.tolist()))
    print(json.dumps(tr[-1]), flush=True)
out['truncated'] = tr
json.dump(out, open('mc.json', 'w'), indent=1)
