# Floating-point controls for the three-step comparison certificate (not a proof).
#  (1) trigonometric constants: |Phi_n| <= C_n Q and mean (X-Xbar)^2 <= E_n Q, n = 2..15
#  (2) the majorization step for n = 2:  sum g(2H-D_k) - sum g(2H+2D_k) >= (3 kappa/2) sum D_k^2
#  (3) layer formula vs direct 3-D lattice sum; FCC and HCP as three/two-step stacks
#  (4) A*Delta for random three-step crystals vs the certified bound cS*S + cD*Dm
# usage: python3 n3controls.py [nrandom seed]
import sys, numpy as np
from scipy.special import kv
from scipy.optimize import minimize_scalar

rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
NR = int(sys.argv[1]) if len(sys.argv) > 1 else 400

# ---------- (1) trig constants ----------
def Cn(n): return n * n // 4
def En(n):
    m, r = divmod(n, 3)
    if r == 0: s, c1, c2, npr = 0, 0, 0, (n if m % 2 else 0)
    elif r == 1: s, c1, c2, npr = 1, m, m + 1, (n if m % 2 == 0 else 0)
    else: s, c1, c2, npr = -1, m + 1, m, (n if m % 2 else 0)
    if npr == 0 and s == 0: return 0.0
    w = abs(s) * c2 + npr
    return min(2 / 3 * (2 * abs(s) * c1 + w) ** 2, 8 / 3 * (abs(s) + npr) ** 2)

def phase_fns(n, th):
    """th: (3, M) angles theta_j = 2 pi k.p_j.  returns Phi, Var(X), Q"""
    Th = th.sum(0)
    psi = Th - th
    Q = (1 - np.cos(psi)).mean(0)
    m, r = divmod(n, 3)
    if r == 0:
        act = np.broadcast_to(m * Th, th.shape); comp = th if m % 2 else 0 * th; s = 0
    elif r == 1:
        act = m * Th + th; comp = th if m % 2 == 0 else 0 * th; s = 1
    else:
        # pair actual i with comparator k = i+2: phase (m+1)Theta - theta_k
        act = (m + 1) * Th - th; comp = th if m % 2 else 0 * th; s = -1
    Phi = (np.cos(act) - np.cos(comp)).mean(0)
    X = s * np.cos(act) - n * np.cos(comp)
    V = ((X - X.mean(0)) ** 2).mean(0)
    return Phi, V, Q

print("(1) trigonometric constants: max |Phi|/(C_n Q), max Var/(E_n Q) over random + near-equality points")
M = 400000
for n in range(2, 16):
    th = rng.uniform(-np.pi, np.pi, (3, M))
    # near the equality points theta_j = 0 or pi (all equal)
    base = np.pi * rng.integers(0, 2, M)
    th2 = base + rng.normal(0, 10 ** rng.uniform(-4, -0.5, M), (3, M))
    th = np.concatenate([th, th2], 1)
    Phi, V, Q = phase_fns(n, th)
    a = np.max(np.abs(Phi) / (Cn(n) * Q))
    b = np.max(V / (En(n) * Q)) if En(n) > 0 else np.max(V)
    print("   n=%2d  C_n=%3d  max|Phi|/(C_n Q)=%.6f   E_n=%8.3f  max Var/(E_n Q)=%.6f" % (n, Cn(n), a, En(n), b))

# ---------- plane sums ----------
def basis(a, b, c):
    mm = (a + b - c) / 2
    Ar = np.sqrt(a * b - mm * mm)
    u = np.array([np.sqrt(a), 0.0]); v = np.array([mm / np.sqrt(a), Ar / np.sqrt(a)])
    G = np.array([u, v]).T
    Gi = np.linalg.inv(G)          # rows: dual basis u*, v*
    return u, v, Ar, Gi

def make_F(a, b, c, KM=8):
    u, v, Ar, Gi = basis(a, b, c)
    I, J = np.meshgrid(np.arange(-KM, KM + 1), np.arange(-KM, KM + 1), indexing='ij')
    I = I.ravel(); J = J.ravel(); nz = (I != 0) | (J != 0)
    K = (I[:, None] * Gi[0] + J[:, None] * Gi[1])[nz]
    tt = np.linalg.norm(K, axis=1)
    def F(s, z):
        """A * sum_y V(sqrt(|s+y|^2+z^2)), Fourier form; s: (2,), z>0"""
        x = 2 * np.pi * tt * z
        ft = 2 * np.pi * ((np.pi * tt / z) ** 5 * kv(5, x) / 120 - (np.pi * tt / z) ** 2 * kv(2, x))
        return np.pi / (5 * z ** 10) - np.pi / z ** 4 + np.sum(ft * np.cos(2 * np.pi * K @ s))
    def f0(z): return np.pi / (5 * z ** 10) - np.pi / z ** 4
    return F, f0, u, v, Ar, Gi

def ADelta(a, b, c, p, h, NF=12, N0=20000):
    """A[E - mean_j E_B(p_j,h_j)] by the layer formula (n>=2 terms)"""
    F, f0, u, v, Ar, Gi = make_F(a, b, c)
    p = [np.asarray(x, float) for x in p]; h = list(h)
    tot = 0.0
    for n in range(2, NF + 1):
        act = 0.0; cmp_ = 0.0
        for i in range(3):
            sg = sum(p[(i + q) % 3] for q in range(n)); eta = sum(h[(i + q) % 3] for q in range(n))
            act += F(sg, eta) / 3
            cmp_ += F(p[i] if n % 2 else 0 * p[i], n * h[i]) / 3
        tot += act - cmp_
    # zero mode only beyond NF (nonzero modes negligible there)
    ns = np.arange(NF + 1, N0 + 1)
    H3 = sum(h)
    for i in range(3):
        r = (ns % 3)
        extra = np.where(r == 0, 0.0, np.where(r == 1, h[i], h[i] + h[(i + 1) % 3]))
        eta = (ns // 3) * H3 + extra
        tot += np.sum(f0(eta) - f0(ns * h[i])) / 3
    return tot

def Sval(a, b, c, p, h):
    u, v, Ar, Gi = basis(a, b, c)
    S = 0.0
    for kb in (Gi[0], Gi[1]):
        t = np.linalg.norm(kb)
        for i in range(3):
            eta = h[i] + h[(i + 1) % 3]
            W = np.pi ** 3 * (t / eta) ** 2 / np.sqrt(t * eta) * np.exp(-2 * np.pi * t * eta)
            S += W * (1 - np.cos(2 * np.pi * kb @ (p[i] + p[(i + 1) % 3]))) / 3
    return S

# ---------- (2) majorization step ----------
print("(2) n=2 vertical majorization with g(z) = -K z^... model functions: min of LHS - (3k/2)sum D^2")
worst = np.inf
for _ in range(20000):
    h = rng.uniform(0.62, 0.90, 3); Hb = h.mean(); D = h - Hb
    kap = rng.uniform(0.1, 5)
    # random concave g with g'' <= -kap on [1.24,1.8]: g = -kap z^2/2 + concave extra
    cc = rng.uniform(0, 3, 3)
    g = lambda z: -kap * z * z / 2 - cc[0] * (z - 1.5) ** 4 - cc[1] * np.exp(cc[2] * z)
    y = 2 * Hb - D; x = 2 * h
    worst = min(worst, (g(y).sum() - g(x).sum()) - 1.5 * kap * (D ** 2).sum())
print("   min margin over 20000 random concave g: %.3e (should be >= 0)" % worst)

# ---------- (3) layer formula vs direct sum ----------
def direct_energy(a, b, c, p, h, Rc=9.0):
    u, v, Ar, Gi = basis(a, b, c)
    u3 = np.array([u[0], u[1], 0.0]); v3 = np.array([v[0], v[1], 0.0])
    s = sum(p); H = sum(h)
    cf = Gi @ s; cf = cf - np.floor(cf); s = cf[0] * u + cf[1] * v     # s mod P
    w3 = np.array([s[0], s[1], H])
    pos = [np.zeros(3), np.array([p[0][0], p[0][1], h[0]]),
           np.array([p[0][0] + p[1][0], p[0][1] + p[1][1], h[0] + h[1]])]
    kmax = int(Rc / H) + 2
    nmax = int(Rc * max(np.linalg.norm(Gi[0]), np.linalg.norm(Gi[1]))) + 2 * kmax + 6
    rngi = np.arange(-nmax, nmax + 1)
    I, J, Kk = np.meshgrid(rngi, rngi, np.arange(-kmax, kmax + 1), indexing='ij')
    Lat = I.ravel()[:, None] * u3 + J.ravel()[:, None] * v3 + Kk.ravel()[:, None] * w3
    E = 0.0
    for i in range(3):
        for j in range(3):
            d = Lat + pos[j] - pos[i]
            r2 = np.einsum('ij,ij->i', d, d)
            r2 = r2[(r2 > 1e-12) & (r2 < Rc * Rc)]
            E += np.sum(r2 ** -6 - 2 * r2 ** -3) / 2
    E /= 3
    rho = 3 / (Ar * H)
    return E - 2 * np.pi * rho * (2 / (3 * Rc ** 3))   # continuum tail of -2 r^-6 (half per pair)

def layer_energy(a, b, c, p, h, NF=12, N0=20000):
    F, f0, u, v, Ar, Gi = make_F(a, b, c)
    # in-plane (1/2) sum_{y != 0} V(|y|)
    nmx = 100
    I, J = np.meshgrid(np.arange(-nmx, nmx + 1), np.arange(-nmx, nmx + 1), indexing='ij')
    Y = I.ravel()[:, None] * u + J.ravel()[:, None] * v
    r2 = np.einsum('ij,ij->i', Y, Y); r2 = r2[r2 > 1e-12]
    E = np.sum(r2 ** -6 - 2 * r2 ** -3) / 2
    tot = 0.0
    for n in range(1, NF + 1):
        for i in range(3):
            sg = sum(p[(i + q) % 3] for q in range(n)); eta = sum(h[(i + q) % 3] for q in range(n))
            tot += F(sg, eta) / 3
    ns = np.arange(NF + 1, N0 + 1); H3 = sum(h)
    for i in range(3):
        r = ns % 3
        extra = np.where(r == 0, 0.0, np.where(r == 1, h[i], h[i] + h[(i + 1) % 3]))
        tot += np.sum(f0((ns // 3) * H3 + extra)) / 3
    return E + tot / Ar

print("(3) layer formula vs direct sum (cutoff 9, continuum tail); FCC/HCP controls")
for trial in range(4):
    a = rng.uniform(0.86, 1.03); b = rng.uniform(a, 1.03); c = rng.uniform(b, min(a + b, b + 0.3))
    u, v, Ar, Gi = basis(a, b, c)
    p = [rng.uniform(0, 1) * u + rng.uniform(0, 1) * v for _ in range(3)]
    h = rng.uniform(0.62, 0.90, 3)
    print("   random %d: layer %.7f  direct %.7f" % (trial, layer_energy(a, b, c, p, h), direct_energy(a, b, c, p, h)))
def fcc(sc):
    a = sc * sc; u, v, Ar, Gi = basis(a, a, a)
    q = (u + v) / 3; hh = sc * np.sqrt(2 / 3)
    return layer_energy(a, a, a, [q, q, q], [hh] * 3)
res = minimize_scalar(fcc, bounds=(0.95, 0.99), method='bounded', options={'xatol': 1e-9})
print("   FCC as ppp stack, best scale: %.7f (crystal.py energy fcc: -8.610200157)" % res.fun)

# ---------- (4) random A*Delta vs certified bound ----------
CS, CD = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0222, float(sys.argv[4]) if len(sys.argv) > 4 else 0.3698
print("(4) A*Delta vs certified lower bound cS*S + cD*Dm with cS=%.4f cD=%.4f (global minima over slabs)" % (CS, CD))
worst = np.inf; worstrow = None
for trial in range(NR):
    a = rng.uniform(0.855, 1.032); b = rng.uniform(a, 1.032); c = rng.uniform(b, a + b)
    u, v, Ar, Gi = basis(a, b, c)
    mode = trial % 3
    if mode == 0:
        p = [rng.uniform(0, 1) * u + rng.uniform(0, 1) * v for _ in range(3)]
    else:   # near the equality family p_j = q, 2q in P
        q = (rng.integers(0, 2) * u + rng.integers(0, 2) * v) / 2
        p = [q + rng.normal(0, 0.03 if mode == 1 else 0.003, 2) for _ in range(3)]
    h = rng.uniform(0.62, 0.90, 3)
    if mode == 2:
        h = np.clip(rng.uniform(0.62, 0.90) + rng.normal(0, 0.003, 3), 0.62, 0.90)
    d = ADelta(a, b, c, p, h)
    S = Sval(a, b, c, p, h); Dm = ((h - h.mean()) ** 2).mean()
    lb = CS * S + CD * Dm
    rt = d / lb if lb > 0 else np.inf
    if rt < worst:
        worst = rt; worstrow = (a, b, c, d, S, Dm)
print("   %d configurations: min A*Delta/(cS S + cD Dm) = %.4f at a,b,c=%.4f,%.4f,%.4f ADelta=%.3e S=%.3e Dm=%.3e"
      % ((NR, worst) + worstrow))

# ---------- (5) local minimization of the ratio ----------
from scipy.optimize import minimize
print("(5) Nelder-Mead minimization of A*Delta/(cS S + cD Dm) over p_j, h_j (a,b,c fixed per start)")
def unpack(x, a, b, c):
    u, v, Ar, Gi = basis(a, b, c)
    p = [x[2 * j] * u + x[2 * j + 1] * v for j in range(3)]
    h = 0.62 + 0.28 * (np.sin(x[6:9]) + 1) / 2          # maps R -> [0.62, 0.90]
    return p, h
best = np.inf
for st in range(int(sys.argv[5]) if len(sys.argv) > 5 else 8):
    a, b = sorted(rng.choice([0.855, 1.032, rng.uniform(0.855, 1.032)], 2))
    c = rng.choice([b, a + b, rng.uniform(b, a + b)])
    q = rng.integers(0, 2, 2) / 2
    x0 = np.concatenate([np.tile(q, 3) + rng.normal(0, 0.05, 6), rng.uniform(-1.5, 1.5, 3)])
    def obj(x):
        p, h = unpack(x, a, b, c)
        S = Sval(a, b, c, p, h); Dm = ((h - h.mean()) ** 2).mean()
        lb = CS * S + CD * Dm
        return ADelta(a, b, c, p, h, NF=8, N0=4000) / lb if lb > 1e-14 else 1e3
    r = minimize(obj, x0, method='Nelder-Mead', options={'maxfev': 1500, 'xatol': 1e-7, 'fatol': 1e-7})
    best = min(best, r.fun)
    print("   start %d: a,b,c=%.4f,%.4f,%.4f  min ratio %.4f" % (st, a, b, c, r.fun))
print("   smallest ratio found: %.4f (a value < 1 would contradict the certificate)" % best)
