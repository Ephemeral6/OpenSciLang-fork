"""Independent recomputation for legacy-d6cc05efe486 (Ene et al., Mathematics 2022, 10, 4118).
Usage: python -I check.py data_A1.json      (numpy + scipy; about 10 s)"""
import sys, json, math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import ellipj, ellipk, ellipkinc

D = json.load(open(sys.argv[1], encoding='utf-8'))
k = math.sqrt(0.5)                      # R*sqrt(2), R = sqrt((y0^2+z0^2)/2) = 0.5, Eq. (3)
v0, x0 = math.atan(0.5 / 0.5), 0.5      # Eq. (6)
W0 = 0.1212240932
res = {}

def make_oham(cos_t, sin_t, freqs=None):
    C = np.array([t['coef'] for t in cos_t]); B = np.array([t['coef'] for t in sin_t])
    w = np.array([t['freq'] for t in cos_t]) if freqs is None else np.asarray(freqs)
    def f(t):
        t = np.atleast_1d(t)[:, None]
        return ((C * np.cos(w * t) + B * np.sin(w * t)).sum(1),
                (w * (B * np.cos(w * t) - C * np.sin(w * t))).sum(1))
    return f, C, B, w
oham, C, B, w = make_oham(D['cos'], D['sin'])

# C2: printed frequencies vs (2j+1) w0
fw = max(abs(t['freq'] - (2 * j + 1) * W0) for j, t in enumerate(D['cos']))
fw = max(fw, max(abs(t['freq'] - (2 * j + 1) * W0) for j, t in enumerate(D['sin'])))
res['C2 max |printed freq - (2j+1)w0|'] = fw
res['Eq.(32) check: C0 - v(0), B0 - x0/w0'] = (C[0] - v0, B[0] - x0 / W0)
res['vbar(0) - pi/4, vbar\'(0) - 0.5'] = (oham(0.0)[0][0] - v0, oham(0.0)[1][0] - x0)

# references
def rhs(t, y): return [y[1], k * math.sin(y[0])]
def R1(ts):
    s = solve_ivp(rhs, (0, max(ts)), [v0, x0], method='DOP853', rtol=1e-13, atol=1e-13, t_eval=ts, dense_output=False)
    return s.y[0], s.y[1]
def rk4(tend, h, k=k):
    n = round(tend / h); h = tend / n; v, x = v0, x0
    for _ in range(n):
        a1, b1 = x, k * math.sin(v); a2, b2 = x + h / 2 * b1, k * math.sin(v + h / 2 * a1)
        a3, b3 = x + h / 2 * b2, k * math.sin(v + h / 2 * a2); a4, b4 = x + h * b3, k * math.sin(v + h * a3)
        v += h / 6 * (a1 + 2 * a2 + 2 * a3 + a4); x += h / 6 * (b1 + 2 * b2 + 2 * b3 + b4)
    return v, x
def R2(t):  # Richardson extrapolation of RK4, h = 1e-3 and 5e-4
    if t == 0: return v0, x0
    a, b = rk4(t, 1e-3), rk4(t, 5e-4)
    return tuple((16 * bb - aa) / 15 for aa, bb in zip(a, b))
E = x0 ** 2 / 2 + k * math.cos(v0)          # conserved
m = (E + k) / (2 * k)                         # s^2, u = v - pi, sin(u/2) = s sn(sqrt(k)(t - t0) | m)
s_ = math.sqrt(m)
tau0 = -ellipkinc(math.asin(math.sin((math.pi - v0) / 2) / s_), m)   # sin(u0/2) = -sin(3pi/8)
def R3(ts):
    sn, cn, dn, _ = ellipj(math.sqrt(k) * np.asarray(ts) + tau0, m)
    return math.pi + 2 * np.arcsin(s_ * sn), 2 * s_ * math.sqrt(k) * cn
T = 4 * ellipk(m) / math.sqrt(k)
res['C4 true period T, A1 period 2pi/w0, ratio'] = (T, 2 * math.pi / W0, 2 * math.pi / W0 / T)
res['range of v [vmin, vmax]'] = (math.acos(E / k), 2 * math.pi - math.acos(E / k))

# P1: three references agree
tt = np.array([0, 2, 5, 10, 16, 20, 25, 30.0])
r1, r3 = R1(tt), R3(tt)
r2 = np.array([R2(t) for t in tt]).T
res['P1 max|R1-R3|, max|R2-R3| (v and x)'] = (float(max(abs(r1[0] - r3[0]).max(), abs(r1[1] - r3[1]).max())),
                                            float(max(abs(r2[0] - r3[0]).max(), abs(r2[1] - r3[1]).max())))
# P2: one period returns to start; energy drift
sT = solve_ivp(rhs, (0, T), [v0, x0], method='DOP853', rtol=1e-13, atol=1e-13)
res['P2 |state(T) - state(0)|'] = float(abs(sT.y[:, -1] - [v0, x0]).max())
res['P2 energy drift over T'] = float(abs(sT.y[1] ** 2 / 2 + k * np.cos(sT.y[0]) - E).max())

# C1: A1 reproduces Table A1 OHAM column
tA = np.array([r['t'] for r in D['tableA1']])
c1 = float(abs(oham(tA)[0] - [r['oham'] for r in D['tableA1']]).max())
res['C1 max|A1 - TableA1 OHAM col|'] = c1
# C3 antiperiodicity
rng = np.random.default_rng(1); tr = rng.uniform(0, 60, 50)
res['C3 max|vbar(t+pi/w0) + vbar(t)|'] = float(abs(oham(tr + math.pi / W0)[0] + oham(tr)[0]).max())

# C5 xyz error
grid = np.round(np.arange(0, 30.0001, 0.001), 6)
vr, xr = R3(grid); va, xa = oham(grid)
def gap(va, xa, vr, xr):
    return np.maximum.reduce([abs(xa - xr), k * abs(np.sin(va) - np.sin(vr)), k * abs(np.cos(va) - np.cos(vr))])
g = gap(va, xa, vr, xr)
res['C5 max xyz error on [0,20]'] = float(g[grid <= 20].max())
res['C5 max |v error| on [0,20]'] = float(abs(va - vr)[grid <= 20].max())
i = int(np.argmax(g > 0.01)); lo, hi = grid[i - 1], grid[i]
G = lambda t: gap(*oham(t), *R3([t]))[0] - 0.01
for _ in range(60):
    mid = (lo + hi) / 2
    lo, hi = (mid, hi) if G(mid) < 0 else (lo, mid)
res['C5 first t with xyz error > 0.01'] = (lo + hi) / 2
for tq in (21, 22, 23, 25):
    res[f'xyz error at t={tq}'] = float(gap(*oham(tq), *R3([tq]))[0])
# C6
tm = math.pi / W0
res['C6 t=pi/w0'] = tm
res['C6 A1 (v,x) at pi/w0'] = (float(oham(tm)[0][0]), float(oham(tm)[1][0]))
res['C6 reference (v,x) at pi/w0 (R3, R1)'] = (tuple(float(a[0]) for a in R3([tm])), tuple(float(a[-1]) for a in R1([0, tm])))
# where is the true solution at the mirror point (v=7pi/4, x=-0.5)?  times on orbit: t* + nT
# solve directly: v = 7pi/4 with x<0 -> sn decreasing branch: sqrt(k)t + tau0 = 2K - F(phi)
phi = math.asin(math.sin((7 * math.pi / 4 - math.pi) / 2) / s_)
tstar = (2 * ellipk(m) - ellipkinc(phi, m) - tau0) / math.sqrt(k)
res['true solution reaches mirror point (v=7pi/4, x=-0.5) at t*, t*+T'] = (tstar, tstar + T)
res['R3 at t* (v, x)'] = tuple(float(a[0]) for a in R3([tstar]))

# C7 Table A1 numerical column vs reference
vref = R3(tA)[0]
dn_ = abs(np.array([r['numerical'] for r in D['tableA1']]) - vref)
do_ = abs(np.array([r['oham'] for r in D['tableA1']]) - vref)
res['C7 max|Table numerical - ref| (value, t)'] = (float(dn_.max()), float(tA[dn_.argmax()]))
res['C7 max|Table OHAM - ref| (value, t)'] = (float(do_.max()), float(tA[do_.argmax()]))
res['C7 max printed eps_v'] = max(r['eps'] for r in D['tableA1'])
res['C7 printed eps_v - |num-oham| max'] = max(abs(r['eps'] - abs(r['numerical'] - r['oham'])) for r in D['tableA1'])
res['C7 per-t |num - ref|'] = [f'{t:g}:{d:.2e}' for t, d in zip(tA, dn_)]
# C8 Table A3 Nmax=25 column vs |ref - A1|
t3 = np.array([r['t'] for r in D['tableA3']])
e3 = abs(R3(t3)[0] - oham(t3)[0])
res['C8 t, printed eps(N=25), |ref-A1|'] = [f'{t:g}:{r["eps"][3]:.3e}/{e:.3e}' for t, r, e in zip(t3, D['tableA3'], e3)]

# negative controls
Cbad = [dict(t) for t in D['cos']]; Cbad[5]['coef'] *= -1
res['N1 flipped C5 sign: C1 diff'] = float(abs(make_oham(Cbad, D['sin'])[0](tA)[0] - [r['oham'] for r in D['tableA1']]).max())
res['N2 R*sqrt2 -> 2R: |ref(t=2) - table numerical(t=2)|'] = abs(rk4(2.0, 1e-3, k=1.0)[0] - D['tableA1'][1]['numerical'])
w_true = 2 * math.pi / T
res['N3 freq 2pi/T: C1 diff'] = float(abs(make_oham(D['cos'], D['sin'], [(2 * j + 1) * w_true for j in range(26)])[0](tA)[0]
                                       - [r['oham'] for r in D['tableA1']]).max())
res['N4 period with k passed as m vs T'] = abs(4 * ellipk(s_) / math.sqrt(k) - T)

for key, val in res.items():
    print(f'{key}: {val}')
