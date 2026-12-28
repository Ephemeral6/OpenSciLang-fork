# Independent check of ExpF/SWI affine invariance, Tian et al. (2020) HESS 24:4659, Eqs. 1, 4-6.
# Written from the paper only; does not use any code from the record under review.
from fractions import Fraction as F
import random, math
import numpy as np

def swi_norm(x, lo=None, hi=None):            # Eq. 4; lo/hi default to series extrema
    lo = min(x) if lo is None else lo
    hi = max(x) if hi is None else hi
    return [(v - lo) / (hi - lo) for v in x]

def expf(ms, q):                              # Eqs. 5-6, q[n] = exp(-(t_n - t_{n-1})/T), q[0] unused
    swi, K = [ms[0]], [1]                     # SWI_{m,t1} = ms_{t1}, K_{t1} = 1
    for n in range(1, len(ms)):
        k = K[-1] / (K[-1] + q[n])
        K.append(k)
        swi.append(swi[-1] + k * (ms[n] - swi[-1]))
    return swi, K

def closed_form(ms, q):                       # K_n = 1/S_n, SWI_n = sum w_i ms_i / S_n
    swi, K = [], []
    for n in range(len(ms)):
        w, num, S = 1, 0, 0
        for i in range(n, -1, -1):
            num += w * ms[i]; S += w
            if i > 0: w *= q[i]
        swi.append(num / S); K.append(1 / S)
    return swi, K

def metrics(est, obs):                        # RSR, R, NSE (Moriasi et al. 2007)
    e, o = np.array(est, float), np.array(obs, float)
    rmse = math.sqrt(np.mean((e - o) ** 2)); sd = np.std(o)
    nse = 1 - np.sum((e - o) ** 2) / np.sum((o - o.mean()) ** 2)
    return rmse / sd, float(np.corrcoef(e, o)[0, 1]), float(nse)

rng = random.Random(20201125)
out = []
# 1) exact (Fraction) identities with rational decay factors q in (0,1)
n_exact, ok_closed, ok_inv = 200, 0, 0
for trial in range(n_exact):
    N = rng.randint(2, 25)
    theta = [F(rng.randint(50, 450), 1000) for _ in range(N)]
    if len(set(theta)) < 2: theta[0] += F(1, 1000)
    q = [F(0)] + [F(rng.randint(1, 999), 1000) for _ in range(N - 1)]
    ms = swi_norm(theta)
    s1, k1 = expf(ms, q); s2, k2 = closed_form(ms, q)
    ok_closed += (s1 == s2 and k1 == k2)
    a = F(rng.randint(1, 500), rng.randint(1, 100)); b = F(rng.randint(-1000, 1000), rng.randint(1, 100))
    s3, _ = expf(swi_norm([a * v + b for v in theta]), q)
    # equivariance of the raw filter (weights sum to 1)
    r1, _ = expf(theta, q); r2, _ = expf([a * v + b for v in theta], q)
    ok_inv += (s3 == s1 and all(y == a * x + b for x, y in zip(r1, r2)))
out.append(f"exact: closed form K_n=1/S_n and weighted mean hold in {ok_closed}/{n_exact}; "
           f"a>0 invariance of Eq4+ExpF and equivariance of raw ExpF hold in {ok_inv}/{n_exact}")

# 2) float with real exp(-dt/T), irregular daily gaps, metrics vs a synthetic observed subsurface series
N = 400
t = np.cumsum([1] + [rng.choice([1, 1, 1, 2, 3]) for _ in range(N - 1)]).astype(float)
surf = 0.25 + 0.1 * np.sin(t / 20) + np.array([rng.gauss(0, 0.03) for _ in range(N)])
obs_sub = 0.30 + 0.05 * np.sin((t - 8) / 20) + np.array([rng.gauss(0, 0.01) for _ in range(N)])
obs_swi = swi_norm(list(obs_sub))
def run(x, T):
    q = [0.0] + [math.exp(-(t[i] - t[i - 1]) / T) for i in range(1, N)]
    return expf(swi_norm(list(x)), q)[0]
T = 12.0
base = run(surf, T); mb = metrics(base, obs_swi)
out.append(f"float base T={T}: RSR={mb[0]:.6f} R={mb[1]:.6f} NSE={mb[2]:.6f}")
maxd = 0.0
for a, b in [(2.0, 0.1), (0.01, -3.0), (100.0, 7.0), (1.3, 0.0)]:
    s = run(a * surf + b, T); maxd = max(maxd, max(abs(u - v) for u, v in zip(s, base)))
    m = metrics(s, obs_swi)
    out.append(f"  a={a} b={b}: max|dSWI|={max(abs(u - v) for u, v in zip(s, base)):.2e} "
               f"dRSR={m[0]-mb[0]:.1e} dR={m[1]-mb[1]:.1e} dNSE={m[2]-mb[2]:.1e}")
# T_opt by max NSE is unchanged
Ts = np.arange(1, 61)
def topt(x): return Ts[int(np.argmax([metrics(run(x, T_), obs_swi)[2] for T_ in Ts]))]
out.append(f"  T_opt(NSE, T=1..60 d): original={topt(surf)} transformed(a=2,b=0.1)={topt(2*surf+0.1)}")

# 3) negative controls
s = run(-1.0 * surf + 1.0, T)
out.append(f"neg a=-1: max|SWI'-(1-SWI)|={max(abs(u-(1-v)) for u,v in zip(s,base)):.2e}; "
           f"R {metrics(s,obs_swi)[1]:.4f} vs {mb[1]:.4f}; NSE {metrics(s,obs_swi)[2]:.4f}")
x = np.clip(2.0 * surf + 0.1, None, 0.6)          # clip to a physical upper bound
s = run(x, T); m = metrics(s, obs_swi)
out.append(f"clip at 0.6 after a=2,b=0.1: max|dSWI|={max(abs(u-v) for u,v in zip(s,base)):.3f}; NSE {m[2]:.4f} vs {mb[2]:.4f}")
def run_fixed(x, lo, hi, T):
    q = [0.0] + [math.exp(-(t[i] - t[i - 1]) / T) for i in range(1, N)]
    return expf(swi_norm(list(x), lo, hi), q)[0]
s0 = run_fixed(surf, 0.0, 0.5, T); s1 = run_fixed(2 * surf + 0.1, 0.0, 0.5, T)
out.append(f"fixed bounds [0,0.5] (not series extrema): max|dSWI|={max(abs(u-v) for u,v in zip(s0,s1)):.3f}")
# Eq. 1 profile weights; common slope keeps affine, per-layer slopes do not
w = np.array([10, 10, 10, 20, 20]) / 70.0
L = np.array([[rng.uniform(0.1, 0.4) for _ in range(5)] for _ in range(300)])
P = L @ w
P2 = (2 * L + 0.1) @ w
out.append(f"Eq1 weights sum={w.sum():.15f}; common a=2,b=0.1: max|SWI(P2)-SWI(P)|="
           f"{max(abs(u-v) for u,v in zip(swi_norm(list(P2)), swi_norm(list(P)))):.2e}")
A = np.array([1, 2, 3, 4, 5.0]); P3 = (L * A) @ w
out.append(f"Eq1 per-layer slopes 1..5: max|SWI(P3)-SWI(P)|="
           f"{max(abs(u-v) for u,v in zip(swi_norm(list(P3)), swi_norm(list(P)))):.3f}")
print("\n".join(out))
