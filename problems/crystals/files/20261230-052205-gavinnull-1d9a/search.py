"""Adversarial numerical search for the N-step comparison
   A*Delta_N = A*[E_stack - (1/N) sum_j E_B(p_j,h_j)] >= 0   (numerical only).
usage: python search.py N hlo hhi nstart nrand procs seed [smin]
Region: 0.855 <= a <= b <= 1.032, b <= c <= a+b, steps p_j arbitrary, hlo <= h_j <= hhi.
Optional smin: squared distances across each single step must be >= smin (quadratic
penalty in the optimiser, rejection in random sampling; reported points show minsep).
"""
import sys, time
import numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize
from stack import delta, margin_terms

N = int(sys.argv[1]); HLO = float(sys.argv[2]); HHI = float(sys.argv[3])
NSTART = int(sys.argv[4]); NRAND = int(sys.argv[5]); PROCS = int(sys.argv[6]); SEED = int(sys.argv[7])
SMIN = float(sys.argv[8]) if len(sys.argv) > 8 else 0.0
DIM = 3 + 3 * N


def unpack(x):
    x = np.clip(x, 0, 1)
    a = 0.855 + 0.177 * x[0]
    b = a + (1.032 - a) * x[1]
    c = b + a * x[2]
    pf = (2 * x[3:3 + 2 * N] - 0.5).reshape(N, 2)       # fractional coords in [-0.5,1.5]
    h = HLO + (HHI - HLO) * x[3 + 2 * N:]
    return a, b, c, pf, h


def sep(a, b, c, pf, h):
    """min squared distance across a single step: min_j min_y |p_j - y|^2 + h_j^2."""
    m = (a + b - c) / 2
    best = np.inf
    for j in range(len(h)):
        for i0 in range(-2, 3):
            for j0 in range(-2, 3):
                x, y = pf[j][0] % 1.0 - i0, pf[j][1] % 1.0 - j0
                best = min(best, a * x * x + 2 * m * x * y + b * y * y + h[j]**2)
    return best


def pen(a, b, c, pf, h):
    return 1e3 * max(0.0, SMIN - sep(a, b, c, pf, h))**2 if SMIN > 0 else 0.0


def val(x):
    a, b, c, pf, h = unpack(x)
    return delta(a, b, c, pf, h) + pen(a, b, c, pf, h)


def ratio(x):
    a, b, c, pf, h = unpack(x)
    S, D2 = margin_terms(a, b, c, pf, h)
    den = (4 * S + 69 * D2) / 100
    if den < 1e-9:
        return 1000.0
    return delta(a, b, c, pf, h) / den + 1e3 * pen(a, b, c, pf, h)


def run(args):
    kind, seed = args
    rng = np.random.default_rng(seed)
    x0 = rng.uniform(0, 1, DIM)
    fun = val if kind == 'val' else ratio
    try:
        r = minimize(fun, x0, method='L-BFGS-B', bounds=[(0, 1)] * DIM,
                     options={'maxiter': 300, 'eps': 1e-7})
        return kind, float(r.fun), r.x.tolist(), bool(r.success)
    except Exception as e:
        return kind, np.inf, x0.tolist(), False


def rand_chunk(seed):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(NRAND // PROCS):
        x = rng.uniform(0, 1, DIM)
        a, b, c, pf, h = unpack(x)
        if SMIN > 0 and sep(a, b, c, pf, h) < SMIN:
            continue
        dl =delta(a, b, c, pf, h); S, D2 = margin_terms(a, b, c, pf, h)
        out.append((dl, dl / ((4 * S + 69 * D2) / 100), x.tolist()))
    return out


def show(x):
    a, b, c, pf, h = unpack(np.array(x))
    S, D2 = margin_terms(a, b, c, pf, h)
    return (f"a={a:.6f} b={b:.6f} c={c:.6f} pf={np.round(pf % 1.0, 6).tolist()} "
            f"h={np.round(h, 6).tolist()} A*Delta={delta(a,b,c,pf,h):.6e} S={S:.3e} D2={D2:.3e} minsep={sep(a,b,c,pf,h):.6f}")


if __name__ == '__main__':
    t0 = time.time()
    print(f"N={N} h in [{HLO},{HHI}] starts={NSTART} random={NRAND} procs={PROCS} seed={SEED} smin={SMIN}")
    with Pool(PROCS) as pool:
        R = [y for ch in pool.map(rand_chunk, [SEED * 1000 + i for i in range(PROCS)]) for y in ch]
        R.sort(key=lambda r: r[0])
        print(f"random points: {len(R)}; min A*Delta = {R[0][0]:.6e}; "
              f"min ratio A*Delta/((4S+69D2)/100) = {min(r[1] for r in R):.4f}")
        print("  lowest A*Delta random point:", show(R[0][2]))
        jobs = [('val', SEED * 100000 + i) for i in range(NSTART)] + \
               [('ratio', SEED * 100000 + 50000 + i) for i in range(NSTART)]
        res = pool.map(run, jobs)
    for kind in ('val', 'ratio'):
        rr = sorted([r for r in res if r[0] == kind], key=lambda r: r[1])
        nconv = sum(r[3] for r in rr)
        print(f"[{kind}] {len(rr)} starts, {nconv} reported converged; lowest three:")
        for r in rr[:3]:
            print(f"   f={r[1]:.6e}  {show(r[2])}")
    print(f"time {time.time()-t0:.0f}s")
