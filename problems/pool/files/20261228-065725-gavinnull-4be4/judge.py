"""Independent rebuild of a TheoSea-style judge (Stalzer & Ju, Appl. Sci. 2019, 9, 2899).

Fields: Eq. (6)-(7) far-field dipole, written in Cartesian form, B' = c B (Sec. 3.1).
Derivatives: exact symbolic (sympy), evaluated with mpmath at 60 digits, then cast to float64.
Judge (Sec. 2.2): zero columns with norm < ZERO (1e-30), normalise each column by its max |.|,
SVD; relation accepted if s_min / s_max < RATIO (1e-3).  Rows = 5 x number of terms.
Costs: Table 1 (F 1, div 4, d/dt 4, curl 7, lap 19, d2/dt2 19).
Usage: python judge.py MODE SEED [scaleE] [rowmode]
  MODE   single  -> omega = 100 for every row
         mixed   -> omega alternates 100, 137 by row
  rowmode comp1 -> one Cartesian component per sample (last component where all columns nonzero)
          comp3 -> all three components stacked
"""
import sys, itertools, random
import numpy as np
import sympy as sp
import mpmath as mp

mp.mp.dps = 60
x, y, z, t, w = sp.symbols('x y z t w', real=True)
c = sp.Integer(299792458)
mu = 4 * sp.pi * sp.Rational(1, 10**7)
p0 = sp.Integer(100000)
r = sp.sqrt(x**2 + y**2 + z**2)
ph = sp.cos(w * (t - r / c))
K = mu * p0 * w**2 / (4 * sp.pi)
# theta-hat component times -K sin(theta)/r ;  phi-hat component times -K sin(theta)/(c r), then times c
E = sp.Matrix([-K * ph * z * x / r**3, -K * ph * z * y / r**3, K * ph * (x**2 + y**2) / r**3])
Bp = sp.Matrix([K * ph * y / r**2, -K * ph * x / r**2, 0])  # = c*B, B from Eq. (7)

def curl(F):
    return sp.Matrix([sp.diff(F[2], y) - sp.diff(F[1], z),
                      sp.diff(F[0], z) - sp.diff(F[2], x),
                      sp.diff(F[1], x) - sp.diff(F[0], y)])

def lap(F):
    return sp.Matrix([sum(sp.diff(F[i], v, 2) for v in (x, y, z)) for i in range(3)])

def div(F):
    return sp.diff(F[0], x) + sp.diff(F[1], y) + sp.diff(F[2], z)

VEC = {  # name: (cost, expression)
    'E': (1, E), 'B': (1, Bp),
    'dtE': (4, E.diff(t)), 'dtB': (4, Bp.diff(t)),
    'curlE': (7, curl(E)), 'curlB': (7, curl(Bp)),
    'lapE': (19, lap(E)), 'lapB': (19, lap(Bp)),
    'dt2E': (19, E.diff(t, 2)), 'dt2B': (19, Bp.diff(t, 2)),
}
SCA = {'divE': (4, div(E)), 'divB': (4, div(Bp))}
FV = {k: sp.lambdify((x, y, z, t, w), list(v[1]), 'mpmath') for k, v in VEC.items()}
FS = {k: sp.lambdify((x, y, z, t, w), v[1], 'mpmath') for k, v in SCA.items()}

ZERO, RATIO = 1e-30, 1e-3

def sample(rng):
    th = rng.random() * mp.pi
    phi = rng.random() * 2 * mp.pi
    R = mp.mpf(1e17) + (mp.mpf(rng.random()) - mp.mpf('0.5')) * 1000
    tt = mp.mpf(rng.random()) * 30
    return R * mp.sin(th) * mp.cos(phi), R * mp.sin(th) * mp.sin(phi), R * mp.cos(th), tt

def build(terms, rng, mode, scaleE, rowmode, scalar):
    n = 5 * len(terms)
    cols = {k: [] for k in terms}
    for i in range(n):
        om = 100 if (mode == 'single' or i % 2 == 0) else 137
        X = sample(rng)
        vals = {}
        for k in terms:
            f = FS[k] if scalar else FV[k]
            v = f(*X, mp.mpf(om))
            s = scaleE if k.endswith('E') else 1
            vals[k] = [s * v] if scalar else [s * vv for vv in v]
        if scalar or rowmode == 'comp3':
            for k in terms:
                cols[k].extend(float(vv) for vv in vals[k])
        else:  # comp1
            ok = [j for j in range(3) if all(vals[k][j] != 0 for k in terms)]
            if not ok:
                return None
            j = ok[-1]
            for k in terms:
                cols[k].append(float(vals[k][j]))
    return np.array([cols[k] for k in terms]).T

def judge(M):
    M = M.copy()
    for j in range(M.shape[1]):
        if np.linalg.norm(M[:, j]) < ZERO:
            M[:, j] = 0.0
    for j in range(M.shape[1]):
        m = np.max(np.abs(M[:, j]))
        if m > 0:
            M[:, j] /= m
    s = np.linalg.svd(M, compute_uv=False)
    ratio = s[-1] / s[0] if s[0] > 0 else 0.0
    return ratio < RATIO, ratio

def search(alpha, rng, mode, scaleE, rowmode, scalar, qmax):
    names = list(alpha)
    subsets = []
    for k in range(1, len(names) + 1):
        for S in itertools.combinations(names, k):
            q = sum(alpha[s][0] for s in S)
            if q <= qmax:
                subsets.append((q, S))
    subsets.sort(key=lambda a: (a[0], len(a[1]), a[1]))
    valid = []
    for q, S in subsets:
        if any(set(V) <= set(S) for V in valid):
            continue  # contains an accepted relation (Sec. 2.2: sub-theories removed)
        M = build(S, rng, mode, scaleE, rowmode, scalar)
        if M is None:
            continue
        ok, ratio = judge(M)
        if ok:
            valid.append(S)
            print(f"  ACCEPT q={q:2d} {' + '.join(S):30s} ratio={ratio:.3e}")
    return valid

if __name__ == '__main__':
    mode, seed = sys.argv[1], int(sys.argv[2])
    scaleE = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
    rowmode = sys.argv[4] if len(sys.argv) > 4 else 'comp1'
    rng = random.Random(seed)
    print(f"mode={mode} seed={seed} scaleE={scaleE} rowmode={rowmode}")
    print(" vector alphabet (Table 1 costs), q<=40:")
    search(VEC, rng, mode, scaleE, rowmode, False, 40)
    print(" scalar alphabet:")
    search(SCA, rng, mode, scaleE, rowmode, True, 8)
