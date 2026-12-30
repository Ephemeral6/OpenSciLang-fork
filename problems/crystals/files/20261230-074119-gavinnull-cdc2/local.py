"""Local lemma at the FCC representatives (o-16).

Gram G(x) = [[1, f, e], [f, b, d], [e, d, c]],  x = (b, c, d, e, f),
q_n(x) = n^T G(x) n = n1^2 + P_n . x,  E_s(x) = sum_{n != 0} q_n(x)^-s,
R = E3^2/E6,  g = E3^2 - R_F E6 = E6 (R - R_F),  R_F = R(x0) (exact, unknown).

Claim, for each representative x0 and T = 5/512:
    g(x) < 0, i.e. R(x) < R_F, for all x with 0 < |x - x0|_2 <= T.
Proof: phi(t) = g(x0 + t u), |u|_2 = 1.  phi(0) = 0, phi'(0) = 0 (grad R(x0) = 0 by the
O_h symmetry, see the record).  Taylor:  phi(t)/t^2 <= a + b t + c t^2 + K5 t^3/120 with
a = q2(u)/2, b = q3(u)/6, c = q4(u)/24 (forms at x0) and K5 >= sup |phi'''''|.
With theta = t/T in [0, 1]:  phi/t^2 <= a + theta (bT + max(cT^2, 0) + K5 T^3/120).
So it suffices that  q2(u) < 0  and  Phi(u) = q2/2 + T q3/6 + T^2 max(q4, 0)/24
+ T^3 K5/120 < 0  for every unit u.  Both are checked here with outward error bounds.

Lattice sums: direct sum over FCC points |v|^2 <= RQ (v = (i,j,k)/sqrt2, i+j+k even,
nearest-neighbour distance 1) and a tail bound for |v|^2 > RQ.
Floating point: every float sum gets an error allowance 1e-9 * (sum of |terms|)
(>= gamma_N for N <= 10^6 terms plus the per-term rounding); the tensor algebra is
done in mpmath interval arithmetic.

Usage: python3 local.py [RQ]"""
import itertools
import math
import sys
from fractions import Fraction as Fr
import numpy as np
import mpmath
from mpmath import iv

iv.prec = 80
RQ = int(sys.argv[1]) if len(sys.argv) > 1 else 1600
T = Fr(5, 512)
REPS = [(1, 1, Fr(1, 2), Fr(1, 2), Fr(1, 2)), (1, 1, 0, Fr(1, 2), Fr(1, 2)), (1, 1, Fr(-1, 2), 0, Fr(1, 2)),
        (1, 1, Fr(-1, 2), Fr(1, 2), 0), (1, 1, Fr(1, 2), 0, Fr(1, 2)), (1, 1, Fr(1, 2), Fr(1, 2), 0)]
REL = 1e-9

# ---------------------------------------------------------------- lattice points
M = int(math.isqrt(2 * RQ)) + 1
r = np.arange(-M, M + 1)
I, J, K = [a.ravel() for a in np.meshgrid(r, r, r, indexing='ij')]
n2 = I * I + J * J + K * K
sel = ((I + J + K) % 2 == 0) & (n2 > 0) & (n2 <= 2 * RQ)
V2 = np.stack([I[sel], J[sel], K[sel]], 1).astype(np.int64)      # sqrt(2) v
Q = ((V2 ** 2).sum(1) // 2).astype(np.float64)                     # |v|^2, integer
assert np.all((V2 ** 2).sum(1) % 2 == 0)
NN = V2[Q == 1]
assert len(NN) == 12


def tail(s):
    """Upper bound (Fraction) for sum_{|v|^2 > RQ} |v|^-2s over FCC (nn distance 1).
    Voronoi cells (volume 1/sqrt2, circumradius rho = 1/sqrt2) of the points with
    |v| <= r lie in the ball of radius r + rho, so N(r) <= sqrt2 (4 pi/3)(r + rho)^3;
    then sum <= int_R^oo 2s r^(-2s-1) N(r) dr  (Abel summation, f decreasing)."""
    PI = Fr(355, 113)            # > pi
    S2 = Fr(141422, 100000)      # > sqrt 2
    rho = Fr(70711, 100000)      # > 1/sqrt 2
    Rlo = Fr(math.isqrt(RQ))     # R = sqrt(RQ) >= Rlo; RQ is a square here
    assert Rlo * Rlo == RQ
    C = S2 * 4 * PI / 3
    tot = Fr(0)
    for j in range(4):
        tot += math.comb(3, j) * rho ** (3 - j) * Rlo ** (j - 2 * s) / (2 * s - j)
    return 2 * s * C * tot


def gram(x):
    b, c, d, e, f = x
    return [[1, f, e], [f, b, d], [e, d, c]]


def find_basis(x0):
    G0 = gram(x0)
    for a, b, c in itertools.product(NN, repeat=3):
        Bm = np.stack([a, b, c], 1)
        G = Bm.T @ Bm                     # = 2 * Gram
        if all(Fr(int(G[i, j]), 2) == Fr(G0[i][j]) for i in range(3) for j in range(3)):
            if round(abs(np.linalg.det(Bm))) == 2:      # det(B) = 2 / (2 sqrt2) * ... primitive
                return Bm
    raise RuntimeError('no basis')


def lam_min_lower(x0):
    """Rational lower bound for the smallest eigenvalue of G0 (bisection + LDL^T)."""
    G0 = [[Fr(v) for v in row] for row in gram(x0)]

    def pd(t):
        A = [[G0[i][j] - (t if i == j else 0) for j in range(3)] for i in range(3)]
        for k in range(3):
            if A[k][k] <= 0:
                return False
            for i in range(k + 1, 3):
                m = A[i][k] / A[k][k]
                for j in range(k, 3):
                    A[i][j] -= m * A[k][j]
        return True
    lo, hi = Fr(0), Fr(1)
    for _ in range(30):
        mid = (lo + hi) / 2
        if pd(mid):
            lo = mid
        else:
            hi = mid
    return lo


def ivn(x, err):
    return iv.mpf([float(x) - float(err), float(x) + float(err)]) if err else iv.mpf(float(x))


def to_iv_tensor(mid, err):
    out = np.empty(mid.shape, dtype=object)
    for idx in np.ndindex(mid.shape):
        out[idx] = iv.mpf([mid[idx], mid[idx]]) + iv.mpf([-err[idx], err[idx]])
    return out


def sym(Tn):
    k = Tn.ndim
    perms = list(itertools.permutations(range(k)))
    acc = None
    for p in perms:
        tp = np.transpose(Tn, p)
        acc = tp if acc is None else acc + tp
    return acc * iv.mpf(1) / len(perms)


def outer(a, b):
    return np.multiply.outer(a, b)


def frob_up(Tn):
    """upper bound of Frobenius norm of an interval tensor."""
    s = iv.mpf(0)
    for v in Tn.flat:
        m = max(abs(v.a), abs(v.b))
        s += iv.mpf(m) * iv.mpf(m)
    return float(iv.sqrt(s).b)


def mid_rad(Tn):
    """float centre and radius covering each interval entry."""
    a = np.vectorize(lambda v: float(v.a))(Tn).astype(float)
    b = np.vectorize(lambda v: float(v.b))(Tn).astype(float)
    mid = (a + b) / 2
    rad = np.maximum(b - mid, mid - a) + 4.5e-16 * (np.abs(a) + np.abs(b)) + 1e-300
    return mid, rad


def fsym(Tn):
    perms = list(itertools.permutations(range(Tn.ndim)))
    return sum(np.transpose(Tn, p) for p in perms) / len(perms)


def poch(s, k):
    return math.prod(range(s, s + k))


def run(x0):
    Bm = find_basis(x0)
    N = np.linalg.solve(Bm.astype(float), V2.T.astype(float)).T
    N = np.rint(N).astype(np.int64)
    assert np.array_equal(N @ Bm.T, V2)
    P = np.stack([N[:, 1] ** 2, N[:, 2] ** 2, 2 * N[:, 1] * N[:, 2], 2 * N[:, 0] * N[:, 2],
                  2 * N[:, 0] * N[:, 1]], 1).astype(np.float64)
    # check q = n1^2 + P.x0 exactly (x0 has halves)
    x0f = np.array([float(v) for v in x0])
    assert np.array_equal(N[:, 0] ** 2 + P @ x0f, Q)
    lam = lam_min_lower(x0)
    kap = math.sqrt(2) / float(lam) * (1 + 1e-12)           # |P_n|_2 <= kap q_n
    Pn = np.sqrt((P * P).sum(1)) * (1 + 1e-15)
    assert np.all(Pn <= kap * Q)
    tails = {s: float(tail(s)) * (1 + 1e-12) for s in (3, 6)}
    # --- moment tensors m_{s,k} = sum q^{-s-k} P^{(x)k}, with error radius
    # entries of P^{(x)k} are bounded by |P_n|_2^k <= (kap q_n)^k, so each tail entry is
    # at most kap^k * tail_s
    d = {}
    for s in (3, 6):
        w = Q ** (-s)
        tot = float(w.sum())
        err = REL * tot + tails[s]
        d[s, 0] = iv.mpf([tot, tot]) + iv.mpf([-err, err])
        for k in range(1, 5):
            w = Q ** (-(s + k))
            sub = 'abcd'[:k]
            spec = 'n,' + ','.join('n' + ch for ch in sub) + '->' + sub
            mid = np.einsum(spec, w, *([P] * k))
            ab = np.einsum(spec, w, *([np.abs(P)] * k))
            err = REL * ab + tails[s] * kap ** k * (1 + 1e-12)
            d[s, k] = to_iv_tensor(mid, err) * ((-1) ** k * poch(s, k))
    E3, E6 = d[3, 0], d[6, 0]
    RF = E3 * E3 / E6
    q2 = 2 * outer(d[3, 1], d[3, 1]) + d[3, 2] * (2 * E3) - d[6, 2] * RF
    q3 = 6 * sym(outer(d[3, 1], d[3, 2])) + d[3, 3] * (2 * E3) - d[6, 3] * RF
    q4 = 6 * sym(outer(d[3, 2], d[3, 2])) + 8 * sym(outer(d[3, 1], d[3, 3])) + d[3, 4] * (2 * E3) - d[6, 4] * RF
    # --- K5
    Tf = float(T)
    fac = 1.0 - Tf * kap
    assert fac > 0
    S = {}
    for s in (3, 6):
        for k in range(6):
            dsum = (Q ** (-(s + k)) * Pn ** k).sum() * (1 + REL)
            S[s, k] = (dsum + tails[s] * kap ** k) * (1 + 1e-12) / fac ** (s + k) * (1 + 1e-12)
    E3up = float(E3.b) / fac ** 3 * (1 + 1e-12)
    K5 = (2 * E3up * poch(3, 5) * S[3, 5] + 10 * (3 * S[3, 1]) * (poch(3, 4) * S[3, 4])
          + 20 * (12 * S[3, 2]) * (60 * S[3, 3]) + float(RF.b) * poch(6, 5) * S[6, 5]) * (1 + 1e-12)
    C5 = Tf ** 3 * K5 / 120 * (1 + 1e-12)
    # --- a < 0: -q2 positive definite (exact rational LDL^T of -mid - eps I)
    q2m, q2r = mid_rad(q2)
    q3m, q3r = mid_rad(q3)
    q4m, q4r = mid_rad(q4)
    # symmetrise the float centres (the gradient/Hessian formulas below assume symmetric
    # tensors); the form values change by O(1e-16 ||F||_F), which is added to the radius
    q2m, q3m, q4m = [fsym(t) for t in (q2m, q3m, q4m)]
    q2r, q3r, q4r = [r_ + 1e-14 * np.sqrt((t ** 2).sum()) for r_, t in ((q2r, q2m), (q3r, q3m), (q4r, q4m))]
    eps2 = float(np.sqrt((q2r ** 2).sum())) * 1.001
    A = [[-Fr(q2m[i, j]) - (Fr(eps2) if i == j else 0) for j in range(5)] for i in range(5)]
    piv = []
    for k in range(5):
        piv.append(A[k][k])
        if A[k][k] <= 0:
            break
        for i in range(k + 1, 5):
            mlt = A[i][k] / A[k][k]
            for j in range(k, 5):
                A[i][j] -= mlt * A[k][j]
    q2_negdef = all(p > 0 for p in piv) and len(piv) == 5
    lam_q2 = np.linalg.eigvalsh(q2m)
    res = sphere_bnb(q2m, q2r, q3m, q3r, q4m, q4r, Tf, C5)
    return dict(x0=[str(v) for v in x0], basis_sqrt2=Bm.T.tolist(), lam_min_G0_lower=float(lam), kappa=kap,
                E3=[float(E3.a), float(E3.b)], E6=[float(E6.a), float(E6.b)], RF=[float(RF.a), float(RF.b)],
                tail3=tails[3], tail6=tails[6], eig_q2=lam_q2.tolist(), q2_rad_frob=eps2, q2_negdef=q2_negdef,
                frob_q3=frob_up(q3), frob_q4=frob_up(q4), K5=K5, C5=C5, **res)


def sphere_bnb(q2m, q2r, q3m, q3r, q4m, q4r, Tf, C5, maxdepth=12):
    """Upper bound of Phi(u) = q2/2 + T q3/6 + T^2 max(q4,0)/24 + C5 over the unit sphere.
    Caps: boxes W on the faces of [-1,1]^5; for w in W, u = w/|w| satisfies
    |u - uc| <= delta = 2 |h|_2 / |c| with uc = c/|c|.  For a degree-k form f with
    coefficient tensor F (interval mid +- rad) and |u| = |uc| = 1:
      f(u) <= fm(uc) + |grad_tan fm(uc)| delta + |k fm(uc)| delta^2/2
              + k(k-1)/2 ||Fm||_F (1+delta)^(k-2) delta^2 + ||rad||_F (1+delta)^k
    (u.uc = 1 - |u-uc|^2/2, Euler: grad fm(uc).uc = k fm(uc))."""
    nq2, nq3, nq4 = [float(np.sqrt((t ** 2).sum())) for t in (q2m, q3m, q4m)]
    r2, r3, r4 = [float(np.sqrt((t ** 2).sum())) for t in (q2r, q3r, q4r)]
    boxes = []
    g = (np.arange(4) - 1.5) / 2.0          # 4 cells per axis on [-1,1], centres
    cells = np.array(list(itertools.product(g, repeat=4)))
    for ax in range(5):
        for sgn in (-1.0, 1.0):
            c = np.zeros((len(cells), 5))
            c[:, [i for i in range(5) if i != ax]] = cells
            c[:, ax] = sgn
            h = np.full((len(cells), 5), 0.25)
            h[:, ax] = 0.0
            boxes.append((c, h))
    C = np.concatenate([b[0] for b in boxes])
    H = np.concatenate([b[1] for b in boxes])
    worst = -np.inf
    total = 0
    maxdep = 0
    nfail = 0
    stack = [(C, H, 0)]
    while stack:
        C, H, depth = stack.pop()
        if len(C) > 200000:
            stack.append((C[200000:], H[200000:], depth))
            C, H = C[:200000], H[:200000]
        maxdep = max(maxdep, depth)
        total += len(C)
        nc = np.sqrt((C * C).sum(1))
        uc = C / nc[:, None]
        delta = 2 * np.sqrt((H * H).sum(1)) / nc * (1 + 1e-12)

        def bound(Fm, nF, rF, k):
            if k == 2:
                val = np.einsum('ab,na,nb->n', Fm, uc, uc)
                grad = 2 * np.einsum('ab,nb->na', Fm, uc)
            elif k == 3:
                val = np.einsum('abc,na,nb,nc->n', Fm, uc, uc, uc)
                grad = 3 * np.einsum('abc,nb,nc->na', Fm, uc, uc)
            else:
                val = np.einsum('abcd,na,nb,nc,nd->n', Fm, uc, uc, uc, uc)
                grad = 4 * np.einsum('abcd,nb,nc,nd->na', Fm, uc, uc, uc)
            gt = grad - (grad * uc).sum(1)[:, None] * uc
            gtn = np.sqrt((gt * gt).sum(1))
            # float evaluation error of val and grad: allowance 1e-12 * nF * k (|uc| = 1)
            fl = 1e-12 * nF * (k + 1) * (1 + delta) ** k
            return (val + gtn * delta + np.abs(k * val) * delta ** 2 / 2
                    + k * (k - 1) / 2 * nF * (1 + delta) ** (k - 2) * delta ** 2 + rF * (1 + delta) ** k
                    + fl * (1 + delta)) * (1 + 1e-12) + 1e-300
        b2 = bound(q2m, nq2, r2, 2)
        b3 = bound(q3m, nq3, r3, 3)
        b4 = bound(q4m, nq4, r4, 4)
        Phi = 0.5 * b2 + Tf / 6 * b3 + Tf * Tf / 24 * np.maximum(b4, 0.0) + C5
        Phi = Phi + 1e-12 * (np.abs(0.5 * b2) + Tf / 6 * np.abs(b3) + Tf * Tf / 24 * np.abs(b4) + C5)
        ok = Phi < 0
        worst = max(worst, float(Phi[ok].max()) if ok.any() else -np.inf)
        bad = ~ok
        if not bad.any():
            continue
        if depth >= maxdepth:
            nfail += int(bad.sum())
            continue
        Cb, Hb = C[bad], H[bad]
        # split every free axis in two (16 children)
        newC, newH = [], []
        for signs in itertools.product((-0.5, 0.5), repeat=5):
            s = np.array(signs)
            free = (Hb > 0)
            newC.append(Cb + np.where(free, s * Hb, 0.0))
            newH.append(np.where(free, Hb / 2, 0.0))
        # children differing only in a fixed axis coincide: deduplicate
        NC = np.concatenate(newC)
        NH = np.concatenate(newH)
        key = np.round(np.concatenate([NC, NH], 1) * 2 ** 20).astype(np.int64)
        _, idx = np.unique(key, axis=0, return_index=True)
        stack.append((NC[idx], NH[idx], depth + 1))
    return dict(sphere_boxes=total, sphere_depth=maxdep, sphere_fail=nfail, sphere_max_Phi_passed=worst)


if __name__ == '__main__':
    import json
    print('RQ', RQ, 'T', str(T), float(T), 'tail3', float(tail(3)), 'tail6', float(tail(6)), flush=True)
    allok = True
    for x0 in REPS:
        out = run(x0)
        ok = out['q2_negdef'] and out['sphere_fail'] == 0
        allok &= ok
        out['LOCAL_LEMMA_OK'] = ok
        print(json.dumps(out), flush=True)
    print('ALL_REPS_OK', allok)
