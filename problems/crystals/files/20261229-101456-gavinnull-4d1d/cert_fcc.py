"""Rigorous (Arb ball arithmetic, python-flint) computations at FCC.
Part 1: enclosures of E(F,3), E(F,6) for unit-covolume FCC (Ewald/Riemann split, exact
        Gram, tails bounded), free-scale FCC energy, FCC energy at covolume 21/20.
Part 2: Hessian of R(x) = Z3(G)^2/Z6(G) in the chart x=(b,c,d,e,f) (g11=1) at the six
        FCC representatives; direct lattice sums (q is an integer at FCC), exact integer
        coefficient sums, explicit tail bounds; negative-definiteness via leading minors."""
import numpy as np
from flint import arb, arb_mat, ctx

ctx.prec = 200
PI = arb.pi()

# ---------- Part 1 ----------
def Ga(a, x):  # int_1^inf t^(a-1) e^(-xt) dt = x^-a Gamma(a,x), decreasing in x
    return x.gamma_upper(a) / x ** a

def ewald_unit(Gq, Gi, s, K=9, lam=None, lamr=None):
    """Z_s for unit-covolume Gram (2^(1/3) * Gq), Gq given exactly with det 1/2;
    Gi = inverse of Gq (exact); lam, lamr lower bounds of lambda_min of Gq, Gq^-1."""
    al = arb(2) ** (arb(1) / 3)            # unit covolume: G' = al * Gq
    r = np.arange(-K, K + 1)
    N = np.array(np.meshgrid(r, r, r, indexing="ij")).reshape(3, -1).T
    N = N[np.any(N != 0, 1)]
    q2 = np.einsum("ni,ij,nj->n", N, Gq, N)     # Gq entries are multiples of 1/2 -> 2q integer
    qs2 = np.einsum("ni,ij,nj->n", N, Gi, N)
    tot = arb(0)
    for vals, scale, a in ((q2, al, arb(s)), (qs2, 1 / al, arb(1.5) - s)):
        u, cnt = np.unique(np.round(2 * vals).astype(np.int64), return_counts=True)
        for m, c in zip(u, cnt):
            tot += int(c) * Ga(a, PI * scale * arb(int(m)) / 2)
    # tails |n|_inf = k > K : count 24k^2+2, q' >= al*lam*k^2, q*' >= lamr*k^2/al
    tail = arb(0)
    for k in range(K + 1, K + 31):
        tail += (24 * k * k + 2) * (Ga(arb(s), PI * al * lam * k * k) + Ga(arb(1.5) - s, PI * lamr * k * k / al))
    # k >= K+31: G_a(x) <= e^-x/(x-5) for a <= 6, x > 5 (t^(a-1) <= e^((a-1)(t-1)));
    # consecutive terms decrease by a factor < 1/2, so the remainder is <= 2 x first term.
    k = K + 31; mu = min(al * lam, lamr / al)
    xk = PI * mu * k * k
    tail += 2 * 2 * (24 * k * k + 2) * (-xk).exp() / (xk - 5)
    val = tot + tail.union(arb(0)) + 1 / (arb(s) - arb(1.5)) - 1 / arb(s)
    return val * PI ** s / arb(s).gamma()

Gq = np.array([[1, .5, .5], [.5, 1, .5], [.5, .5, 1]])
Gi = np.array([[1.5, -.5, -.5], [-.5, 1.5, -.5], [-.5, -.5, 1.5]])
# eigenvalues of Gq: 2, 1/2, 1/2  -> lam = 1/2 ; of Gi: 1/2, 2, 2 -> lamr = 1/2
lam = arb(1) / 2; lamr = arb(1) / 2
Z3 = ewald_unit(Gq, Gi, 3, lam=lam, lamr=lamr)
Z6 = ewald_unit(Gq, Gi, 6, lam=lam, lamr=lamr)
print("E(F,3) =", Z3.str(25, radius=True))
print("E(F,6) =", Z6.str(25, radius=True))
Rf = Z3 * Z3 / Z6
print("E(F,3)^2/E(F,6) =", Rf.str(25, radius=True))
print("free-scale FCC energy -E3^2/(2E6) =", (-Rf / 2).str(25, radius=True))
V = arb(21) / 20
E2120 = Z6 / (2 * V ** 4) - Z3 / V ** 2
print("FCC energy at covolume 21/20 =", E2120.str(25, radius=True))
lo, hi = arb("-5.30745025029370902112"), arb("-5.30745025029370902111")
print("  inside Luo-Wei Thm 4.11 interval (-5.30745025029370902112, -5.30745025029370902111):",
      bool(E2120 > lo) and bool(E2120 < hi))
print("free-scale optimal covolume sqrt(E6/E3) =", (Z6 / Z3).sqrt().str(15, radius=True))

# ---------- Part 2 ----------
def hessian_at(x, K=40):
    b, c, d, e, f = x
    G = np.array([[1, f, e], [f, b, d], [e, d, c]])
    lamG = min(np.linalg.eigvalsh(G))
    r = np.arange(-K, K + 1, dtype=np.int64)
    N = np.array(np.meshgrid(r, r, r, indexing="ij")).reshape(3, -1).T
    N = N[np.any(N != 0, 1)]
    n1, n2, n3 = N.T
    q2 = (2 * (n1 * n1 + b * n2 * n2 + c * n3 * n3 + 2 * d * n2 * n3 + 2 * e * n1 * n3 + 2 * f * n1 * n2))
    q2 = np.round(q2).astype(np.int64)          # 2q is an exact integer for these Gram matrices
    C = np.stack([n2 * n2, n3 * n3, 2 * n2 * n3, 2 * n1 * n3, 2 * n1 * n2], 1)  # dq/dx_a
    u, inv = np.unique(q2, return_inverse=True)
    cnt = np.bincount(inv)
    order = np.argsort(inv, kind="stable"); starts = np.r_[0, np.cumsum(cnt)[:-1]]
    Cs = C[order]
    S1 = np.zeros((len(u), 5), np.int64); S2 = np.zeros((len(u), 5, 5), np.int64)
    for a in range(5):
        S1[:, a] = np.add.reduceat(Cs[:, a], starts)
    for a in range(5):
        for bb in range(a, 5):
            S2[:, a, bb] = S2[:, bb, a] = np.add.reduceat(Cs[:, a] * Cs[:, bb], starts)
    # rigorous lambda_min lower bound: lamG computed numerically; verify G - lamL*I PD exactly below
    lamL = arb(int(np.floor(lamG * 1000)) - 1) / 1000
    M = arb_mat([[arb(G[i, j]) - (lamL if i == j else 0) for j in range(3)] for i in range(3)])
    m1 = M[0, 0]; m2 = M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]; m3 = M.det()
    assert m1 > 0 and m2 > 0 and m3 > 0, "lambda bound failed"
    out = {}
    for s in (3, 6):
        z0 = arb(0); z1 = [arb(0)] * 5; z2 = [[arb(0)] * 5 for _ in range(5)]
        z1 = [arb(0) for _ in range(5)]; z2 = [[arb(0) for _ in range(5)] for _ in range(5)]
        for i, m in enumerate(u):
            qm = arb(int(m)) / 2
            p0 = qm ** (-s); p1 = qm ** (-s - 1); p2 = qm ** (-s - 2)
            z0 += int(cnt[i]) * p0
            for a in range(5):
                z1[a] += int(S1[i, a]) * p1
                for bb in range(a, 5):
                    z2[a][bb] += int(S2[i, a, bb]) * p2
        # tails over |n|_inf = k > K:  |C_a| <= |n|^2 <= q/lam,  q >= lam k^2
        # sum_{k>K} (24k^2+2) k^-2s <= 24 K^(3-2s)/(2s-3) + 2 K^(1-2s)/(2s-1)
        sh = 24 * arb(K) ** (3 - 2 * s) / (2 * s - 3) + 2 * arb(K) ** (1 - 2 * s) / (2 * s - 1)
        t0 = lamL ** (-s) * sh; t1 = lamL ** (-s - 1) * sh; t2 = lamL ** (-s - 2) * sh
        err = lambda t: arb(0, 0) + t.union(-t)
        Z = z0 + t0.union(arb(0))
        dZ = [-s * (z1[a] + err(t1)) for a in range(5)]
        d2Z = [[s * (s + 1) * (z2[min(a, bb)][max(a, bb)] + err(t2)) for bb in range(5)] for a in range(5)]
        out[s] = (Z, dZ, d2Z)
    (A, dA, d2A), (B, dB, d2B) = out[3], out[6]
    R = A * A / B
    g = [2 * A * dA[i] / B - A * A * dB[i] / (B * B) for i in range(5)]
    H = [[2 * dA[i] * dA[j] / B + 2 * A * d2A[i][j] / B
          - 2 * A * (dA[i] * dB[j] + dB[i] * dA[j]) / (B * B)
          - A * A * d2B[i][j] / (B * B) + 2 * A * A * dB[i] * dB[j] / (B ** 3) for j in range(5)] for i in range(5)]
    return R, g, H, lamL

reps = [(1, 1, .5, .5, .5), (1, 1, 0, .5, .5), (1, 1, -.5, 0, .5), (1, 1, -.5, .5, 0), (1, 1, .5, 0, .5), (1, 1, .5, .5, 0)]
for x in reps:
    R, g, H, lamL = hessian_at(x)
    Mneg = arb_mat([[-H[i][j] for j in range(5)] for i in range(5)])
    minors = []
    for k in range(1, 6):
        sub = arb_mat([[Mneg[i, j] for j in range(k)] for i in range(k)])
        minors.append(sub.det())
    nd = all(m > 0 for m in minors)
    print("rep", x, " lambda_min >=", lamL.str(5))
    print("   R =", R.str(15, radius=True))
    print("   gradient encl.:", [gi.str(3, radius=True) for gi in g], " all contain 0:", all(gi.contains(0) for gi in g))
    print("   Hessian diag:", [H[i][i].str(8, radius=True) for i in range(5)])
    print("   leading minors of -H:", [m.str(6, radius=True) for m in minors], " -> negative definite:", nd)
    Hm = np.array([[float(H[i][j].mid()) for j in range(5)] for i in range(5)])
    print("   eigenvalues of midpoint Hessian:", np.round(np.linalg.eigvalsh(Hm), 4))
