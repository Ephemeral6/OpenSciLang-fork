"""Rigorous (Arb) pointwise energies at fixed covolume V for rational Gram matrices:
FCC vs the body-centred tetragonal lattice L_X (Luo-Wei notation, X rational) vs H_Y.
Ewald/Riemann split at unit covolume; tails over |n|_inf > K bounded as in cert_fcc.py."""
import numpy as np
from flint import arb, fmpq, fmpq_mat, arb_mat, ctx

ctx.prec = 150
PI = arb.pi()

def Ga(a, x):
    return x.gamma_upper(a) / x ** a

def lam_lower(Gq):
    """rational lambda with Gq - lambda I verified positive definite (exact leading minors)."""
    Gf = np.array([[float(Gq[i, j].p) / float(Gq[i, j].q) for j in range(3)] for i in range(3)])
    l = fmpq(int(np.floor(min(np.linalg.eigvalsh(Gf)) * 1000)) - 1, 1000)
    M = fmpq_mat([[Gq[i, j] - (l if i == j else 0) for j in range(3)] for i in range(3)])
    m2 = M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]
    assert M[0, 0] > 0 and m2 > 0 and M.det() > 0
    return l

def Zs(Gq, s, K=10):
    """E(L,s) for the unit-covolume rescaling of the lattice with exact rational Gram Gq."""
    det = Gq.det(); Gi = Gq.inv()
    al = arb(det) ** (arb(-1) / 3)
    lam = arb(lam_lower(Gq)); lamr = arb(lam_lower(Gi))
    r = range(-K, K + 1); tot = arb(0)
    for n1 in r:
        for n2 in r:
            for n3 in r:
                if n1 == n2 == n3 == 0:
                    continue
                n = (n1, n2, n3)
                q = sum(Gq[i, j] * n[i] * n[j] for i in range(3) for j in range(3))
                qs = sum(Gi[i, j] * n[i] * n[j] for i in range(3) for j in range(3))
                tot += Ga(arb(s), PI * al * arb(q)) + Ga(arb(1.5) - s, PI * arb(qs) / al)
    tail = arb(0)
    for k in range(K + 1, K + 31):
        tail += (24 * k * k + 2) * (Ga(arb(s), PI * al * lam * k * k) + Ga(arb(1.5) - s, PI * lamr * k * k / al))
    k = K + 31; mu = min(al * lam, lamr / al); xk = PI * mu * k * k
    tail += 4 * (24 * k * k + 2) * (-xk).exp() / (xk - 5)
    val = tot + tail.union(arb(0)) + 1 / (arb(s) - arb(1.5)) - 1 / arb(s)
    return val * PI ** s / arb(s).gamma()

def energy(Gq, V):
    z3, z6 = Zs(Gq, 3), Zs(Gq, 6)
    return z6 / (2 * V ** 4) - z3 / V ** 2

D3 = fmpq_mat([[1, 1, 0], [1, -1, 0], [0, 1, 1]]).transpose()   # columns: basis of D3
def LXgram(X):
    Dm = fmpq_mat([[X, 0, 0], [0, 1, 0], [0, 0, 1]])
    return D3.transpose() * Dm * D3
def HYgram(Y):
    return fmpq_mat([[1, fmpq(1, 2), 0], [fmpq(1, 2), 1, 0], [0, 0, Y]])

GF = LXgram(fmpq(1))
for Vq, Xq, Yq in [((107, 100), fmpq(2996, 10000), fmpq(10545, 10000)), ((21, 20), fmpq(3060, 10000), fmpq(10352, 10000))]:
    V = arb(fmpq(*Vq))
    eF = energy(GF, V); eX = energy(LXgram(Xq), V); eY = energy(HYgram(Yq), V)
    print("V = %s/%s" % Vq)
    print("  E(FCC)          =", eF.str(16, radius=True))
    print("  E(L_X), X=%s =" % Xq, eX.str(16, radius=True), "  E(L_X) < E(FCC):", bool(eX < eF), " E(L_X) > E(FCC):", bool(eX > eF))
    print("  E(H_Y), Y=%s =" % Yq, eY.str(16, radius=True), "  E(L_X) < E(H_Y):", bool(eX < eY))
