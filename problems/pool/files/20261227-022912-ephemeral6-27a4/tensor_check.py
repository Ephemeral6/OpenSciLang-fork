"""Independent re-check of legacy-7c50ecf24786 (Hadjesfandiari, Symmetry 2025, 17, 1744).

Written from scratch; does not import or run the original record's script.
Symbolic parts use sympy; numeric parts use exact rationals.
"""
import itertools
import sympy as sp
from sympy import Matrix, Rational as Q, symbols, eye, zeros

# ------------------------------------------------------------ 1. general identity (symbolic, 9 free parameters)
s11, s22, s33, s12, s13, s23, k1, k2, k3 = symbols("s11 s22 s33 s12 s13 s23 k1 k2 k3", real=True)
S = Matrix([[s11, s12, s13], [s12, s22, s23], [s13, s23, s33]])


def skew(a, b, c):
    """Paper Eq. (15): kappa1 = k[32], kappa2 = k[13], kappa3 = k[21]."""
    return Matrix([[0, -c, b], [c, 0, -a], [-b, a, 0]])


A = skew(k1, k2, k3)
kap = Matrix([k1, k2, k3])
lhs = (S + A).det()
rhs = S.det() + (kap.T * S * kap)[0]
assert sp.expand(lhs - rhs) == 0
print("1. det(S+A) - det(S) - kappa^T S kappa expands to 0 for general symbolic S, kappa: OK")
# A v = kappa x v
v = Matrix(symbols("v1 v2 v3"))
assert sp.expand(A * v - kap.cross(v)) == zeros(3, 1)
# N1: wrong sign
wrong = S.det() - (kap.T * S * kap)[0]
assert sp.expand(lhs - wrong) != 0

# ------------------------------------------------------------ 2. paper Eqs. (18)-(19)
eps = symbols("epsilon", real=True)
dets = []
for i in range(3):
    Se = zeros(3, 3)
    Se[i, i] = eps
    dets.append(sp.factor((Se + A).det()))
print("2. det k^{eps I,II,III} =", dets)
assert dets == [eps * k1**2, eps * k2**2, eps * k3**2]

# ------------------------------------------------------------ 3. D_pos membership and examples
def is_pd(M):
    """Sylvester criterion on the symmetric part; exact."""
    Ms = (M + M.T) / 2
    return all(Ms[:j, :j].det() > 0 for j in (1, 2, 3))


examples = {
    "hall_witness": (Matrix.diag(3, 3, 5), (0, 0, 2)),
    "full_aniso": (Matrix([[4, 1, 0], [1, 3, 1], [0, 1, 5]]), (2, 3, 4)),
    "strong_skew": (Matrix.diag(1, 2, 3), (10, -7, 12)),
    "huge_skew": (Matrix.diag(1, 1, 1), (0, 0, 1000)),
    "isotropic": (2 * eye(3), (0, 0, 0)),
}
for name, (Sx, kx) in examples.items():
    K = Sx + skew(*kx)
    kv = Matrix(kx)
    d = K.det()
    assert d == Sx.det() + (kv.T * Sx * kv)[0]
    assert is_pd(K) and d > 0
    assert K * K.inv() == eye(3)
    # dissipation g^T K g = g^T S g for every g (symbolic)
    g = Matrix(symbols("g1 g2 g3"))
    assert sp.expand((g.T * K * g)[0] - (g.T * Sx * g)[0]) == 0
    # straight path to 2I stays in D_pos (convexity, sampled exactly)
    for t in [Q(j, 8) for j in range(9)]:
        assert is_pd((1 - t) * K + t * 2 * eye(3))
    print(f"3. {name:13s} det(S)={Sx.det()}, kappa^T S kappa={(kv.T*Sx*kv)[0]}, det(K)={d}, in D_pos")
K_hall = Matrix([[3, -2, 0], [2, 3, 0], [0, 0, 5]])
assert K_hall == examples["hall_witness"][0] + skew(0, 0, 2) and K_hall.det() == 65
print("   Hall witness inverse:", K_hall.inv().tolist())

# For kappa = (0,0,2): k^{eps I}, k^{eps II} singular for all eps; III gives 4 eps; none is in D_pos
for e in (Q(1), Q(-1), Q(1, 100), Q(7, 3)):
    mats = []
    for i in range(3):
        Se = zeros(3, 3)
        Se[i, i] = e
        mats.append(Se + skew(0, 0, 2))
    assert [m.det() for m in mats] == [0, 0, 4 * e]
    assert not any(is_pd(m) for m in mats)
print("   kappa=(0,0,2): det(k^I)=det(k^II)=0, det(k^III)=4*eps; no k^{eps} lies in D_pos")
# Generic kappa all nonzero: k^{eps} still never in D_pos (symmetric part has two zero eigenvalues)
for e in (Q(1), Q(-1), Q(1, 1000)):
    for i in range(3):
        Se = zeros(3, 3)
        Se[i, i] = e
        assert not is_pd(Se + skew(1, 2, 3))

# N2: det > 0 but symmetric part indefinite -> excluded
K_bad = Matrix.diag(1, -1, -1)
assert K_bad.det() == 1 and not is_pd(K_bad)
gneg = Matrix([0, 1, 0])
assert (gneg.T * K_bad * gneg)[0] < 0
print("N2. diag(1,-1,-1): det = 1 > 0 but not in D_pos; dissipation along e2 =", (gneg.T * K_bad * gneg)[0])

# Inertia: symmetric invertible 3x3 matrices with det > 0 split into inertia (3,0) and (1,2);
# a symmetric path from diag(1,-1,-1) to I must pass through a singular matrix (sampled linear path).
tt = symbols("t", real=True)
path = (1 - tt) * K_bad + tt * eye(3)
roots = sp.solve(path.det(), tt)
print("   linear symmetric path diag(1,-1,-1) -> I is singular at t =", roots)
assert any(0 < r < 1 for r in roots)
# but the union of PD and ND cones avoids det = 0 and contains positive isotropic points:
assert (-eye(3)).det() == -1  # ND cone point, det < 0, still invertible

# ------------------------------------------------------------ 4. slab probe
dT = Q(10)
q = lambda K, grad: -K * grad
for L in (Q(1), Q(2)):
    qq = q(K_hall, Matrix([-dT / L, 0, 0]))
    print(f"4. R_c=0, L={L}: q = {list(qq)}")
q1 = q(K_hall, Matrix([-dT, 0, 0]))
q2 = q(K_hall, Matrix([-dT / 2, 0, 0]))
assert list(q1) == [30, 20, 0] and list(q2) == [15, 10, 0] and q2[0] / q1[0] == Q(1, 2)
Rc = Q(1, 6)
k11 = K_hall[0, 0]
qa = dT / (Q(1) / k11 + Rc)
qb = dT / (Q(2) / k11 + Rc)
assert (qa, qb, qb / qa) == (20, 12, Q(3, 5))
assert (qa * 1 / dT, qb * 2 / dT) == (2, Q(12, 5))
print(f"   R_c=1/6: q1(L=1)={qa}, q1(L=2)={qb}, ratio={qb/qa}, k_app={qa/dT} -> {qb*2/dT}")
# adiabatic side walls: q2 = 0 -> T,2 = -(k21/k22) T,1
keff = K_hall[0, 0] - K_hall[0, 1] * K_hall[1, 0] / K_hall[1, 1]
assert keff == Q(13, 3)
print("   adiabatic side walls: effective k =", keff)
# bidirectional transverse probe
qe1 = q(K_hall, Matrix([-dT, 0, 0]))
qe2 = q(K_hall, Matrix([0, -dT, 0]))
assert ((qe1[1] - qe2[0]) / (2 * dT), (qe1[1] + qe2[0]) / (2 * dT)) == (2, 0)
print("   transverse probe: q2(e1) =", qe1[1], ", q1(e2) =", qe2[0], "-> kappa3 = 2, k(12) = 0")
# N3: field reversal (transpose) leaves normal flux unchanged, flips transverse flux
qr = q(K_hall.T, Matrix([-dT, 0, 0]))
assert qr[0] == q1[0] and qr[1] == -q1[1]
print("N3. field reversal: q1 unchanged (", qr[0], "), q2 flips to", qr[1])

# ------------------------------------------------------------ 5. N4: even dimension
c = symbols("c", real=True)
A2 = Matrix([[0, -c], [c, 0]])
s1, s2, s3 = symbols("a b d", real=True)
S2 = Matrix([[s1, s3], [s3, s2]])
assert sp.expand((S2 + A2).det() - S2.det() - c**2) == 0 and A2.det() == c**2
print("N4. 2D: det(A)=c^2 (nonsingular for c != 0); det(S+A) = det S + c^2")
# odd dims: random integer skew matrices are singular in 3 and 5 dims
for n in (3, 5):
    M = Matrix(n, n, lambda i, j: (i * 7 + j * 3) % 5 - 2)
    Ks = M - M.T
    assert Ks.det() == 0
print("ALL CHECKS PASSED")
