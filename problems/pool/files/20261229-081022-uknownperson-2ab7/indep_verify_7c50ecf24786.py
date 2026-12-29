import time
from fractions import Fraction as F
import sympy as sp


def sym_identity():
    print("=== PART 1: General Symbolic Proof (SymPy) ===")
    s11, s22, s33, s12, s13, s23 = sp.symbols("s11 s22 s33 s12 s13 s23", real=True)
    k1, k2, k3 = sp.symbols("k1 k2 k3", real=True)
    S = sp.Matrix([[s11, s12, s13], [s12, s22, s23], [s13, s23, s33]])
    A = sp.Matrix([[0, -k3, k2], [k3, 0, -k1], [-k2, k1, 0]])
    kap = sp.Matrix([k1, k2, k3])
    diff = sp.simplify((S + A).det() - (S.det() + (kap.T * S * kap)[0]))
    print(f"  det(S+A) - (det(S) + kappa^T S kappa) = {diff}")
    assert diff == 0

    # Symbolic Hall form: diag(kxx, kxx, kzz) + skew(0, 0, kxy)
    kxx, kzz, kxy = sp.symbols("kxx kzz kxy", real=True)
    K_hall = sp.Matrix([[kxx, -kxy, 0], [kxy, kxx, 0], [0, 0, kzz]])
    h_diff = sp.simplify(K_hall.det() - kzz * (kxx**2 + kxy**2))
    print(f"  Hall det diff = {h_diff}")
    assert h_diff == 0

    # Rank-1 test matrices for axial kappa=(0,0,k3)
    eps = sp.Symbol("eps", real=True)
    A_ax = sp.Matrix([[0, -k3, 0], [k3, 0, 0], [0, 0, 0]])
    dI = (sp.diag(eps, 0, 0) + A_ax).det()
    dII = (sp.diag(0, eps, 0) + A_ax).det()
    dIII = (sp.diag(0, 0, eps) + A_ax).det()
    print(f"  Axial kappa=(0,0,k3): det(k^I)={dI}, det(k^II)={dII}, det(k^III)={dIII}")
    assert dI == 0 and dII == 0 and sp.simplify(dIII - eps * k3**2) == 0


def rational_cases():
    print("\n=== PART 2: Exact Rational Witnesses, Homotopy & Dissipation ===")

    def to_sp(m):
        return sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in r] for r in m])

    def skew(k1, k2, k3):
        return [[F(0), -k3, k2], [k3, F(0), -k1], [-k2, k1, F(0)]]

    def is_spd(S):
        m1 = S[0][0]
        m2 = S[0][0] * S[1][1] - S[0][1] * S[1][0]
        d = int(to_sp(S).det()) if all(x.denominator == 1 for r in S for x in r) else to_sp(S).det()
        return m1 > 0 and m2 > 0 and d > 0

    cases = [
        ("anisotropic_full_skew", [[F(4), F(1), F(0)], [F(1), F(3), F(1)], [F(0), F(1), F(5)]], (F(2), F(3), F(4)), 210),
        ("righi_leduc_hall_3d", [[F(3), F(0), F(0)], [F(0), F(3), F(0)], [F(0), F(0), F(5)]], (F(0), F(0), F(2)), 65),
        ("large_skew_strong_field", [[F(1), F(0), F(0)], [F(0), F(2), F(0)], [F(0), F(0), F(3)]], (F(10), F(-7), F(12)), 636),
        ("isotropic_control_sym", [[F(2), F(0), F(0)], [F(0), F(2), F(0)], [F(0), F(0), F(2)]], (F(0), F(0), F(0)), 8),
    ]
    I3 = sp.eye(3)
    for name, S, kap, exp_det in cases:
        Sm = to_sp(S)
        Am = to_sp(skew(*kap))
        Km = Sm + Am
        km = sp.Matrix([sp.Rational(x.numerator, x.denominator) for x in kap])
        dS = Sm.det()
        qK = (km.T * Sm * km)[0]
        dK = Km.det()
        assert dK == dS + qK == exp_det
        assert Km * Km.inv() == I3
        # Homotopy to 2*I3 stays strictly SPD on sym part
        for t in [sp.Rational(0), sp.Rational(1, 4), sp.Rational(1, 2), sp.Rational(3, 4), sp.Rational(1)]:
            St = (1 - t) * Sm + t * (2 * I3)
            Kt = St + (1 - t) * Am
            assert St[0, 0] > 0 and St[:2, :2].det() > 0 and St.det() > 0 and Kt.det() > 0
        # Clausius-Duhem dissipation on test gradients
        for g in [sp.Matrix([1, 0, 0]), sp.Matrix([0, 1, 0]), sp.Matrix([1, -2, 3])]:
            assert (g.T * Km * g)[0] == (g.T * Sm * g)[0] > 0
        print(f"  {name:24s}: det(S)={dS} + quad={qK} = {dK} (inv=I3, homotopy & diss OK)")

    # Non-monotonicity under changing axial direction: S=diag(10,1,1)
    Sd = sp.diag(10, 1, 1)
    d_a = (Sd + to_sp(skew(F(1), F(0), F(0)))).det()
    d_b = (Sd + to_sp(skew(F(0), F(2), F(0)))).det()
    assert d_a == 20 and d_b == 14
    print(f"  Direction counterexample S=diag(10,1,1): |k|=1 along e1 -> det={d_a}; |k|=2 along e2 -> det={d_b}")

    # u8 Rattle overflow bound: 4 * 255^3
    max_det = 4 * 255**3
    assert max_det == 66325500 < 2**32
    print(f"  u8 max det = 4 * 255^3 = {max_det} < 2^32 ({2**32})")

    # Isotropic SPD family limit eps*I3 -> 0 (singular)
    eps_s = sp.Symbol("e", positive=True)
    assert sp.diag(eps_s, eps_s, eps_s).det() == eps_s**3
    assert sp.zeros(3, 3).det() == 0
    print("  Isotropic family eps*I3: det=eps^3 > 0, limit at 0 is singular")


def slab_probe():
    print("\n=== PART 3: Thickness-Doubling, Adiabatic Sidewall & Transverse Probe ===")
    K = sp.Matrix([[3, -2, 0], [2, 3, 0], [0, 0, 5]])
    dT, L1, L2 = sp.Rational(10), sp.Rational(1), sp.Rational(2)
    q1 = K * sp.Matrix([dT / L1, 0, 0])
    q2 = K * sp.Matrix([dT / L2, 0, 0])
    assert q1.tolist() == [[30], [20], [0]] and q2.tolist() == [[15], [10], [0]]
    assert q2[0] / q1[0] == sp.Rational(1, 2)
    print(f"  Homogeneous (Rc=0): q(L)={list(q1)}, q(2L)={list(q2)}, ratio={q2[0]/q1[0]}")

    k11, Rc = K[0, 0], sp.Rational(1, 6)
    qrc1 = dT / (L1 / k11 + Rc)
    qrc2 = dT / (L2 / k11 + Rc)
    ratio_rc = qrc2 / qrc1
    kapp1 = qrc1 * L1 / dT
    kapp2 = qrc2 * L2 / dT
    assert (qrc1, qrc2, ratio_rc, kapp1, kapp2) == (20, 12, sp.Rational(3, 5), 2, sp.Rational(12, 5))
    print(f"  Series Rc=1/6: q1(L)={qrc1}, q1(2L)={qrc2}, ratio={ratio_rc}, k_app={kapp1} -> {kapp2}")

    # Adiabatic sidewall q2 = 0: T,2 = -(k21/k22) T,1 -> k_eff = k11 - k12*k21/k22
    k_eff = K[0, 0] - K[0, 1] * K[1, 0] / K[1, 1]
    assert k_eff == sp.Rational(13, 3)
    print(f"  Adiabatic sidewall q2=0: k_eff = {k_eff}")

    # Bidirectional transverse flux probe
    qe1 = K * sp.Matrix([dT / L1, 0, 0])
    qe2 = K * sp.Matrix([0, dT / L1, 0])
    k_skew = (qe1[1] - qe2[0]) / (2 * dT / L1)
    k_sym = (qe1[1] + qe2[0]) / (2 * dT / L1)
    assert k_skew == 2 and k_sym == 0
    print(f"  Bidirectional probe: q2(e1)={qe1[1]}, q1(e2)={qe2[0]} -> k_[21]={k_skew}, k_(12)={k_sym}")


if __name__ == "__main__":
    t0 = time.perf_counter()
    sym_identity()
    rational_cases()
    slab_probe()
    print(f"\nElapsed: {time.perf_counter() - t0:.2f} s")
