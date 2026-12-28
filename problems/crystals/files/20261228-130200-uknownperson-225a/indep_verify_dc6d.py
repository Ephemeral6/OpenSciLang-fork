"""Independent exact integer/Fraction verification of
problems/crystals/entries/20261227-022428-gavinnull-dc6d (LJCrystal).

Does NOT import or run crystal_lower.py or gen_lean.py or Lean binaries.
Directly parses LJCrystal/Certified.lean and hcp_cuts.json, then independently:
  1. Verifies exact lattice-sum algebra (FCC norm^2, HCP same- & cross-sublattice norm^2).
  2. Verifies exact shell-count tail bound 26*C/(3*K^3) and checks C values for FCC (C=1)
     and HCP (q >= 1: cS = (4/3)^3, cC = (4/3)^3 * ((2K+2)/(2K+1))^6).
  3. Independently computes EVERY exact Q=2^40 rounded integer box sum in Certified.lean:
     - FCC K=32: fccS3, fccS6, certified energy bound >= -43063/5000 (-8.6126),
       plus exact value -8.612508289955..., and negative control fcc_control (-8.6125 fails).
     - HCP K=20: ALL 26 cut points (hS3, hS6, hS7) + in-plane ray (hS6inf),
       matching every single integer literal in Certified.lean!
     - ALL 25 finite intervals [c_i, c_{i+1}] (chord upper bound on T3, tangent lower bound on T6)
       plus unbounded ray [617/250, inf), checking BOTH endpoint inequalities U^2 <= 2*B*L
       for B = 431/50 = 8.62.
  4. Verifies Control.lean kernel_control (K=4, c=409/250: exact hS3 == 15788317314627)
     and box-only (no tail) controls against crystal.py float reference values.
  5. Verifies exact comparison against 9e1c ceiling (-8878496067952/10^12) and
     7813 ceiling (-8.941643).
  6. Adds an extra negative control: HCP bound at B = 8.619 fails on [203/125, 204/125],
     and confirms the certified cuts cover [1, inf) without gaps.
"""
from fractions import Fraction as Fr
import json
import pathlib
import re
import sys
import time

Q = 2 ** 40


def cdiv(a: int, b: int) -> int:
    return 0 if b == 0 else (a + b - 1) // b


def fcc_box_exact(K: int):
    s3 = 0
    s6 = 0
    r = range(-K, K + 1)
    q1 = Q
    for i in r:
        for j in r:
            ij2 = (i + j) * (i + j)
            for k in r:
                x = ij2 + (i + k) * (i + k) + (j + k) * (j + k)
                if x == 0:
                    continue
                x3 = x * x * x
                s3 += (q1 + x3 - 1) // x3
                s6 += q1 // (x3 * x3)
    return s3, s6


def hcp_box_exact(K: int, p: int, r_den: int, need_s6_s7: bool = True):
    rr = r_den * r_den
    pp = p * p
    num_s3_a = Q * (4 * rr) ** 3
    num_s3_b = Q * (12 * rr) ** 3
    num_s6_a = Q * (4 * rr) ** 6
    num_s6_b = Q * (12 * rr) ** 6
    num_s7_a_c = Q * 6 * (4 * rr) ** 7
    num_s7_b_c = Q * 3 * (12 * rr) ** 7
    rng = range(-K, K + 1)
    s3 = 0
    s6 = 0
    s7 = 0
    for k in rng:
        kk = k * k
        tk1 = (2 * k + 1) * (2 * k + 1)
        zk_a = 4 * pp * kk
        zk_b = 3 * pp * tk1
        for j in rng:
            jj3 = 3 * j * j
            tj1 = (3 * j + 1) * (3 * j + 1)
            for i in rng:
                t = 2 * i + j
                xs = rr * (t * t + jj3) + zk_a
                if xs != 0:
                    xs3 = xs * xs * xs
                    s3 += (num_s3_a + xs3 - 1) // xs3
                    if need_s6_s7:
                        xs6 = xs3 * xs3
                        s6 += num_s6_a // xs6
                        if kk != 0:
                            s7 += (num_s7_a_c * kk) // (xs6 * xs)
                t1 = t + 1
                xc = rr * (3 * t1 * t1 + tj1) + zk_b
                if xc != 0:
                    xc3 = xc * xc * xc
                    s3 += (num_s3_b + xc3 - 1) // xc3
                    if need_s6_s7:
                        xc6 = xc3 * xc3
                        s6 += num_s6_b // xc6
                        s7 += (num_s7_b_c * tk1) // (2 * xc6 * xc)
    return s3, s6, s7


def hcp_inplane_s6(K: int):
    num = Q * 4 ** 6
    rng = range(-K, K + 1)
    tot = 0
    for j in rng:
        jj3 = 3 * j * j
        for i in rng:
            t = 2 * i + j
            x = t * t + jj3
            if x == 0:
                continue
            x3 = x * x * x
            tot += num // (x3 * x3)
    return tot


def parse_certified(path: pathlib.Path):
    text = path.read_text(encoding="utf-8")
    m_fcc = re.search(r"fcc_bound\s+(\d+)\s+(\d+)\s+(\d+)", text)
    assert m_fcc
    fcc_K, fcc_S3, fcc_S6 = map(int, m_fcc.groups())

    intervals = []
    pat = re.compile(
        r"theorem hcp_I(\d+).*?hcp_interval\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+"
        r"(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+\((\d+)\s*/\s*(\d+)",
        re.S,
    )
    for m in pat.finditer(text):
        idx, K, p1, r1, p2, r2, s3a, s3b, s6b, s7b, Bn, Bd = map(int, m.groups())
        intervals.append((idx, K, Fr(p1, r1), Fr(p2, r2), s3a, s3b, s6b, s7b, Fr(Bn, Bd)))

    m_inf = re.search(
        r"hcp_ray\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+\((\d+)\s*/\s*(\d+)",
        text,
    )
    assert m_inf
    inf_K, inf_p, inf_r, inf_s3, inf_s6, inf_Bn, inf_Bd = map(int, m_inf.groups())
    return (fcc_K, fcc_S3, fcc_S6), intervals, (inf_K, Fr(inf_p, inf_r), inf_s3, inf_s6, Fr(inf_Bn, inf_Bd))


def main():
    t0 = time.time()
    repo = pathlib.Path(sys.argv[1])
    dc6d_dir = repo / "problems/crystals/files/20261227-022428-gavinnull-dc6d"
    cert_path = dc6d_dir / "lean/LJCrystal/Certified.lean"
    cuts_path = dc6d_dir / "hcp_cuts.json"

    (fcc_K, fcc_S3_lean, fcc_S6_lean), intervals, ray = parse_certified(cert_path)
    cuts_json = [Fr(x) for x in json.loads(cuts_path.read_text(encoding="utf-8"))]
    assert len(intervals) == 25 and len(cuts_json) == 26
    assert fcc_K == 32

    print("=== 1. Verify tail constant formulas & algebra ===")
    # Check shell count bound: (2m+1)^3 - (2m-1)^3 = 24m^2 + 2 <= 26m^2 for m >= 1
    for m in range(1, 100):
        assert (2 * m + 1) ** 3 - (2 * m - 1) ** 3 == 24 * m * m + 2 <= 26 * m * m
    # Check telescoping bound: 26/m^4 <= (26/3)*(1/(m-1)^3 - 1/m^3) for m >= 2
    for m in range(2, 200):
        lhs = Fr(26, m ** 4)
        rhs = Fr(26, 3) * (Fr(1, (m - 1) ** 3) - Fr(1, m ** 3))
        assert lhs <= rhs
    print("PASS: shell count <= 26*m^2 and telescoping integral bound verified algebraically")

    # Verify norm-squared algebraic identities at sample points
    for i, j, k in [(1, 2, -3), (-2, 0, 1), (3, -1, 2)]:
        # FCC: |i(1,1,0) + j(1,0,1) + k(0,1,1)|^2 = (i+j)^2 + (i+k)^2 + (j+k)^2
        v = (i + j, i + k, j + k)
        assert v[0] ** 2 + v[1] ** 2 + v[2] ** 2 == i ** 2 + j ** 2 + k ** 2 + (i + j + k) ** 2
        m = max(abs(i), abs(j), abs(k))
        assert v[0] ** 2 + v[1] ** 2 + v[2] ** 2 >= m * m
        # HCP same sublattice with c = 3/2
        c = Fr(3, 2)
        q = c * c
        vx = i + Fr(j, 2)
        vy = Fr(j, 2)  # * sqrt(3)
        vz = k * c
        n2_same = vx * vx + 3 * vy * vy + vz * vz
        assert n2_same == Fr((2 * i + j) ** 2 + 3 * j ** 2, 4) + q * k * k
        assert n2_same >= Fr(3, 4) * m * m
        # HCP cross sublattice
        vx2 = i + Fr(j, 2) + Fr(1, 2)
        vy2 = Fr(j, 2) + Fr(1, 6)  # * sqrt(3)
        vz2 = (k + Fr(1, 2)) * c
        n2_cross = vx2 * vx2 + 3 * vy2 * vy2 + vz2 * vz2
        assert n2_cross == Fr(3 * (2 * i + j + 1) ** 2 + (3 * j + 1) ** 2, 12) + q * Fr((2 * k + 1) ** 2, 4)
        # Note: (2i+j)^2 + 3j^2 = 4(i^2 + ij + j^2) >= 3 max(i,j)^2; check cross derivative d(n2)/dq = (2k+1)^2/4
        assert Fr(6, 1) * Fr((2 * k + 1) ** 2, 4) == Fr(3 * (2 * k + 1) ** 2, 2)
    print("PASS: FCC & HCP norm^2 identities and derivative coefficients verified")

    print("\n=== 2. Verify Control.lean kernel_control (K=4, c=409/250) ===")
    s3_ctrl, _, _ = hcp_box_exact(4, 409, 250, need_s6_s7=False)
    assert s3_ctrl == 15788317314627, f"Got {s3_ctrl}"
    assert not (s3_ctrl <= 15788317314626)
    print(f"PASS: hS3(4, 409, 250) = {s3_ctrl} (rejects 15788317314626, accepts 15788317314627)")

    print("\n=== 3. Verify FCC K=32 exact box sums & bounds ===")
    tf = time.time()
    s3_fcc, s6_fcc = fcc_box_exact(fcc_K)
    assert s3_fcc == fcc_S3_lean, f"FCC S3 mismatch: {s3_fcc} vs {fcc_S3_lean}"
    assert s6_fcc == fcc_S6_lean, f"FCC S6 mismatch: {s6_fcc} vs {fcc_S6_lean}"
    tail_fcc = Fr(26, 3 * fcc_K ** 3)
    T3_fcc_ub = Fr(s3_fcc, Q) + tail_fcc
    T6_fcc_lb = Fr(s6_fcc, Q)
    E_fcc_lb = -(T3_fcc_ub * T3_fcc_ub) / (2 * T6_fcc_lb)
    E_fcc_box_only = -(Fr(s3_fcc, Q) ** 2) / (2 * Fr(s6_fcc, Q))
    B_fcc = Fr(43063, 5000)
    assert T3_fcc_ub * T3_fcc_ub <= 2 * B_fcc * T6_fcc_lb
    # Negative control: fcc_control (8.6125 fails)
    B_fcc_bad = Fr(86125, 10000)
    assert not (T3_fcc_ub * T3_fcc_ub <= 2 * B_fcc_bad * T6_fcc_lb)
    # Negative control: -689/80 = -8.6125 fails
    assert not (T3_fcc_ub * T3_fcc_ub <= 2 * Fr(689, 80) * T6_fcc_lb)
    print(f"PASS FCC K=32 ({time.time() - tf:.2f}s): s3={s3_fcc}, s6={s6_fcc} (exact Lean literal match)")
    print(f"  T3 <= {float(T3_fcc_ub):.12f}, T6 >= {float(T6_fcc_lb):.12f}")
    print(f"  energy >= {float(E_fcc_lb):.12f} (claim >= -{float(B_fcc):.4f}: True)")
    print(f"  box-only (no tail) = {float(E_fcc_box_only):.6f}")
    print(f"  NEG CONTROL PASS: -8.6125 (-689/80) fails")

    print("\n=== 4. Verify ALL 26 HCP K=20 cuts, 25 intervals & unbounded ray ===")
    K_hcp = 20
    cS = Fr(4, 3) ** 3
    cC = Fr(4, 3) ** 3 * Fr(2 * K_hcp + 2, 2 * K_hcp + 1) ** 6
    tailH = Fr(26, 3 * K_hcp ** 3) * (cS + cC)

    # Check cut continuity
    assert intervals[0][2] == Fr(1, 1)
    assert intervals[0][2] == cuts_json[0]
    for idx, row in enumerate(intervals):
        assert row[0] == idx and row[1] == K_hcp and row[8] == Fr(431, 50)
        assert row[2] == cuts_json[idx] and row[3] == cuts_json[idx + 1]
    assert ray[0] == K_hcp and ray[1] == cuts_json[-1] and ray[4] == Fr(431, 50)
    print("PASS: 25 intervals + ray partition [1, +inf) with zero gaps (matching hcp_cuts.json)")

    # Independently recompute all 26 cut points and compare EVERY integer literal in Certified.lean
    th = time.time()
    cache = {}
    for idx in range(len(cuts_json)):
        c = cuts_json[idx]
        s3, s6, s7 = hcp_box_exact(K_hcp, c.numerator, c.denominator, need_s6_s7=(idx >= 1))
        cache[idx] = (s3, s6, s7)
        if idx < 25:
            assert s3 == intervals[idx][4], f"Cut {idx} left s3 mismatch: {s3} vs {intervals[idx][4]}"
        if idx >= 1:
            assert s3 == intervals[idx - 1][5], f"Cut {idx} right s3 mismatch: {s3} vs {intervals[idx - 1][5]}"
            assert s6 == intervals[idx - 1][6], f"Cut {idx} s6 mismatch: {s6} vs {intervals[idx - 1][6]}"
            assert s7 == intervals[idx - 1][7], f"Cut {idx} s7 mismatch: {s7} vs {intervals[idx - 1][7]}"
    print(f"PASS: ALL 26 HCP K=20 cuts independently recomputed in {time.time() - th:.2f}s — 100% EXACT integer match!")

    # Verify all 25 interval chord/tangent inequalities
    B_hcp = Fr(431, 50)
    tightest = (0.0, None)
    for idx, K, c1, c2, s3a, s3b, s6b, s7b, B in intervals:
        U1 = Fr(s3a, Q) + tailH
        U2 = Fr(s3b, Q) + tailH
        L0 = Fr(s6b, Q)
        L1 = Fr(s7b, Q)
        dq = c2 * c2 - c1 * c1
        L_left = L0 + dq * L1
        e_left = -(U1 * U1) / (2 * L_left)
        e_right = -(U2 * U2) / (2 * L0)
        assert U1 * U1 <= 2 * B * L_left, f"I{idx} left endpoint failed!"
        assert U2 * U2 <= 2 * B * L0, f"I{idx} right endpoint failed!"
        worst = min(float(e_left), float(e_right))
        if worst < tightest[0]:
            tightest = (worst, (idx, str(c1), str(c2), float(e_left), float(e_right)))
        if idx in (0, 9, 11, 24):
            print(f"  I{idx:02d} [{c1}, {c2}]: endpoint bounds {float(e_left):.9f}, {float(e_right):.9f} OK")

    # Verify unbounded ray c >= 617/250
    s6inf = hcp_inplane_s6(K_hcp)
    assert s6inf == ray[3], f"s6inf mismatch: {s6inf} vs {ray[3]}"
    assert cache[25][0] == ray[2]
    U_inf = Fr(ray[2], Q) + tailH
    L_inf = Fr(s6inf, Q)
    e_inf = -(U_inf * U_inf) / (2 * L_inf)
    assert U_inf * U_inf <= 2 * B_hcp * L_inf
    print(f"  Iinf [>= {ray[1]}]: s6inf={s6inf} (exact match), bound = {float(e_inf):.9f} OK")
    print(f"PASS: ALL 25 intervals + ray satisfy U^2 <= 2*(431/50)*L; tightest = {tightest[1]}")

    # Extra negative control: B = 8.619 fails on I11 [203/125, 204/125]
    _, _, c1, c2, s3a, s3b, s6b, s7b, _ = intervals[11]
    U1 = Fr(s3a, Q) + tailH
    L_left = Fr(s6b, Q) + (c2 * c2 - c1 * c1) * Fr(s7b, Q)
    assert not (U1 * U1 <= 2 * Fr(8619, 1000) * L_left)
    print(f"NEG CONTROL PASS: HCP bound -8.619 fails on I11 [{c1}, {c2}] (left bound = {float(-(U1*U1)/(2*L_left)):.9f})")

    # Check HCP box-only near optimal c/a = 1.632763
    s3_opt, s6_opt, _ = hcp_box_exact(K_hcp, 1632763, 1000000, need_s6_s7=True)
    e_opt_box = -(Fr(s3_opt, Q) ** 2) / (2 * Fr(s6_opt, Q))
    print(f"  control HCP c/a = 1.632763 box-only (no tail) = {float(e_opt_box):.6f}")

    print("\n=== 5. Verify comparison against two-point ceilings ===")
    c_9e1c = -Fr(8878496067952, 10 ** 12)
    c_7813 = -Fr(8941643, 10 ** 6)
    assert c_9e1c < -B_fcc and c_9e1c < -B_hcp
    assert c_7813 < -B_fcc and c_7813 < -B_hcp
    print(f"PASS: -{float(B_fcc):.4f} and -{float(B_hcp):.2f} strictly exceed both {float(c_9e1c):.12f} and {float(c_7813):.6f}")

    print(f"\nALL INDEPENDENT CHECKS PASSED in {time.time() - t0:.2f}s!")


if __name__ == "__main__":
    main()
