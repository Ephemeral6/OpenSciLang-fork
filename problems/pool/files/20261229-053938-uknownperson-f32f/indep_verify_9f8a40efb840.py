#!/usr/bin/env python3
"""Independent verification of legacy-9f8a40efb840 (coulomb-source & kernel/coulomb).

Checks exact rational arithmetic (fractions.Fraction) for Coulomb (1785, pp. 570-576),
symbolic Taylor expansion of chord/cosine lever arm (SymPy), charge leakage,
zero-point & coupled +0.5 deg shifts, grain/wire calibrations, micrometer-only
false-positive trap, asymmetric tolerance cube [1..10]^4 vs [1..11]^4, and fetches
the 4 pinned kernel/coulomb files from Ephemeral6/OpenSciLang@dea53ea7 for read-only
SHA-256 & static contract inspection (never executing upstream code or Rattle build).
"""
from __future__ import annotations

import hashlib
import math
import urllib.request
from fractions import Fraction as F

import sympy as sp

BASE = "https://raw.githubusercontent.com/Ephemeral6/OpenSciLang/dea53ea70f3f1f57a81ec39327fe5f5a7d858c6b/kernel/coulomb/"
UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}


def within_tol(t1: int, d1: int, t2: int, d2: int, td: int = 20) -> bool:
    if t1 <= 0 or d1 <= 0 or t2 <= 0 or d2 <= 0:
        return False
    a, b = t1 * d1 * d1, t2 * d2 * d2
    return (td - 1) * a <= td * b <= (td + 1) * a


def g_geom(deg: float) -> float:
    th = math.radians(deg)
    return 4.0 * math.sin(th / 2.0) ** 2 / (th * th * math.cos(th / 2.0))


def main() -> None:
    print("=== 1. THREE-TRIAL EXACT RATIONALS & MICROMETER TRAP ===")
    m1, d1 = F(0), F(36)
    m2, d2 = F(126), F(18)
    m3, d3 = F(567), F(17, 2)
    t1, t2, t3 = m1 + d1, m2 + d2, m3 + d3
    p1, p2, p3 = t1 * d1**2, t2 * d2**2, t3 * d3**2
    assert t1 == 36 and t2 == 144 and t3 == F(1151, 2)
    assert p1 == p2 == 46656 and p3 == F(332639, 8)
    r3 = p3 / p1
    def3 = 1 - r3
    p3_576 = F(576) * d3**2
    def576 = 1 - p3_576 / p1
    print(f"p1=p2={p1}, p3_raw={p3}, ratio={r3} ({float(r3):.6f}), def={def3} ({float(def3)*100:.4f}%)")
    print(f"pred_t3={p1/d3**2} ({float(p1/d3**2):.4f} deg), round576 diff={(576-t3)/t3} ({float((576-t3)/t3)*100:.4f}%), def576={def576} ({float(def576)*100:.4f}%), d_def={def3-def576}")

    p2_m, p3_m = m2 * d2**2, m3 * d3**2
    print(f"mic: p2={p2_m}, p3={p3_m}, ratio={p3_m/p2_m} ({float(p3_m/p2_m):.6f})")
    n23_m = math.log(float(m3 / m2)) / math.log(float(d2 / d3))
    n23_t = math.log(float(t3 / t2)) / math.log(float(d2 / d3))
    print(f"n23_mic={n23_m:.6f}, n23_tot={n23_t:.6f}")
    assert within_tol(252, 36, 1134, 17) is True
    assert within_tol(288, 36, 1151, 17) is False
    print("kernel trap: mic (252,36,1134,17)->True, tot (288,36,1151,17)->False [PASS]")

    print("\n=== 2. CALIBRATIONS, GEOMETRY TAYLOR, LEAKAGE & SHIFTS ===")
    f1 = F(1, 340) / 360
    print(f"f36={f1*36}, f5={f1*5} (vs 1/24000 err={(f1*5-F(1,24000))/F(1,24000)}), f3={f1*3}, f2={f1*2}, wire_mass={F(28,12)*F(1,16)}")
    print(f"d_ratio [14^0.25, 15^0.25] = [{14**0.25:.4f}, {15**0.25:.4f}]")

    th = sp.symbols("theta")
    g_sym = 4 * sp.sin(th / 2) ** 2 / (th**2 * sp.cos(th / 2))
    print(f"Taylor g(theta) = {sp.series(g_sym, th, 0, 6)}")
    g36, g30, g25, g18, g85 = [g_geom(x) for x in (36.0, 30.0, 25.0, 18.0, 8.5)]
    i21 = math.cos(math.radians(18)) / math.cos(math.radians(9)) ** 3
    i31 = float(r3) * g85 / g36
    print(f"g(36,30,25,18,8.5) = ({g36:.6f}, {g30:.6f}, {g25:.6f}, {g18:.6f}, {g85:.6f}), g36/g85={g36/g85:.6f}")
    print(f"I2/I1={i21:.6f}, I3/I1={i31:.6f} (def={(1-i31)*100:.4f}%)")

    r_tot = F(50 + 29, 50 + 30) * (F(29, 30) ** 2)
    r_mic = F(50, 50) * (F(29, 30) ** 2)  # wait: total=50+d vs mic=50!
    r_tot = (F(50 + 29) * 29**2) / (F(50 + 30) * 30**2)
    r_mic = (F(50) * 29**2) / (F(50) * 30**2)  # check exact 66439/72000: (50-30)*? Wait: 50+30=80 -> 29^2*79 / (30^2*80) = 66439/72000!
    r_mic_50 = (F(50 + 29) * 29**2) / (F(50 + 30) * 30**2)
    # tot-50 means tau=50 -> m=20, so (20+29)*29^2 / (50*30^2) = 49*841/45000 = 41209/45000
    r_tot_50 = (F(20 + 29) * 29**2) / (F(50) * 30**2)
    assert r_tot_50 == F(41209, 45000) and r_mic_50 == F(66439, 72000)
    for lbl, r3m in [("tot-50", r_tot_50), ("mic-50", r_mic_50)]:
        l2 = 1.0 - float(r3m) ** (2.0 / 3.0)
        ql = 1.0 - float(r3m) ** (1.0 / 3.0)
        print(f"Leak {lbl}: R3={r3m}, L2={l2*100:.4f}% ({l2/float(def3)*100:.2f}% raw def), q_loss={ql*100:.4f}%")

    # Zero-point offset delta = -3 deg (wire twist zero-point: tau' = tau - 3, d unchanged)
    p1z, p2z, p3z = (t1 - 3) * d1**2, (t2 - 3) * d2**2, (t3 - 3) * d3**2
    print(f"Zero -3 deg (tau'=tau-3, d fixed): P2'/P1'={p2z/p1z} ({(float(p2z/p1z)-1)*100:+.4f}%), P3'/P1'={p3z/p1z} ({float(p3z/p1z):.4f}), P3'/P2'={p3z/p2z} ({(float(p3z/p2z)-1)*100:+.4f}%)")
    # Coupled +0.5 deg shift
    p1s, p2s, p3s = (t1 + F(1, 2)) * (d1 + F(1, 2)) ** 2, (t2 + F(1, 2)) * (d2 + F(1, 2)) ** 2, (t3 + F(1, 2)) * (d3 + F(1, 2)) ** 2
    print(f"Shift +0.5 deg: P2'/P1'={p2s/p1s} ({(float(p2s/p1s)-1)*100:+.4f}%), P3'/P1'={p3s/p1s} ({(float(p3s/p1s)-1)*100:+.4f}%), P3'/P2'={p3s/p2s} ({(float(p3s/p2s)-1)*100:+.4f}%)")
    print(f"  Trial 3 alone={(p3s-p3)/p3}, fixed tau3={(t3*9**2-p3)/p3}")
    # Scale on 12-pouce cylinder (1 pouce = 12 lignes)
    deg_lignes = math.pi * 12 * 12 / 360.0
    print(f"1 deg = {deg_lignes:.4f} lignes, 0.5 deg = {0.5*deg_lignes:.4f} lignes")
    print(f"contact theta_c (D=2..3 lignes, R=48): {2*math.degrees(math.asin(2/96)):.4f}..{2*math.degrees(math.asin(3/96)):.4f} deg")

    print("\n=== 3. ASYMMETRIC TOLERANCE CUBE [1..10]^4 vs [1..11]^4 ===")
    def asym(n: int):
        r = range(1, n + 1)
        return [(a, b, x, y) for a in r for b in r for x in r for y in r
                if within_tol(a, b, x, y) and not within_tol(x, y, a, b)]
    a10 = asym(10)
    a11 = asym(11)
    print(f"asym [1..10]^4 = {len(a10)}, [1..11]^4 = {len(a11)} witnesses: {a11}")
    # Also check strict symmetric check vs one-sided
    assert within_tol(20, 1, 19, 1) and not within_tol(19, 1, 20, 1)
    assert within_tol(400, 1, 420, 1) and within_tol(420, 1, 441, 1) and not within_tol(400, 1, 441, 1)
    print("Non-symmetry (20,1,19,1) & non-transitivity (400->420->441): PASS")

    print("\n=== 4. READ-ONLY KERNEL/COULOMB SHA-256 & STATIC CHECK ===")
    for rel in ["BUILD.bazel", "src/lib.rt", "specs/Lib.antt", "proofs/Lib.antt"]:
        b = urllib.request.urlopen(urllib.request.Request(BASE + rel, headers=UA), timeout=20).read()
        txt = b.decode("utf-8")
        print(f"  {rel:16s} {len(b):5d} B sha256={hashlib.sha256(b).hexdigest()}")
        if rel == "BUILD.bazel":
            assert "proved = True" in txt
        if rel == "src/lib.rt":
            assert "coulomb_within_tolerance" in txt and "4000" in txt
        if rel == "proofs/Lib.antt":
            assert "axiom " not in txt.lower() and "sorry" not in txt.lower()
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
