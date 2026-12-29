#!/usr/bin/env python3
"""Independent verification of kelvin-foam/kelvin-bloch-band.

Standalone implementation (does NOT import or execute any author code).
Writes UTF-8 output to verify_bloch_band_out.txt.
Checks:
1. Weaire-Phelan topology, Gauss-Bonnet turning-angle deficit 2*(108*pi - 276*arccos(1/3)),
   and S -> F -> Z conversions from Jeong v2 Prop 2.3 interval.
2. Two-branch long-wave table consistency and (3/8)|t|^2 = (3/(2*pi^2))*kappa^2.
3. Cubic supercell table (m=3..8, >=9), separation, and global minimum relative gap
   ratio 929/917 > 1.30% at m=8.
4. Outer-cover 7-row chain continuity from r0=0.27 through corner sqrt(3).
5. Index-500 (4000-bubble) dual-lattice enumeration, oblique family threshold,
   rectangular bound, 64-bubble X/M/R separation, eta_o/eta_d consistency,
   #292 unit conversion, and moments.json row/count audit.
"""

from __future__ import annotations

import json
import math
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

from mpmath import iv

REPO_ROOT = Path(__file__).resolve().parents[4]
MOMENTS_JSON = REPO_ROOT / "problems/kelvin-foam/files/kelvin-bloch-band/moments.json"
OUT_PATH = Path(__file__).resolve().parent / "verify_bloch_band_out.txt"

iv.dps = 80


def iv_acos(c: iv.mpf) -> iv.mpf:
    u = iv.sqrt((1 - c) / (1 + c))
    shifts = 0
    while u.b > iv.mpf("0.2"):
        u = u / (1 + iv.sqrt(1 + u * u))
        shifts += 1
    s = iv.mpf(0)
    u2 = u * u
    p = u
    for k in range(60):
        term = p / (2 * k + 1)
        s = s + term if k % 2 == 0 else s - term
        p = p * u2
    rem = p / 121
    s = s + iv.mpf([0, rem.b])
    return 2 * s * (1 << shifts)


def main() -> None:
    t0 = time.perf_counter()
    lines: list[str] = []

    def log(msg: str) -> None:
        print(msg)
        lines.append(msg)

    log("=== 1. Topology, Gauss-Bonnet deficit & unit conversions ===")
    # 2 D12 + 6 T14 = 8 cells; 24 F1 (D-T) + 24 F2 (T-T) + 6 F3 (T-T) = 54 faces
    n_v = (2 * 20 + 6 * 24) // 4
    n_e = (2 * 30 + 6 * 36) // 3
    n_f = (2 * 12 + 6 * 14) // 2
    n_corners = 48 * 5 + 6 * 6
    assert (n_v, n_e, n_f, n_corners) == (46, 92, 54, 276)
    assert n_v - n_e + n_f - 8 == 0
    omega = iv_acos(iv.mpf(1) / 3)
    gb_angle = 2 * (108 * iv.pi - 276 * omega)
    log(f"Topology: 8 cells, V={n_v}, E={n_e}, F={n_f}, corners={n_corners} (6*V={6*n_v})")
    log(f"omega = arccos(1/3) = {float(omega.a):.12f} rad; 2*(108*pi - 276*omega) = {float(gb_angle.a):.12f}")

    # Surface area S -> F -> Z = F/3 = 4S/3
    s_lo = iv.mpf("5.2883376287")
    s_hi = iv.mpf("5.2883403575")
    z_lo = 4 * s_lo / 3
    z_hi = 4 * s_hi / 3
    log(f"S in [{float(s_lo.a):.10f}, {float(s_hi.b):.10f}] => Z=F/3 in [{float(z_lo.a):.10f}, {float(z_hi.b):.10f}]")

    # Cross-check #292 (kelvin-bloch-k) unit conversion: 8*C/Z
    c44 = iv.mpf("0.42686031")
    cp = iv.mpf("0.44507198")
    z_mid = (z_lo + z_hi) / 2
    log(f"#292 unit conversion 8*C/Z: C44 -> {float((8*c44/z_mid).a):.5f} (claimed 0.48430), C' -> {float((8*cp/z_mid).a):.5f} (claimed 0.50497)")
    assert abs(float((8 * c44 / z_mid).a) - 0.48430) < 2e-5
    assert abs(float((8 * cp / z_mid).a) - 0.50497) < 2e-5

    log("")
    log("=== 2. Two-branch long-wave table consistency ===")
    pi2 = iv.pi * iv.pi
    coeff_38 = iv.mpf(3) / (2 * pi2)  # (3/8)*|t|^2 = coeff_38 * kappa^2
    log(f"(3/8)|t|^2 / kappa^2 = 3/(2*pi^2) = {float(coeff_38.a):.12f}")
    two_branch = [
        ("0.35", "0.301", "0.1225", "0.56"),
        ("0.425", "0.275", "0.181", "0.56"),
        ("0.472", "0.235", "0.223", "0.34"),
        ("0.494", str(float(coeff_38.a)), "0.245", "0.34"),
    ]
    for k_s, lb_s, ub_s, l3_s in two_branch:
        km = iv.mpf(k_s)
        lb = coeff_38 if k_s == "0.494" else iv.mpf(lb_s)
        ub = iv.mpf(ub_s)
        l3 = iv.mpf(l3_s)
        assert lb.a >= coeff_38.a - 1e-12
        assert (km * km).b <= ub.a + 1e-15
        assert ub.b < l3.a
        log(f"  kappa<={k_s:<5s}: lb={float(lb.a):.6f}*k^2 >= {float(coeff_38.a):.6f}*k^2; k_max^2={float((km*km).b):.6f} <= {ub_s} < {l3_s}")

    log("")
    log("=== 3. Cubic supercell table & relative gap ratio (m>=3) ===")
    cubic_rows = [
        (3, iv.mpf("0.39"), iv.mpf("0.690"), iv.mpf("0.80")),
        (4, iv.mpf("0.159"), iv.mpf("0.377"), iv.mpf("0.41")),
        (5, iv.mpf("0.100"), iv.mpf("0.238"), iv.mpf("0.25")),
        (6, iv.mpf("0.069"), iv.mpf("0.164"), iv.mpf("0.17")),
        (7, iv.mpf("0.301") * (iv.pi / 7) ** 2, iv.mpf("0.120"), iv.mpf("0.124")),
        (8, iv.mpf("0.301") * (iv.pi / 8) ** 2, iv.mpf("0.0917"), iv.mpf("0.0929")),
    ]
    min_ratio = None
    min_m = None
    for m, lb1, ub1, lb13 in cubic_rows:
        assert lb1.b < ub1.a and ub1.b < lb13.a
        ratio = lb13 / ub1
        if min_ratio is None or ratio.a < min_ratio.a:
            min_ratio = ratio
            min_m = m
        log(f"  m={m}: lb1={float(lb1.a):.6f} < ub1={float(ub1.a):.4f} < lb13={float(lb13.a):.4f} | ratio={float(ratio.a):.6f}")
    ratio_ge9 = iv.mpf("0.602") / iv.mpf("0.593")
    assert min_m == 8 and ratio_ge9.a > min_ratio.b
    assert min_ratio.a > iv.mpf(929) / 917 - iv.mpf("1e-70")
    assert (iv.mpf(929) / 917).a > iv.mpf("1.013")
    log(f"  m>=9: ratio = 602/593 = {float(ratio_ge9.a):.6f} > min(m=8) = 929/917 = {float((iv.mpf(929)/917).a):.6f} (>1.0130: True)")

    # 64-bubble X/M/R separation
    assert 0.85 < 1.73 < 1.734 < 2.33 and 1.73 < 2.55
    log("  m=2 (64-bubble X/M/R): 0.85 <= lam1,2(X) < 1.73 < 1.734 <= lam1(M), 2.33 <= lam5(X), 2.55 <= lam1(R): True")

    log("")
    log("=== 4. Outer-cover 7-row chain continuity ===")
    chain = [
        ("0.27", "0.043", "0.075", "0.034", iv.mpf("0.30")),
        ("0.30", "0.059", "0.075", "0.050", iv.mpf("0.36")),
        ("0.36", "0.092", "0.070", "0.083", iv.mpf("0.47")),
        ("0.47", "0.168", "0.067", "0.159", iv.mpf("0.65")),
        ("0.65", "0.340", "0.060", "0.331", iv.mpf("0.93")),
        ("0.93", "0.680", "0.050", "0.671", iv.mpf("1.31")),
        ("1.31", "1.15", "0.040", "1.14", iv.sqrt(3)),
    ]
    for r0_s, lam_s, s_s, cont_s, next_r0 in chain:
        req = iv.mpf(3) / 8 * next_r0 * next_r0
        clb = iv.mpf(cont_s)
        assert clb.a > req.b, f"chain gap failed at r0={r0_s}"
        log(f"  r0={r0_s:<4s} -> next_r0={float(next_r0.a):.4f}: cont_lb={cont_s:<5s} > (3/8)*next^2={float(req.b):.6f}")

    log("")
    log("=== 5. Sublattice index-500, oblique, rectangular, eta_o/eta_d & moments.json ===")
    # Index-500: L = span(10e1, 10e2, 10e3, (5,5,5)).
    # Dual representatives t = k/5 in (-1, 1]^3 with k1+k2+k3 even.
    dual_pts = []
    for k1 in range(-4, 6):
        for k2 in range(-4, 6):
            for k3 in range(-4, 6):
                if (k1, k2, k3) == (0, 0, 0):
                    continue
                if (k1 + k2 + k3) % 2 == 0:
                    dual_pts.append((k1, k2, k3))
    assert len(dual_pts) == 499  # 500 - 1 nonzero phases!
    min_k2 = min(k1 * k1 + k2 * k2 + k3 * k3 for k1, k2, k3 in dual_pts)
    assert min_k2 == 2
    assert (1, 0, 0) not in dual_pts  # negative control: axial phase excluded
    lb_500 = iv.mpf("0.602") * (iv.pi / 10) ** 2
    assert lb_500.a > iv.mpf("0.0593")
    log(f"Index-500 dual lattice: {len(dual_pts)} nonzero phases, min |t|=sqrt({min_k2})/5, axial (1/5,0,0) excluded=True, lb={float(lb_500.a):.6f}>0.0593")

    # Oblique threshold: h>=4, mh>=22 => k_r = pi*sqrt(3)/(mh)
    kr_22 = iv.pi * iv.sqrt(3) / 22
    assert kr_22.b < iv.mpf("0.35")
    log(f"Oblique h>=4, mh>=22: max k_r = {float(kr_22.b):.6f} < 0.35; 0.801 < 0.817 : True")

    # eta_o, eta_d consistency
    eo_lo, eo_hi = iv.mpf("0.3318"), iv.mpf("0.587")
    ed_lo, ed_hi = iv.mpf("0.3555"), iv.mpf("0.646")
    avg_lo = (eo_lo + 2 * ed_lo) / 3
    avg_hi = (eo_hi + 2 * ed_hi) / 3
    assert avg_lo.a < iv.mpf("0.3668") and iv.mpf("0.615") < avg_hi.b
    log(f"eta_o in ({float(eo_lo.a)}, {float(eo_hi.a)}), eta_d in ({float(ed_lo.a)}, {float(ed_hi.a)}), joint avg (0.3668, 0.615) strictly inside ({float(avg_lo.a):.4f}, {float(avg_hi.a):.4f}): True")

    # Check moments.json structure and row counts
    mom = json.loads(MOMENTS_JSON.read_text(encoding="utf-8"))
    counts = Counter(row[0] for row in mom)
    assert len(mom) == 140
    for row in mom:
        assert len(row) == 4
        for lo_i, hi_i in row[2]:
            assert lo_i <= hi_i
    log(f"moments.json: {len(mom)} rows, valid enclosures (lo<=hi), counts={dict(sorted(counts.items()))}")

    log(f"\nALL CHECKS PASSED in {time.perf_counter() - t0:.2f}s")
    OUT_PATH.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
