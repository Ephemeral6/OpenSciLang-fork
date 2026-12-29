"""Independent verification script for legacy-f3f16658bb67.

Audits El-Ajou et al. (2023, Front. Phys. 11:1229142) and Sood et al. (1999,
LA-13511 Tables 5 & 7):
1. Optional --data-dir SHA-256 and Crossref metadata check.
2. Macroscopic cross-sections, c = 1.40, D, B (checking exact rounding vs. §3).
3. Sphere ZFBC, EBC (rule pi/B - 2D vs. printed 6.9138), Milne extrapolation,
   RBC (via scipy brentq), hemisphere ZFBC (j_1 zero) and EBC = ZFBC - 2D.
4. Table 5 %Error column (vs. RBC) and comparison against Sood et al. transport
   critical radius (1.9853434324 mfp = 6.082547 cm).
5. Independent Peierls one-group transport bare-sphere check via Gauss-Legendre
   quadrature (low CPU/RAM) and positive/negative boundary-condition controls.
"""

import argparse
import hashlib
import json
import math
import os
import warnings

warnings.filterwarnings("ignore", category=UserWarning)
import numpy as np
from scipy.optimize import brentq


def audit_sources(data_dir: str) -> None:
    print("=== 1. PRIMARY SOURCE HASHES & METADATA ===")
    for fn in ("crossref_fphy.json", "fphy_1229142.html", "fphy_1229142.pdf", "la_13511.pdf"):
        fp = os.path.join(data_dir, fn)
        if os.path.exists(fp):
            with open(fp, "rb") as f:
                b = f.read()
            print(f"{fn}: bytes={len(b)} sha256={hashlib.sha256(b).hexdigest()}")
    cr_fp = os.path.join(data_dir, "crossref_fphy.json")
    if os.path.exists(cr_fp):
        with open(cr_fp, "r", encoding="utf-8") as f:
            cr = json.load(f)["message"]
        print(
            f"Crossref: {cr.get('container-title')} vol={cr.get('volume')} "
            f"page={cr.get('page')} published={cr.get('published', {}).get('date-parts')}"
        )


def peierls_max_eig(r_mfp: float, c_val: float, n_quad: int = 48) -> float:
    """Largest eigenvalue of 1-group isotropic bare-sphere Peierls operator.

    Symmetrized kernel on [0, R]:
      g(r) = (c/2) * int_0^R [ E1(|r-r'|) - E1(r+r') ] g(r') dr', where g(r)=r*phi(r).
    Uses exact integral identity E1(x) = int_1^inf exp(-x*t)/t dt via matrix-free
    substitution or direct scipy.special.exp1 with midpoint/Gauss-Legendre splitting.
    """
    from scipy.special import exp1

    # Composite Gauss-Legendre on [0, R] (even symmetry lets us use odd-kernel subtraction)
    # Better: solve symmetric even problem on [-R, R] with E1(|x - y|) for odd modes g(-x) = -g(x).
    xi, wi = np.polynomial.legendre.leggauss(n_quad)
    nodes = 0.5 * r_mfp * (xi + 1.0)
    weights = 0.5 * r_mfp * wi
    # Singularity-subtracted Nystrom for int_0^R (E1(|r-r'|) - E1(r+r')) g(r') dr'
    # Exact analytic row integral: int_0^R E1(|r-r'|) dr' = (2 - E2(r) - E2(R-r))
    #                              int_0^R E1(r+r') dr'  = (E2(r) - E2(r+R))
    from scipy.special import expn

    r = nodes[:, None]
    rp = nodes[None, :]
    diff = np.abs(r - rp)
    summ = r + rp
    K = np.zeros((n_quad, n_quad))
    off = diff > 0
    W = np.broadcast_to(weights[None, :], (n_quad, n_quad))
    K[off] = (exp1(diff[off]) - exp1(summ[off])) * W[off]
    # Diagonal via analytic row integral minus off-diagonal sum (Kantorovich subtraction)
    row_exact = (2.0 - expn(2, nodes) - expn(2, r_mfp - nodes)) - (expn(2, nodes) - expn(2, nodes + r_mfp))
    for i in range(n_quad):
        K[i, i] = row_exact[i] - np.sum(K[i, :])
    eigs = np.linalg.eigvals(0.5 * c_val * K)
    return float(np.max(np.real(eigs)))


def run_verification() -> None:
    print("\n=== 2. CROSS SECTIONS, D, AND B (TABLE 4 & §3) ===")
    nu, sf, ss, sg = 2.84, 0.0816, 0.225216, 0.019584
    st = sf + ss + sg
    c_val = (ss + nu * sf) / st
    D = 1.0 / (3.0 * st)
    B = math.sqrt((nu * sf - sf - sg) / D)
    print(f"Sigma_t = {st:.6f} cm^-1 (Sood Table 5: 0.32640), c = {c_val:.6f} (Sood Table 5: 1.40)")
    print(f"D = {D:.12f} cm  (paper §3: 1.021241834, diff = {D - 1.021241834:+.2e})")
    print(f"B = {B:.12f} cm^-1 (paper §3: 0.357553294, diff = {B - 0.357553294:+.2e})")

    print("\n=== 3. SPHERE & HEMISPHERE RADII (TABLE 5 & §3.1) ===")
    a_zf = math.pi / B
    a_ebc_rule = a_zf - 2.0 * D
    a_ebc_printed = 6.9138
    a_milne = a_zf - 0.7104 * 3.0 * D
    a_rbc = brentq(lambda a: B / math.tan(B * a) - 1.0 / a + 1.0 / (2.0 * D), 1.0, a_zf - 1e-9, xtol=1e-14)
    x_j1 = brentq(lambda x: math.tan(x) - x, 4.4, 4.6, xtol=1e-14)
    hemi_zf = x_j1 / B
    hemi_ebc_rule = 12.5674 - 2.0 * D

    r_mfp_sood = 1.9853434324
    r_cm_sood = r_mfp_sood / st
    print(f"Sood LA-13511 Table 7: {r_mfp_sood:.10f} mfp / {st:.5f} cm^-1 = {r_cm_sood:.6f} cm (printed: 6.082547 cm)")

    rows = [
        ("ZFBC", a_zf, 8.7864, "35.1"),
        ("EBC (rule pi/B - 2D)", a_ebc_rule, 6.9138, "6.3"),
        ("EBC (printed Table 5)", a_ebc_printed, 6.9138, "6.3"),
        ("EBC (Milne 0.7104*3D)", a_milne, 6.9138, "6.3"),
        ("RBC", a_rbc, 6.5021, "-"),
    ]
    for name, a_val, pr_val, pr_err in rows:
        pct_rbc = 100.0 * (a_val / a_rbc - 1.0)
        pct_tr = 100.0 * (a_val / r_cm_sood - 1.0)
        print(
            f"{name:22s}: calc={a_val:.5f} cm | printed={pr_val:.4f} cm | "
            f"vs RBC={pct_rbc:5.1f}% (printed {pr_err:>4s}%) | vs transport={pct_tr:5.1f}%"
        )

    print(f"Table 7 g=0 comparison: RBC={a_rbc:.5f} cm (printed Table 7: 6.50206 cm)")
    print(f"Hemisphere ZFBC (j1 zero): {hemi_zf:.5f} cm (printed: 12.5674 cm, diff={hemi_zf - 12.5674:+.5f} cm)")
    print(f"Hemisphere EBC (12.5674 - 2D): {hemi_ebc_rule:.4f} cm (printed: 10.5249 cm)")
    print(f"Hemisphere Table 5 %Error: ZFBC={100*(12.5674/9.0956-1):.1f}% (pr 38.2%), EBC={100*(10.5249/9.0956-1):.1f}% (pr 15.7%)")
    print(f"Sphere EBC discrepancy (printed - rule): {a_ebc_printed - a_ebc_rule:+.4f} cm")

    print("\n=== 4. INDEPENDENT PEIERLS TRANSPORT CHECK (c = 1.40 BARE SPHERE) ===")
    lam_sood_96 = peierls_max_eig(r_mfp_sood, c_val, n_quad=96)
    r_peierls = brentq(lambda r: peierls_max_eig(r, c_val, n_quad=96) - 1.0, 1.9, 2.05, xtol=1e-7)
    print(f"Peierls N=96 max eigenvalue at Sood r_c={r_mfp_sood:.10f} mfp: {lam_sood_96:.6f} (target 1.0)")
    print(f"Peierls N=96 critical radius: {r_peierls:.6f} mfp = {r_peierls/st:.6f} cm (rel.diff={(r_peierls/r_mfp_sood-1):+.2e})")

    print("\n=== 5. POSITIVE & NEGATIVE CONTROLS ===")
    # Positive controls: boundary residuals vanish at exact roots
    res_zf = abs(math.sin(B * a_zf))
    res_ebc = abs(math.sin(B * (a_ebc_rule + 2.0 * D)))
    phi = lambda r: math.sin(B * r) / (B * r)
    dphi = lambda r: (B * r * math.cos(B * r) - math.sin(B * r)) / (B * r * r)
    res_rbc = abs(dphi(a_rbc) / phi(a_rbc) + 1.0 / (2.0 * D))
    print(f"POSITIVE res_ZFBC={res_zf:.2e}, res_EBC_rule={res_ebc:.2e}, res_RBC={res_rbc:.2e}")
    assert res_zf < 1e-14 and res_ebc < 1e-14 and res_rbc < 1e-14

    # Negative control 1: Table 5 printed 6.9138 does NOT vanish at a + 2D
    res_ebc_printed = math.sin(B * (a_ebc_printed + 2.0 * D))
    print(f"NEGATIVE sin(B*(6.9138 + 2D)) = {res_ebc_printed:+.6f} (non-zero, fails EBC)")
    assert abs(res_ebc_printed) > 0.05

    # Negative control 2: interpreting Table 4 unit 'b' literally as barns (10^-24 cm^2) fails
    st_barn_cm = st * 1e-24
    print(f"NEGATIVE literal-barn Sigma_t={st_barn_cm:.2e} -> D={1/(3*st_barn_cm):.2e} cm (wrong by 10^24)")
    print("ALL CHECKS PASSED")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", default=None)
    args = parser.parse_args()
    if args.data_dir:
        audit_sources(args.data_dir)
    run_verification()


if __name__ == "__main__":
    main()
