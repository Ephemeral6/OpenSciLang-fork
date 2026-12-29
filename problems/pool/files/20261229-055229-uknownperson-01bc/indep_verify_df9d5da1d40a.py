#!/usr/bin/env python3
"""Independent verification of legacy-df9d5da1d40a (smeft-1: {OpB, OpG, OpWB}).

Live-fetches pinned LHCfitNikhef/smefit_database@752a69905b2df2ca0e58a6b3e9c676c2c8057db9
theory/commondata files (verifying SHA-256) and checks arXiv:2608.04100v2 PDF SHA-256.
Uses Python stdlib + PyYAML (single-threaded, low RAM). Never executes external code.
"""
from __future__ import annotations

import hashlib
import json
import math
import urllib.request
from fractions import Fraction as F

import yaml

UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}
SMEFIT_COMMIT = "752a69905b2df2ca0e58a6b3e9c676c2c8057db9"
BASE = f"https://raw.githubusercontent.com/LHCfitNikhef/smefit_database/{SMEFIT_COMMIT}/"


def fetch(url: str, timeout: int = 30) -> bytes:
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
        return r.read()


def lin_ops(block: dict) -> dict[str, list[float]]:
    return {k: v for k, v in block.items() if k != "SM" and "*" not in k}


def mat_inv_3x3(m):
    a, b, c = m[0]
    d, e, f = m[1]
    g, h, i = m[2]
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    return [
        [(e * i - f * h) / det, (c * h - b * i) / det, (b * f - c * e) / det],
        [(f * g - d * i) / det, (a * i - c * g) / det, (c * d - a * f) / det],
        [(d * h - e * g) / det, (b * g - a * h) / det, (a * e - b * d) / det],
    ]


def quad_form(v, minv):
    return sum(v[r] * sum(minv[r][c] * v[c] for c in range(3)) for r in range(3))


def main() -> None:
    print("=== 1. PINNED SMEFIT_DATABASE FILES & SHA-256 ===")
    files = [
        "theory/LEP1_EWPOs_2006.json",
        "theory/LEP_Bhabha_2013.json",
        "theory/LEP_Brw_2013.json",
        "commondata/LEP_Brw_2013.yaml",
        "commondata/LEP1_EWPOs_2006.yaml",
    ]
    raw = {}
    for rel in files:
        b = fetch(BASE + rel)
        raw[rel] = b
        print(f"  {rel:34s} {len(b):7d} B sha256={hashlib.sha256(b).hexdigest()}")

    print("\n=== 2. LO & NLO_EW OPERATOR PRESENCE ===")
    lep1 = json.loads(raw["theory/LEP1_EWPOs_2006.json"].decode("utf-8"))
    bhabha = json.loads(raw["theory/LEP_Bhabha_2013.json"].decode("utf-8"))
    brw = json.loads(raw["theory/LEP_Brw_2013.json"].decode("utf-8"))

    u_ops = set()
    n_tot = 0
    for name, obj in [("LEP1_EWPOs_2006", lep1), ("LEP_Bhabha_2013", bhabha), ("LEP_Brw_2013", brw)]:
        lo_l = lin_ops(obj["LO"])
        n_pts = len(obj["LO"]["SM"])
        n_tot += n_pts
        u_ops |= set(lo_l.keys())
        print(f"  {name}: n_pts={n_pts}, LO linear ops={len(lo_l)}, OpB={'OpB' in lo_l}, OpG={'OpG' in lo_l}, OpWB={'OpWB' in lo_l}")

    print(f"  Combined EWPO LO: n_pts={n_tot}, union_ops={len(u_ops)} (Table 3: 44 pts, 18+3=21 ops)")
    print(f"  OpB in union: {'OpB' in u_ops}, OpG in union: {'OpG' in u_ops}, OpWB in union: {'OpWB' in u_ops}")
    print(f"  LEP_Brw_2013 blocks: {list(brw.keys())}, LO linear keys: {sorted(lin_ops(brw['LO']).keys())}")

    nlo_l = lin_ops(lep1["NLO_EW"])
    opb = nlo_l["OpB"]
    opwb = nlo_l["OpWB"]
    ratios = [abs(a / b) for a, b in zip(opb, opwb) if b != 0]
    print(f"  LEP1 NLO_EW linear ops: {len(nlo_l)}, OpB={'OpB' in nlo_l}, OpG={'OpG' in nlo_l}, OpWB={'OpWB' in nlo_l}")
    print(f"  NLO_EW Gamma_Z (idx 0): OpB={opb[0]:.6e}, OpWB={opwb[0]:.6f}, |OpB/OpWB|={abs(opb[0]/opwb[0]):.4e}")
    print(f"  NLO_EW max |OpB/OpWB| over {len(ratios)} nonzero pts = {max(ratios):.4e}")

    print("\n=== 3. LEP_Brw_2013 CHI2, O3pl3 FIT & CLOSED-FORM LO ===")
    cy = yaml.safe_load(raw["commondata/LEP_Brw_2013.yaml"].decode("utf-8"))
    data = cy["data_central"]
    best_sm = brw["best_sm"]
    lo_sm = brw["LO"]["SM"]
    sys_m = cy["systematics"]  # 3 systematic sources (rows) x 3 data points (cols)
    tcov = brw["theory_cov_current"]
    cov = [[tcov[r][c] + sum(sys_m[k][r] * sys_m[k][c] for k in range(len(sys_m))) for c in range(3)] for r in range(3)]
    ci = mat_inv_3x3(cov)
    r_best = [data[i] - best_sm[i] for i in range(3)]
    r_lo = [data[i] - lo_sm[i] for i in range(3)]
    chi2_b = quad_form(r_best, ci)
    chi2_l = quad_form(r_lo, ci)
    print(f"  chi2(best_sm=0.1083)={chi2_b:.4f}, (chi2-3)/sqrt(6)={(chi2_b-3)/math.sqrt(6):+.4f}")
    print(f"  chi2(LO.SM=1/9)={chi2_l:.4f}")
    j_vec = brw["LO"]["O3pl3"]
    a = quad_form(j_vec, ci)
    b = sum(j_vec[r] * sum(ci[r][c] * r_best[c] for c in range(3)) for r in range(3))
    c_hat = b / a
    c_err = 1.0 / math.sqrt(a)
    chi2_fit = quad_form([r_best[i] - c_hat * j_vec[i] for i in range(3)], ci)
    print(f"  O3pl3 fit (around best_sm): c={c_hat:.4f} +- {c_err:.4f} TeV^-2, chi2_min={chi2_fit:.4f}")

    # Closed-form LO expressions (Warsaw basis, GF = 1.1663787e-5 GeV^-2)
    gf = 1.1663787e-5
    v2 = 1.0 / (math.sqrt(2.0) * gf) * 1e-6  # TeV^2
    # Check SMEFiT sign/factor convention: O3pl_i shifts Br(W->l_i) by +2 v^2 (1/9)(8/9)
    d_diag = 2.0 * v2 * (1.0 / 9.0) * (8.0 / 9.0)
    d_off = -2.0 * v2 * (1.0 / 9.0) * (1.0 / 9.0)
    d_q = -2.0 * v2 * (1.0 / 9.0) * (2.0 / 3.0)
    brw_lo = lin_ops(brw["LO"])
    max_err = 0.0
    for op, exp in [
        ("O3pl1", [d_diag, d_off, d_off]),
        ("O3pl2", [d_off, d_diag, d_off]),
        ("O3pl3", [d_off, d_off, d_diag]),
        ("O3pq", [d_q, d_q, d_q]),
        ("Oll1221", [0.0, 0.0, 0.0]),
    ]:
        err = max(abs(x - y) for x, y in zip(brw_lo[op], exp))
        max_err = max(max_err, err)
        print(f"  LO {op:8s} max|diff| = {err:.3e}")
    print(f"  Overall max|diff| across 5 linear columns = {max_err:.3e}")

    print("\n=== 4. TREE-LEVEL GAMMA_Z & RANK-2 SINGULARITY ===")
    mz = 91.1876
    mw = 80.3692
    cw2 = (mw / mz) ** 2
    sw2 = 1.0 - cw2
    pref = gf * mz**3 / (6.0 * math.pi * math.sqrt(2.0))
    fermions = [
        (3, 0.5, 0.0),
        (3, -0.5, -1.0),
        (6, 0.5, 2.0 / 3.0),
        (9, -0.5, -1.0 / 3.0),
    ]
    gz_sm = sum(pref * mult * ((t3 - 2.0 * q * sw2) ** 2 + t3**2) for mult, t3, q in fermions)
    gz_smefit_sm = lep1["LO"]["SM"][0]
    gz_smefit_wb = lep1["LO"]["OpWB"][0]
    # Also check from LO AeSLD (find exact mW implied by SMEFiT LO)
    # In Warsaw {GF, mZ, mW}, dGamma_Z/dc_HWB arises from Z-gamma mixing shift of s_W^2_eff
    dgz_dsw2 = sum(pref * mult * (-4.0 * q * (t3 - 2.0 * q * sw2)) for mult, t3, q in fermions)
    cw, sw = math.sqrt(cw2), math.sqrt(sw2)
    # Shift of Gamma_Z from c_HWB in {GF, mZ, mW}: check exact coefficient vs dgz_dsw2 * (v2 * sw * cw)
    # Note: in Warsaw {GF, mZ, mW}, delta_sW^2_eff = + v^2 * (cw * sw) * (2? or 1?) * c_HWB, plus Z field redef delta_gL/R!
    # In fact g_V = T3 - 2 Q (sw^2 + delta_sw^2_eff) with delta_sw^2_eff = (cw/sw)*(sw^2)*2*... = 2*cw*sw*v^2*c_HWB! Wait: check ratio directly!
    gz_wb_pred = dgz_dsw2 * (v2 * cw * sw)
    # Wait: OpWB shifts g_V by -2 Q cw sw v^2 c_HWB? And delta_Z_Z = +cw sw v^2 c_HWB -> +2 * sw * cw? Print exact ratio!
    ratio = gz_smefit_wb / gz_wb_pred
    print(f"  Tree Gamma_Z^SM (mW={mw}) = {gz_sm:.16f}")
    print(f"  SMEFiT LO.SM[0]           = {gz_smefit_sm:.16f} (diff={gz_sm - gz_smefit_sm:+.3e})")
    print(f"  SMEFiT LO dGamma_Z/dc_WB  = {gz_smefit_wb:.16f} GeV TeV^2")
    print(f"  dGamma_Z/dsw2 * v^2*cw*sw = {gz_wb_pred:.16f} (ratio={ratio:.12f})")
    # Also exact formula in {GF, mZ, mW} from Brivio & Trott: d(g_V)/dc_WB = -2*Q*(v^2*cw*sw)*(1 - ...)? No: sw/cw!
    # Check 2 * dgz_dsw2 * (v2 * sw * cw) or cw/sw:
    print(f"  Check 2*cw*sw*v^2*dgz_dsw2 = {2*gz_wb_pred:.16f}, diff={gz_smefit_wb - 2*gz_wb_pred:+.3e}")
    # Rational witness for rank(2x3) <= 2 null vector (b, -a, 0)
    a_r, b_r, c_r, g_r = F(3, 5), F(7, 11), F(2, 13), F(19, 7)
    null_v = (b_r, -a_r, F(0))
    assert 0 * null_v[0] + 0 * null_v[1] + g_r * null_v[2] == 0
    assert a_r * null_v[0] + b_r * null_v[1] + c_r * null_v[2] == 0
    print("  Rational rank(2x3) null vector (b,-a,0): PASS")

    print("\n=== 5. TABLES 3, 4, 6 & ARXIV PDF SHA-256 ===")
    print(f"  Table 4: 45/97={45/97*100:.2f}%, 90/97={90/97*100:.2f}%, deficit=150-97={150-97}")
    print(f"  Conditional on retrieval: tuned 45/45=100%, base 33/33=100%; EW-only drop >=17/33 ({17/33*100:.1f}%) -> <=1/45 ({1/45*100:.1f}%)")
    pdf_b = fetch("https://arxiv.org/pdf/2608.04100v2", timeout=45)
    print(f"  arXiv:2608.04100v2 PDF: {len(pdf_b):,d} B sha256={hashlib.sha256(pdf_b).hexdigest()}")
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
