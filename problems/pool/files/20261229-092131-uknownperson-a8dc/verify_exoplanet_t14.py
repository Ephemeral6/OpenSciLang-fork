"""Independent verification of Axioms 2023, 12, 348 Table 1 radius/duration mismatch (legacy-99e16f9ce75f)."""

import hashlib
import math
import re
import urllib.request

USER_AGENT = "Mozilla/5.0 (compatible; OpenSciLang-Audit/1.0)"
TIMEOUT = 25

# Set A: SI constants from target record
G_SI = 6.67430e-11
MSUN_SI = 1.98847e30
RSUN_M = 6.957e8
DAY_S = 86400.0
CAD_MIN = 30.0

# Set B: IAU 2015 nominal solar mass parameter GM_sun (independent cross-check)
GM_SUN_IAU2015 = 1.3271244e20


def fetch_text(url: str) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=TIMEOUT) as resp:
        assert resp.status == 200, f"Unexpected HTTP status {resp.status} for {url}"
        return resp.read().decode("utf-8", errors="replace")


def strip_tags(s: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", s)).strip()


def a_over_r(p_d: float, m_sun: float, r_sun: float, gm_sun: float, four_pi_sq: bool = True) -> float:
    denom = (4.0 * math.pi ** 2) if four_pi_sq else (4.0 * math.pi)
    a_m = (gm_sun * m_sun * (p_d * DAY_S) ** 2 / denom) ** (1.0 / 3.0)
    return a_m / (r_sun * RSUN_M)


def t14_hours(p_d: float, a_r: float, rp_rstar: float, incl_deg: float = 90.0) -> float:
    inc = math.radians(incl_deg)
    b = a_r * math.cos(inc)
    inside_sq = (1.0 + rp_rstar) ** 2 - b ** 2
    if inside_sq <= 0.0:
        raise ValueError(f"No transit: b={b:.4f} >= 1+rp={1.0 + rp_rstar:.4f}")
    arg = math.sqrt(inside_sq) / (a_r * math.sin(inc))
    if not (0.0 < arg < 1.0):
        raise ValueError(f"arcsin arg out of (0,1): {arg:.4f}")
    return (p_d * 24.0 / math.pi) * math.asin(arg)


def r_eq9(m_sun: float) -> float:
    return m_sun ** 0.8


def main() -> None:
    print("=== 1. MDPI XML verification (Axioms 2023, 12, 348) ===")
    xml_url = "https://mdpi-res.com/d_attachment/axioms/axioms-12-00348/article_deploy/axioms-12-00348.xml"
    xml = fetch_text(xml_url)
    print(f"XML sha256_16={hashlib.sha256(xml.encode('utf-8')).hexdigest()[:16]} len={len(xml)}")

    def find_eq(eq_id: str) -> str:
        m = re.search(rf'<disp-formula[^>]*id="{eq_id}"[^>]*>(.*?)</disp-formula>', xml, re.S)
        assert m is not None, f"Equation {eq_id} not found"
        return strip_tags(m.group(1))

    eq8 = find_eq("FD8-axioms-12-00348")
    eq9 = find_eq("FD9-axioms-12-00348")
    eq11 = find_eq("FD11-axioms-12-00348")
    print("  Eq.(8):", eq8)
    print("  Eq.(9):", eq9)
    print("  Eq.(11):", eq11)
    assert "&#x3C0;" in re.search(r'<disp-formula[^>]*id="FD8-axioms-12-00348"[^>]*>(.*?)</disp-formula>', xml, re.S).group(1)
    assert "<msup><mml:mi>&#x3C0;" not in re.search(r'<disp-formula[^>]*id="FD8-axioms-12-00348"[^>]*>(.*?)</disp-formula>', xml, re.S).group(1)
    assert "0.8" in eq9
    assert "( 1 + y i )" in eq11

    mt = re.search(r'<table-wrap[^>]*id="axioms-12-00348-t001"[^>]*>(.*?)</table-wrap>', xml, re.S)
    assert mt is not None
    t1_text = strip_tags(mt.group(1))
    print("  Table 1:", t1_text)
    for tok in ("9.12", "6.38", "0.03", "27.09", "90.00", "14.86", "1.00", "3.21"):
        assert tok in t1_text
    print("  Sec. 2.3 'similar to 0' inclination sentence present:",
          "similar to 0, then transits arise near the limb" in strip_tags(xml))
    print("  Sec. 3 metrics (99.02%, 0.03, 0.97, 0.99, 99.5%, 74 s vs 75,000 s):",
          all(k in strip_tags(xml) for k in ("99.02%", "0.03", "0.97", "AUC = 0.99", "99.5%", "74 s", "75,000 s")))

    print("\n=== 2. Table 1 Kepler/transit recomputation (Set A: record SI; Set B: IAU 2015 GM_sun) ===")
    P, M, rp, R_tab, aR_tab = 9.12, 3.21, 0.03, 1.00, 27.09
    R_9 = r_eq9(M)
    print(f"  Table 1 reported a/R* = {aR_tab} | Eq.(9) R* for M*=3.21 = {R_9:.6f} R_sun")
    for label, gm in (("SetA_SI", G_SI * MSUN_SI), ("SetB_IAU2015", GM_SUN_IAU2015)):
        aR_std_tab = a_over_r(P, M, R_tab, gm, four_pi_sq=True)
        aR_std_eq9 = a_over_r(P, M, R_9, gm, four_pi_sq=True)
        aR_lit_tab = a_over_r(P, M, R_tab, gm, four_pi_sq=False)
        aR_lit_eq9 = a_over_r(P, M, R_9, gm, four_pi_sq=False)
        t_tab = t14_hours(P, aR_std_tab, rp)
        t_eq9 = t14_hours(P, aR_std_eq9, rp)
        print(f"  [{label}]")
        print(f"    4pi^2, R*=1.00: a/R*={aR_std_tab:.6f} | T14={t_tab:.6f} h ({t_tab*60/CAD_MIN:.2f} cadences) | Rp={rp*R_tab*109.08:.2f} R_earth")
        print(f"    4pi^2, R*=Eq.9: a/R*={aR_std_eq9:.6f} | T14={t_eq9:.6f} h ({t_eq9*60/CAD_MIN:.2f} cadences) | Rp={rp*R_9:.4f} R_sun ({rp*R_9*109.08:.2f} R_earth)")
        print(f"    lit 4pi: R*=1.00 -> a/R*={aR_lit_tab:.6f} | R*=Eq.9 -> a/R*={aR_lit_eq9:.6f}")

    assert abs(a_over_r(P, M, R_tab, G_SI * MSUN_SI) - 27.098198) < 1e-5
    assert abs(a_over_r(P, M, R_9, G_SI * MSUN_SI) - 10.659489) < 1e-5
    assert abs(t14_hours(P, a_over_r(P, M, R_tab, G_SI * MSUN_SI), rp) - 2.648852) < 1e-5
    assert abs(t14_hours(P, a_over_r(P, M, R_9, G_SI * MSUN_SI), rp) - 6.742721) < 1e-5

    print("\n=== 3. Baseline, mass sensitivity, support, boundary & inclination controls ===")
    gm = G_SI * MSUN_SI
    aR_base = a_over_r(9.12, 1.0, r_eq9(1.0), gm)
    t_base = t14_hours(9.12, aR_base, 0.03)
    print(f"  Baseline M*=1.0, P=9.12 d, rp=0.03: a/R*={aR_base:.4f}, T14={t_base:.4f} h ({t_base*60/CAD_MIN:.2f} cadences)")
    dm = 0.10
    d_rp = ((1.0 + dm) ** 0.8 - 1.0) * 100.0
    d_ar = ((1.0 + dm) ** (1.0 / 3.0 - 0.8) - 1.0) * 100.0
    print(f"  +10% M* sensitivity via Eq.(9): Rp={d_rp:+.3f}%, a/R*={d_ar:+.3f}%")
    for m_test in (0.74, 0.76):
        lo, hi = (0.01, 0.05) if m_test < 0.75 else (0.01, 0.10)
        print(f"  Support check rp=0.08 at M*={m_test}: [{lo}, {hi}] -> in_support={lo <= 0.08 <= hi}")
    for m_b in (0.1, 1.0, 3.21):
        for p_b in (1.0, 37.5):
            ar_b = a_over_r(p_b, m_b, r_eq9(m_b), gm)
            tb = t14_hours(p_b, ar_b, 0.01)
            assert ar_b > 1.01
            print(f"  Boundary M*={m_b}, P={p_b}: a/R*={ar_b:.3f}, T14={tb:.3f} h, detached={ar_b > 1.01}")

    # Negative control: inclination i = 0 deg is face-on (no transit); limb grazing is i just below 90 deg
    ar_tab_val = a_over_r(P, M, R_tab, gm)
    try:
        t14_hours(P, ar_tab_val, rp, incl_deg=0.01)
        raise AssertionError("Expected no transit near i=0 deg")
    except ValueError as e:
        print(f"  Negative control (i=0.01 deg): {e}")
    i_grazing = math.degrees(math.acos(1.0 / ar_tab_val))
    print(f"  Grazing center b=1 for a/R*={ar_tab_val:.3f} occurs at i={i_grazing:.2f} deg (just below 90 deg)")

    print("\nALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
