#!/usr/bin/env python3
"""Independent primary-source verification of pool/legacy-4c48e64db1af
(Adams et al., 2026, GMD 19, 5305-5341; Zenodo 10.5281/zenodo.18085456;
upstream MetOffice/socrates um13.7).

Read-only fetch of metadata, JATS XML, and small upstream Fortran files.
Does NOT download the 125 MB tar.xz or execute any author code.
"""
import hashlib, json, math, re, sys, time
import requests


def sha16(b):
    return hashlib.sha256(b).hexdigest()[:16]


def main():
    t0 = time.time()
    # 1. Crossref metadata
    r_cr = requests.get("https://api.crossref.org/works/10.5194/gmd-19-5305-2026", timeout=30)
    if r_cr.status_code == 200:
        msg = r_cr.json()["message"]
        print(f"CROSSREF: status=200 update-to={msg.get('update-to')} updated-by={msg.get('updated-by')} pages={msg.get('page')}")
    else:
        print(f"CROSSREF: status={r_cr.status_code}")

    # 2. Zenodo metadata API (no 125 MB download)
    r_z = requests.get("https://zenodo.org/api/records/18085456", timeout=30)
    print(f"ZENODO_META: status={r_z.status_code}")
    if r_z.status_code == 200:
        zd = r_z.json()
        print(f"  conceptdoi={zd.get('conceptdoi')} doi={zd.get('doi')} created={zd.get('created')}")
        for fl in zd.get("files", []):
            print(f"  file: key={fl.get('key')} size={fl.get('size')} checksum={fl.get('checksum')}")

    # 3. Copernicus official JATS XML
    r_xml = requests.get("https://gmd.copernicus.org/articles/19/5305/2026/gmd-19-5305-2026.xml", timeout=30)
    print(f"\nXML: status={r_xml.status_code} bytes={len(r_xml.content)} sha256={sha16(r_xml.content)}")
    if r_xml.status_code == 200:
        xt = r_xml.content.decode("utf-8", errors="replace")
        plain = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xt))
        plain = plain.replace("&#x2009;", " ").replace("&thinsp;", " ").replace("&minus;", "−").replace("&ndash;", "–")

        def grab(lbl, pat, pre=20, post=100):
            m = re.search(pat, plain, flags=re.I)
            if not m:
                print(f"  XML[{lbl}]: NOT FOUND")
                return
            print(f"  XML[{lbl}]: {plain[max(0, m.start()-pre):min(len(plain), m.end()+post)]}")

        grab("C4_Fig13_002AU", r"0\.02 AU was selected.{0,90}1365", 40, 40)
        grab("C6_PAN_polyacrylonitrile", r"Polyacrylonitrile.{0,80}", 30, 40)
        grab("C6_PAN_TableA1", r"CH 3 C\(O\)OO.{0,80}NO 3", 30, 60)
        grab("C6_Fig25_C2H2", r"C 2 H 6.{0,30}C 2 H 2.{0,30}H 2", 30, 40)
        grab("C2_CH3_215.5", r"one band centred on 215\.5", 50, 40)
        grab("C2_OCS_qy1", r"OCS.{0,120}quantum yield of 1 for all wavelengths", 10, 40)
        grab("C3_NO_unity", r"quantum yield of unity.{0,60}", 50, 40)
        grab("C6_layers_42", r"taking the total to 42", 50, 40)
        grab("C6_pe_O2_only", r"only required for O 2", 50, 60)
        grab("C5_zenodo", r"15941222.{0,160}produce the plots", 40, 40)

    # 4. Upstream MetOffice/socrates um13.7 source verification
    print("\nUPSTREAM_SOCRATES_UM13.7:")
    for key, path in (
        ("gas_list_pcf", "src/radiance_core/gas_list_pcf.F90"),
        ("finalise_photol", "src/radiance_core/finalise_photol_incr_mod.F90"),
    ):
        url = f"https://raw.githubusercontent.com/MetOffice/socrates/um13.7/{path}"
        r = requests.get(url, timeout=30)
        print(f"  {key}: status={r.status_code} bytes={len(r.content)} sha256={sha16(r.content)}")
        if r.status_code == 200:
            ls = r.text.splitlines()
            for i, l in enumerate(ls, 1):
                if key == "gas_list_pcf" and ("IP_no3" in l and "molar_weight" in l or "IP_ch3" in l and "threshold" in l):
                    print(f"    L{i}: {l.strip()}")
                if key == "finalise_photol" and "molar_weight" in l:
                    print(f"    L{i}: {l.strip()}")

    # 5. Independent algebraic & radiative-transfer checks
    print("\nALGEBRAIC_CHECKS:")
    # P1: AMU * N_A
    amu_na = 1.660531e-27 * 6.022045e23
    print(f"  P1 AMU*N_A={amu_na:.10e} kg/mol (vs 1e-3: {(amu_na/1e-3-1)*100:+.5f}%)")
    # P2: H2O2_1.qy midpoint step at (193+230)/2 = 211.5 nm, wavenumber-avg over [211, 212] nm
    l1, l2, lmid = 211e-9, 212e-9, 211.5e-9
    q_h2o2 = (0.85 * (1/l1 - 1/lmid) + 1.0 * (1/lmid - 1/l2)) / (1/l1 - 1/l2)
    print(f"  P2 H2O2 [211,212] nm wavenumber-avg QY={q_h2o2:.10f} (archived: 0.9248226950)")
    # C1: make_block_20 midpoint boundary for 121.0 nm -> (121+122)/2 = 121.500 nm (misses Ly-a 121.567 nm!)
    print(f"  C1 midpoint upper bound of 121.0 nm bin = {(121.0+122.0)/2:.3f} nm (< Ly-a 121.567 nm)")
    # C2: OCS_1.qy upper extrapolation 1.5*254 - 0.5*220 = 271.0 nm
    print(f"  C2 OCS_1.qy upper cutoff = {1.5*254.0 - 0.5*220.0:.1f} nm (zeros Block 5 bands 272-293 nm)")
    # C4: Inverse-square law for ProxCen S(1 AU)=2.177700 W/m^2
    s1 = 2.177700
    s002 = s1 / (0.02 ** 2)
    a_1365 = math.sqrt(s1 / 1365.0)
    print(f"  C4 ProxCen S(0.02 AU)={s002:.2f} W/m^2 ({s002/1365:.4f}x of 1365; S/4={s002/4:.2f} W/m^2), exact a(1365)={a_1365:.5f} AU")
    # C4 Wien-tail amplification: +5% Teff at 3042 K, 300 nm
    h, c, k = 6.626176e-34, 2.9979245e8, 1.380662e-23
    def planck(wl, T):
        return 2 * h * c * c / (wl ** 5 * math.expm1(h * c / (wl * k * T)))
    b_ratio = planck(300e-9, 3042 * 1.05) / planck(300e-9, 3042)
    print(f"  C4 Wien-tail +5% Teff at 3042 K, 300 nm: x={h*c/(300e-9*k*3042):.3f}, B_ratio={b_ratio:.4f} ({(b_ratio-1)*100:+.2f}%)")
    # C4 coupled O3 feedback (check tau=2.0 scaling if J ~ exp(-tau*sqrt(S/S0))? Test analytical value)
    # In Chapman eq: [O3] ~ sqrt(S) -> tau = tau0 * sqrt(S/S0) -> J_O3(2*S) / J_O3(S) = 2 * exp(-tau0*(sqrt(2)-1))
    print(f"  C4 Chapman O3 feedback (2x S, tau0=2.0): 2*exp(-2*(sqrt(2)-1))={2*math.exp(-2*(math.sqrt(2)-1)):.4f}x")
    # C6 molar weight errors
    print(f"  C6 NO3: 63.0128 vs 62.0049 = {(63.0128/62.0049-1)*100:+.4f}%; N2O4: 91.0110 vs 92.0110 = {(91.0110/92.0110-1)*100:+.4f}%")
    print(f"  TOTAL_TIME: {time.time()-t0:.2f}s")


if __name__ == "__main__":
    for s in (sys.stdout, sys.stderr):
        s.reconfigure(encoding="utf-8")
    main()
