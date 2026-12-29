"""Independent live-source verification script for OpenSciLang record legacy-65c586723242
(Mhd Noor et al. 2026 Energies 19(10), 2441; Yakubu et al. 2024; Kopecek & Libal 2021).

Checks public metadata / Europe PMC / OpenAlex APIs (without bypassing any HTTP 403 wall)
and independently recomputes all exact Fraction arithmetic for the bifacial PV example.
Single-threaded standard-library Python only.
"""
from fractions import Fraction as F
import json
import re
import urllib.request
import urllib.error

UA = "OpenSciLang-Verifier/1.0"


def fetch_json(url, timeout=25):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))


def fetch_text(url, timeout=25):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")


def reconstruct_openalex_abstract(inv):
    if not inv:
        return ""
    pos = {}
    for word, idxs in inv.items():
        for i in idxs:
            pos[i] = word
    return " ".join(pos[i] for i in sorted(pos))


def main():
    print("=== 1. Public Literature Verification (OpenAlex / Crossref / Europe PMC) ===")
    # [120] Yakubu et al. 2024 (10.1049/tje2.12421)
    try:
        oa = fetch_json("https://api.openalex.org/works/W4401517163")
        abs_120 = reconstruct_openalex_abstract(oa.get("abstract_inverted_index"))
        print(f"  [120] OpenAlex W4401517163: doi={oa.get('doi')} | year={oa.get('publication_year')} | title={oa.get('title')!r}")
        for q in [
            "Under optimum conditions, bifacial modules offer up to 30% more energy than conventional modules.",
            "Increasing ground reflectance (albedo) to 0.5 can further enhance the bifacial gain worldwide.",
        ]:
            print(f"    exact quote present ({q[:35]}...): {q in abs_120}")
    except Exception as e:
        print(f"  [120] OpenAlex ERR: {type(e).__name__}: {e}")

    try:
        cr120 = fetch_json("https://api.crossref.org/works/10.1049/tje2.12421")["message"]
        lics = [(l.get("URL"), l.get("content-version")) for l in cr120.get("license", [])]
        print(f"  [120] Crossref licenses: {lics}")
    except Exception as e:
        print(f"  [120] Crossref ERR: {type(e).__name__}: {e}")

    # Mhd Noor et al. 2026 (10.3390/en19102441) via Europe PMC / Crossref / OpenAlex
    for label, doi in [
        ("Review 2026", "10.3390/en19102441"),
        ("[124] Kopecek & Libal 2021", "10.3390/en14082076"),
    ]:
        try:
            cr = fetch_json(f"https://api.crossref.org/works/{doi}")["message"]
            t = (cr.get("title") or [""])[0]
            vol = cr.get("volume", "")
            iss = cr.get("issue", "")
            page = cr.get("page", "")
            print(f"  {label} Crossref: vol={vol}({iss}), page={page}, title={t[:65]!r}")
        except Exception as e:
            print(f"  {label} Crossref ERR: {type(e).__name__}: {e}")
        try:
            ep = fetch_json(f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:{doi}&format=json&resultType=core")
            res = ep.get("resultList", {}).get("result", [])
            if res:
                r = res[0]
                ab = r.get("abstractText", "")
                print(f"  {label} EuropePMC: pmcid={r.get('pmcid','')} | pmid={r.get('pmid','')} | abs_len={len(ab)}")
                if "2076" in doi:
                    for q in [
                        "gains in annual energy yield of up to 30% can be expected compared to the monofacial equivalent",
                        "energy yield increases of more than 40% can be expected compared to fixed tilt monofacial installations",
                    ]:
                        print(f"    [124] abs quote ({q[:40]}...): {q in ab}")
            else:
                print(f"  {label} EuropePMC: NOT INDEXED")
        except Exception as e:
            print(f"  {label} EuropePMC ERR: {type(e).__name__}: {e}")
        try:
            oa2 = fetch_json(f"https://api.openalex.org/works/https://doi.org/{doi}")
            ab2 = reconstruct_openalex_abstract(oa2.get("abstract_inverted_index"))
            print(f"  {label} OpenAlex: id={oa2.get('id')} | oa_status={oa2.get('open_access',{}).get('oa_status')} | abs_len={len(ab2)}")
            if "2076" in doi and ab2:
                for q in [
                    "gains in annual energy yield of up to 30% can be expected compared to the monofacial equivalent",
                    "energy yield increases of more than 40% can be expected compared to fixed tilt monofacial installations",
                ]:
                    print(f"    [124] OA abs quote ({q[:40]}...): {q in ab2}")
        except Exception as e:
            print(f"  {label} OpenAlex ERR: {type(e).__name__}: {e}")

    # Direct mdpi-res XML check (only if 200; do NOT bypass any 403)
    for label, url in [
        ("Review 2026 mdpi-res XML", "https://mdpi-res.com/d_attachment/energies/energies-19-02441/article_deploy/energies-19-02441.xml"),
        ("[124] mdpi-res XML", "https://mdpi-res.com/d_attachment/energies/energies-14-02076/article_deploy/energies-14-02076.xml"),
    ]:
        try:
            xml = fetch_text(url, timeout=20)
            print(f"  {label}: HTTP 200, len={len(xml)}")
            if "19-02441" in url:
                for q in [
                    "under standard conditions",
                    "efficiency levels up to 30% greater",
                    "can exceed 30% with tracking",
                    "Adjusting to Demand",
                    "Higher initial investment for panels",
                    "Standard energy output based on rated peak power",
                ]:
                    print(f"    found ({q[:40]}): {q in xml}")
                print(f"    <math count: {xml.count('<math')}")
            else:
                q23 = "bottom module edge installed &gt;0.5 m from the ground" if "&gt;0.5" in xml else "bottom module edge installed >0.5 m from the ground"
                print(f"    [124] §2.3 >0.5 m found: {'>0.5 m from the ground' in xml or '&gt;0.5 m from the ground' in xml}")
                print(f"    [124] §2.3 fresh snow found: {'fresh snow' in xml}")
        except Exception as e:
            print(f"  {label}: {type(e).__name__}: {e}")

    print("\n=== 2. Independent Exact Fraction Verification (Bifacial Example) ===")
    eta_f, phi, area = F(1, 5), F(4, 5), F(2)

    def gf(t):
        return max(F(0), F(1000) * (1 - abs(t - 12) / F(6)))

    def gr(t):
        return F(150) - F(1, 10) * gf(t) if 6 <= t <= 18 else F(0)

    def pwr(t, bif):
        return eta_f * area * (gf(t) + (phi * gr(t) if bif else 0))

    def grid(dt):
        return [dt * k for k in range(int(F(24) / dt) + 1)]

    def e_rect(dt, bif):
        return sum(pwr(t, bif) * dt for t in grid(dt)[:-1])

    def e_trap(dt, bif):
        ts = grid(dt)
        return sum((pwr(a, bif) + pwr(b, bif)) / 2 * dt for a, b in zip(ts, ts[1:]))

    hrs = [t for t in grid(F(1)) if gf(t) > 0]
    inst = [phi * gr(t) / gf(t) for t in hrs]
    print(f"  hourly G_f>0 count={len(hrs)}, min BG_P={min(inst)} ({float(min(inst)):.6f}), max BG_P={max(inst)} ({float(max(inst)):.6f})")
    print(f"  unweighted mean BG_P={sum(inst)/len(inst)} ({float(sum(inst)/len(inst)):.6f})")
    t630 = F(13, 2)
    print(f"  t=6.5 h: G_f={gf(t630)}, G_r={gr(t630)}, BG_P={phi*gr(t630)/gf(t630)} ({float(phi*gr(t630)/gf(t630)):.6f})")
    h_f = F(1000) * 12 / 2
    h_r = F(150) * 12 - F(1, 10) * h_f
    e_bi_exact = eta_f * area * (h_f + phi * h_r)
    e_mo_exact = eta_f * area * h_f
    print(f"  exact H_f={h_f}, H_r={h_r}, BG_E={phi*h_r/h_f} ({float(phi*h_r/h_f):.6f}), E_bi={e_bi_exact} Wh, E_mo={e_mo_exact} Wh, check E_bi/E_mo-1={e_bi_exact/e_mo_exact-1}")
    for dt in (F(1), F(1, 2), F(1, 4)):
        er, et = e_rect(dt, True), e_trap(dt, True)
        bge = e_trap(dt, True) / e_trap(dt, False) - 1
        print(f"  dt={dt} h: E_rect={er} Wh, E_trap={et} Wh, BG_E_trap={bge} ({float(bge):.6f})")
    raw_15 = sum(pwr(t, True) for t in grid(F(1, 4))[:-1])
    print(f"  15-min sum without *dt={raw_15} (ratio={raw_15/e_rect(F(1,4), True)}x)")
    p12 = pwr(F(12), True)
    print(f"  noon P={p12} W; eta_f_only={p12/(area*gf(12))} (rel {p12/(area*gf(12))/eta_f-1}); eta_tot={p12/(area*(gf(12)+gr(12)))} (rel {p12/(area*(gf(12)+gr(12)))/eta_f-1}); eta_2faces={p12/(2*area*gf(12))}")
    print(f"  required G_r/G_f for BG_P=30% at phi=4/5: {F(3,10)/phi} ({float(F(3,10)/phi):.6f})")


if __name__ == "__main__":
    main()
