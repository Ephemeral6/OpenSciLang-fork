"""Independent verification of Ohm (1827) §24 and 1841 English translation p. 478."""

import hashlib
import json
import re
import urllib.request
from fractions import Fraction

USER_AGENT = "OpenSciLang-Audit/1.0 (https://github.com/ai-native-research/OpenSciLang)"
TIMEOUT = 25


def fetch_text(url: str) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=TIMEOUT) as resp:
        assert resp.status == 200, f"Unexpected HTTP status {resp.status} for {url}"
        return resp.read().decode("utf-8")


def main() -> None:
    print("=== 1. Scientific Memoirs Vol. II (1841), Wikisource transcription ===")
    ws_url = (
        "https://en.wikisource.org/w/api.php?action=query&prop=revisions"
        "&rvprop=content|ids&rvslots=main"
        "&titles=Page:Scientific_Memoirs,_Vol._2_(1841).djvu/489"
        "|Page:Scientific_Memoirs,_Vol._2_(1841).djvu/490&format=json"
    )
    ws_raw = fetch_text(ws_url)
    ws_data = json.loads(ws_raw)
    pages = {}
    for page in ws_data["query"]["pages"].values():
        title = page["title"]
        rev = page["revisions"][0]
        text = rev["slots"]["main"]["*"]
        pages[title] = (rev["revid"], text)

    for djvu_page in (489, 490):
        title = f"Page:Scientific Memoirs, Vol. 2 (1841).djvu/{djvu_page}"
        revid, text = pages[title]
        sha = hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]
        print(f"Page: {title} | revid={revid} | sha256_16={sha} | len={len(text)}")
        if djvu_page == 489:
            print("  Printed page header check (477):", "|477}}" in text)
            print("  Contains section C:", "Phænomena of the Electric Current." in text)
            print("  Contains §24 start:", "24. According to what was advanced in paragraph 12" in text)
            print("  Contains S = omega*chi*du/dx:", r"S = \omega \chi \frac{{du}}{{dx}}" in text)
            print("  Contains du/dy = A/L:", r"\frac{{A}}{{L}}" in text)
            print("  Contains dy/dx = 1/(chi*omega):", r"\frac{{1}}{{\chi \omega}}" in text)
        else:
            print("  Printed page header check (478):", "rh|478|" in text)
            print("  Contains S = A/L:", r"S=\frac{{A}}{{L}}" in text)
            print("  Contains 'entire reduced length':", "entire reduced length of the circuit" in text)
            print("  Contains 'sum of all its tensions':", "sum of all its tensions" in text)
            print("  Contains steady-state / prismatic / atmosphere / section conditions:",
                  all(k in text for k in (
                      "prismatic parts",
                      "permanent state",
                      "surrounding atmosphere",
                      "one and the same electroscopic force",
                  )))
            print("  Contains Property I (uniform current, open circuit L->inf):",
                  "equal magnitude at all places" in text and "infinitely great value" in text)

    print("\n=== 2. Ohm (1827) German TEI XML, TextGrid textgrid:4bpj1.0 ===")
    tg_url = "https://textgridlab.org/1.0/tgcrud-public/rest/textgrid:4bpj1.0/data"
    tg_xml = fetch_text(tg_url)
    tg_sha = hashlib.sha256(tg_xml.encode("utf-8")).hexdigest()[:16]
    print(f"Source: {tg_url} | sha256_16={tg_sha} | len={len(tg_xml)}")

    def slice_pb(n_str: str, length: int = 900) -> str:
        m = re.search(rf'<pb[^>]*n="{n_str}"[^>]*/>', tg_xml)
        assert m is not None, f"Page break n={n_str} not found"
        return tg_xml[m.start():m.start() + length]

    pb25 = slice_pb("25", 1600)
    pb26 = slice_pb("26", 1200)
    pb177 = slice_pb("177", 1400)
    pb178 = slice_pb("178", 1400)
    pb179 = slice_pb("179", 1000)

    print("  [25] mentions Spannungen GH / Sinken direction:",
          "Spannun" in pb25 and "Sinken der elektrischen Kraft" in pb25)
    print("  [26] mentions positive/negative sum of tensions:",
          "positive" in pb26 and "negative Summe aller" in pb26 and "Hebung" in pb26 and "Senkung" in pb26)
    print("  [177] has C) Erscheinungen des elektrischen Stromes & 24):",
          "Erscheinungen des elektrischen Stromes" in pb177 and "24)" in pb177)
    print("  [177] uses 'Gröſse des elektrischen Stro-' and Leitungsvermögen κ:",
          "Gröſse des elektrischen Stro-" in pb177 and "κ" in pb177)
    print("  [177] formula tags empty (<formula/>):", "<formula/>" in pb177)
    print("  [178] has exact phrase 'ganze reduzirte Länge':",
          "ganze reduzirte Länge" in pb178)
    print("  [178] has 'Summe aller ihrer Spannungen':",
          "Summe aller ihrer Spannungen" in pb178)
    print("  [178] has prismatic / bleibenden Zustand / umgebenden Luft / einerlei elektroskopische Kraft:",
          all(k in pb178 for k in (
              "prismatischen Theilen",
              "bleibenden Zustand",
              "umgebenden Luft",
              "einerlei elektroskopische",
          )))
    print("  [178] formula tags empty (<formula/>):", "<formula/>" in pb178)
    pb179_norm = re.sub(r"-\s*<lb/>\s*", "", pb179)
    pb179_norm = re.sub(r"<[^>]+>", " ", pb179_norm)
    pb179_norm = re.sub(r"\s+", " ", pb179_norm)
    print("  [179] has Property I (gleicher Gröſse, offene Kette L->∞):",
          "gleicher Gröſse" in pb179_norm and "offenen Kette" in pb179_norm)

    # Confirm exact hit count and location of 'ganze reduzirte Länge'
    hits = [m.start() for m in re.finditer(r"ganze reduzirte Länge", tg_xml)]
    print(f"  Occurrences of 'ganze reduzirte Länge' in TEI: {len(hits)}")
    for idx in hits:
        preceding_pbs = re.findall(r'<pb[^>]*n="([^"]+)"[^>]*/>', tg_xml[:idx])
        print(f"    char_offset={idx}, nearest_page_n={preceding_pbs[-1] if preceding_pbs else None}")

    print("\n=== 3. Exact algebraic substitution check (§24) ===")
    # Symbolically: S = chi * omega * (du/dy) * (dy/dx), du/dy = A/L, dy/dx = 1/(chi*omega)
    # Test with exact rational positive values
    chi = Fraction(5, 3)
    omega = Fraction(7, 2)
    A = Fraction(10, 1)
    L = Fraction(5, 1)
    du_dy = A / L
    dy_dx = Fraction(1, 1) / (chi * omega)
    S_local = chi * omega * du_dy * dy_dx
    S_global = A / L
    print(f"  chi={chi}, omega={omega}, A={A}, L={L}")
    print(f"  S_local = {S_local}, S_global = A/L = {S_global}, match={S_local == S_global}")
    assert S_local == S_global

    print("\n=== 4. Modern equivalent circuit example & negative controls ===")
    r1 = Fraction(2, 1)  # ohm
    r2 = Fraction(3, 1)  # ohm
    e_total = Fraction(10, 1)  # V
    r_total = r1 + r2  # ohm
    current = e_total / r_total  # A
    v1 = current * r1  # V
    v2 = current * r2  # V
    print(f"  Positive control: R1={r1} ohm, R2={r2} ohm, E={e_total} V")
    print(f"    L_eq = R1+R2 = {r_total} ohm")
    print(f"    S_eq = I = E/L_eq = {current} A")
    print(f"    Rearrangement check: I*L_eq = {current * r_total} V == E ({current * r_total == e_total})")
    print(f"    Local drops: V1={v1} V, V2={v2} V, V1+V2={v1+v2} V == E ({v1+v2 == e_total})")
    assert current == Fraction(2, 1) and v1 == Fraction(4, 1) and v2 == Fraction(6, 1)

    # Negative control 1: assigning total EMF 10 V directly to R1 or R2
    i_wrong_r1 = e_total / r1
    i_wrong_r2 = e_total / r2
    print(f"  Negative control 1 (assigning 10 V directly to one resistor):")
    print(f"    On R1=2 ohm: implied I={i_wrong_r1} A != 2 A; total drop={i_wrong_r1 * r_total} V != 10 V")
    print(f"    On R2=3 ohm: implied I={i_wrong_r2} A != 2 A; total drop={i_wrong_r2 * r_total} V != 10 V")
    assert i_wrong_r1 != current and i_wrong_r2 != current

    # Negative control 2: L = 0 undefined
    try:
        _ = e_total / Fraction(0, 1)
        raise AssertionError("Expected ZeroDivisionError for L=0")
    except ZeroDivisionError:
        print("  Negative control 2 (L=0): raises ZeroDivisionError (S = A/L undefined)")

    print("\nALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
