"""Independent check of record 20261226-102005-gavinnull-44cf.

Usage:  python check_44cf.py PMC6197663.xml PMC6806575.xml PMC12752881.xml
The three files are the Europe PMC full-text XML
(https://www.ebi.ac.uk/europepmc/webservices/rest/<PMCID>/fullTextXML).
Standard library only. Runs positive controls on the real text and
negative controls (error injection) on altered copies held in memory.
"""
import re
import sys


def plain(xml):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xml))


def pct(n, d):
    return round(100.0 * n / d, 2)


def table1(xml):
    """Return list of (label, n, printed_pct) from Table 1 of the 2018 paper."""
    w = re.search(r'<table-wrap id="pone\.0206148\.t001".*?</table-wrap>', xml, re.S).group(0)
    out = []
    for r in re.findall(r"<tr>(.*?)</tr>", w, re.S):
        cells = [plain(c).strip() for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", r, re.S)]
        for i in range(0, len(cells) - 1, 2):
            m = re.fullmatch(r"(\d+)\((\d+\.\d+)\)", cells[i + 1].replace(" ", ""))
            if m:
                out.append((cells[i], int(m.group(1)), float(m.group(2))))
    return out


GROUPS = {
    "Gender": ["Female", "Male"],
    "Marital": ["Divorced", "Married", "Single", "Widowed"],
    "Extent": ["Distant Metastasis", "Localised", "Regional"],
    "Laterality": ["Bilateral Involve", "Left", "Paired site, late", "Right"],
    "Grade": ["Grade I (Well diff)", "Grade II (Mod diff)", "Grade III (Poor diff)",
              "Grade IV (Undiff Anaplastic)"],
    "Topography": ["Nipple", "Central portion of breast", "Upper-inner quadrant of breast",
                   "Lower-inner quadrant of breast", "Upper-outer quadrant of breast",
                   "Lower-outer quadrant of breast", "Axillary tail of breast",
                   "Overl. lesion of breast", "Breast, NOS"],
}


def check_source(xml, deaths=708, patients=5411):
    """Return list of (name, ok, detail)."""
    t = plain(xml)
    res = []
    # 1. denominator is a count of patient records (methods)
    m = re.search(r"eliminating ([\d,]+) patients records\. The remaining ([\d,]+) patient records were used", t)
    tot = re.search(r"information on ([\d,]+) patients with cancer", t)
    if m and tot:
        a, b, c = (int(x.replace(",", "")) for x in (tot.group(1), m.group(1), m.group(2)))
        res.append(("methods: total - excluded = analysed patients", a - b == c == patients,
                    f"{a} - {b} = {a-b}; text says {c}; expected {patients}"))
    else:
        res.append(("methods: analysed-patient sentence found", False, "not found"))
    # 2. 13.08% = deaths / patients
    m = re.search(r"Out of ([\d,]+) patients, (\d+) \((\d+\.\d+)%\) deaths", t)
    if m:
        d, n, p = int(m.group(1).replace(",", "")), int(m.group(2)), float(m.group(3))
        res.append(("abstract: n/d rounds to printed %", pct(n, d) == p and d == patients and n == deaths,
                    f"{n}/{d} = {100*n/d:.4f}% -> {pct(n,d)}; printed {p}"))
    else:
        res.append(("abstract sentence found", False, "not found"))
    # 3. censoring definition: other-cause deaths are censored inside the 5,411
    res.append(("outcome: other-cause deaths censored",
                "died from other diseases were censored" in t, "phrase search"))
    # 4. Table 1: every block sums to 708 and pct = n/708
    rows = {lab: (n, p) for lab, n, p in table1(xml)}
    for g, labs in GROUPS.items():
        s = sum(rows[l][0] for l in labs)
        bad = [l for l in labs if abs(pct(rows[l][0], deaths) - rows[l][1]) > 0.0101]
        off = [f"{l}: {rows[l][0]}/{deaths}={100*rows[l][0]/deaths:.4f} printed {rows[l][1]}"
               for l in labs if pct(rows[l][0], deaths) != rows[l][1]]
        res.append((f"table1 {g}: sum={s}, pct = n/{deaths} within 0.01", s == deaths and not bad,
                    f"sum {s} (expect {deaths}); off by >0.01: {bad}; last-digit differences: {off}"))
    # 5. regional shares use patients as denominator
    for n, p in ((1432, 26.46), (1101, 20.35), (9, 0.17)):
        ok = f"{n:,} ({p}%)" in t or f"{n} ({p}%)" in t
        res.append((f"region {n}/{patients}", ok and pct(n, patients) == p,
                    f"{n}/{patients} = {pct(n, patients)}; printed {p}; found={ok}"))
    return res


def regional_extent(xml):
    t = plain(xml)
    pat = (r"Riyadh accounted for (\d+) breast cancer deaths, including (\d+) categorized as distant "
           r"metastasis and (\d+) as regional\. Similarly, out of (\d+) deaths in Makkah, (\d+) were "
           r"classified as distant metastasis and (\d+) as regional\. Out of (\d+) deaths in the eastern "
           r"region, (\d+) were classified as distant metastasis and (\d+) as regional")
    m = re.search(pat, t)
    v = list(map(int, m.groups()))
    loc = [v[0] - v[1] - v[2], v[3] - v[4] - v[5], v[6] - v[7] - v[8]]
    return v, loc


def citing(xml, rid_expected_doi):
    """Find the 13.08% sentence and resolve its cited references."""
    t = xml
    i = t.find("13.08")
    s0 = t.rfind("<p", 0, i)
    seg = t[s0:t.find("</p>", i)]
    sent = plain(seg)
    j = sent.find("13.08")
    a = sent.rfind(". ", 0, j)
    b = sent.find("]", j)
    sentence = sent[a + 2:b + 1].strip()
    rids = re.findall(r'<xref rid="([^"]+)" ref-type="bibr"', t[i:t.find("</p>", i)][:400])
    refs = {}
    for rid in rids:
        m = re.search(r'<ref id="%s"[^>]*>(.*?)</ref>' % re.escape(rid), t, re.S)
        refs[rid] = plain(m.group(1)).strip()
    hit = any(rid_expected_doi in r for r in refs.values())
    return sentence, refs, hit


def main(p18, p19, p25):
    src = open(p18, encoding="utf-8").read()
    c19 = open(p19, encoding="utf-8").read()
    c25 = open(p25, encoding="utf-8").read()
    doi = "10.1371/journal.pone.0206148"
    print("== Positive control: real 2018 source ==")
    allok = True
    for name, ok, det in check_source(src):
        allok &= ok
        print(("PASS " if ok else "FAIL ") + name + " | " + det)
    print("ALL PASS" if allok else "SOME FAIL")

    v, loc = regional_extent(src)
    print("\n== Side check: regional deaths by extent (results text) ==")
    print("Riyadh/Makkah/Eastern deaths:", v[0], v[3], v[6])
    print("implied localised (deaths - distant - regional):", loc, "sum", sum(loc))
    rows = {lab: n for lab, n, _ in table1(src)}
    print("Table 1 localised total:", rows["Localised"],
          "-> consistent" if sum(loc) <= rows["Localised"] else "-> INCONSISTENT (implied > total)")

    print("\n== Citing papers ==")
    for lab, x, key in (("2019 BMC Womens Health", c19, "of all deaths"),
                        ("2025 Int J Breast Cancer", c25, "of all cancer")):
        s, refs, hit = citing(x, doi)
        print(lab, "| sentence:", s)
        for k, r in refs.items():
            print("   ref", k, ":", r[:160])
        print("   cites 2018 paper:", hit, "| wording contains", repr(key), ":", key in s)
    t = plain(src)
    print("\n== 2019 wording '98% ... women and 12% in men' vs source ==")
    print("source abstract:", re.search(r"Of those, 12 \(1\.69%\) were men", t) is not None,
          "| 12/708 =", pct(12, 708), "% | 696/708 =", pct(696, 708), "% | 8,172/8,312 =", pct(8172, 8312), "%")

    print("\n== Negative controls (error injection, must FAIL) ==")
    inj = {
        "denominator 5,411 -> 8,312 in abstract":
            src.replace("Out of 5,411 patients, 708", "Out of 8,312 patients, 708"),
        "deaths 708 -> 780 in abstract":
            src.replace("patients, 708 (13.08%)", "patients, 780 (13.08%)"),
        "remaining records 5,411 -> 5,111":
            src.replace("The remaining 5,411 patient records", "The remaining 5,111 patient records"),
        "Table 1 Married 582 -> 528":
            src.replace("582(82.20)", "528(82.20)"),
        "Table 1 Localised pct 12.15 -> 15.12":
            src.replace("86(12.15)", "86(15.12)"),
        "censoring phrase removed":
            src.replace("died from other diseases were censored", "died were censored"),
    }
    caught = 0
    for name, x in inj.items():
        fails = [n for n, ok, _ in check_source(x) if not ok]
        caught += bool(fails)
        print(("CAUGHT " if fails else "MISSED ") + name + " | failing checks: " + "; ".join(fails))
    print(f"negative controls caught: {caught}/{len(inj)}")
    # wording control: a citing sentence reworded correctly must not match "of all cancer"
    s, _, _ = citing(c25.replace("of all cancer\u2010related deaths", "of breast cancer patients"), doi)
    print("reworded 2025 sentence still says 'of all cancer':", "of all cancer" in s, "(expect False)")


if __name__ == "__main__":
    main(*sys.argv[1:4])
