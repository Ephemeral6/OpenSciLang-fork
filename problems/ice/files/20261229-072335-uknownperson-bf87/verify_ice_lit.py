"""Independent live API verification for ice/20261226-082525-gavinnull-4894.

Uses only public, unauthenticated REST APIs (OpenAlex, Europe PMC), public HTML pages
(Cambridge Cluster Database, Hartke TTM2-F page), and the repository's water.py tool.
Never bypasses HTTP 403/404 or CAPTCHAs; never commits third-party coordinates.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import tempfile
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

HEADERS = {"User-Agent": "OpenSciLang-Verify/1.0 (https://github.com/ai-native-research/OpenSciLang)"}


def fetch_text(url: str, timeout: int = 8):
    req = urllib.request.Request(url, headers=HEADERS)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.status, resp.read().decode("utf-8", errors="replace")
    except urllib.error.HTTPError as e:
        return e.code, ""
    except Exception as e:
        return f"ERR:{e}", ""


def reconstruct_abstract(inv_idx: dict | None) -> str:
    if not inv_idx:
        return ""
    pos_word = {}
    for word, positions in inv_idx.items():
        for p in positions:
            pos_word[p] = word
    return " ".join(pos_word[p] for p in sorted(pos_word))


def check_openalex_abstracts():
    print("=== 1. OpenAlex DOI metadata & quote verification ===")
    checks = [
        ("Takeuchi 2008", "10.1021/ci800238w", [
            "TIP4P clusters of 25, 28, 29, and 30 molecules",
            "failed to reproduce the previously reported global minimum of the n = 24 TIP4P cluster",
        ]),
        ("Kazachenko & Thakkar 2010", "10.1080/00268976.2010.496377", [
            "Clusters of 43, 46, and 48 water molecules appear to be significantly more stable",
            "clathrate-like structure with a coiled water heptamer in a cage",
        ]),
        ("Kazachenko & Thakkar 2013", "10.1063/1.4804399", [
            "n = 51 cluster",
            "exceptionally stable for all five potentials",
            "inner core",
        ]),
        ("Kazimirski & Buch 2003", "10.1021/jp0305436", [
            "n = 48 and 123, crystallinity was lost",
            "n = 293",
            "crystal core",
        ]),
        ("Buch et al. 2004", "10.1080/01442350412331316124", [
            "crystal core",
            "a few hundred",
            "compact-amorphous",
        ]),
        ("Bandow & Hartke 2006", "10.1021/jp060512l", [
            "may start to be competitive already at cluster sizes above n = 90",
        ]),
        ("Farrell & Wales 2014", "10.1021/jp4119666", [
            "rather patchy",
            "premature emergence of bulk-like structure",
        ]),
        ("Johnston & Molinero 2012", "10.1021/ja210878c", [
            "Gibbs",
        ]),
        ("Pradzynski et al. 2012", "10.1126/science.1225468", [
            "275",
            "onset of crystallization",
        ]),
        ("Buck et al. 2014", "10.1039/c3cp55185g", [
            "below n = 200 at higher temperatures",
            "above n = 400 at lower temperatures",
        ]),
        ("Moberg et al. 2019", "10.1073/pnas.1914254116", [
            "90",
        ]),
        ("Lanza 2023", "10.1039/d2cp05195h", []),
        ("Abella et al. 2023", "10.1021/acsnano.2c06077", [
            "5%",
        ]),
        ("Hartke 2024", "10.1039/d4cp00816b", [
            "contradicting results",
        ]),
        ("Hernandez-Rojas et al. 2026", "10.1063/5.0317247", [
            "including the global minimum itself",
        ]),
    ]
    # Batch all DOIs in one OpenAlex API call to minimize latency
    doi_filter = "|".join(f"https://doi.org/{doi}" for _, doi, _ in checks)
    batch_url = f"https://api.openalex.org/works?filter=doi:{urllib.parse.quote(doi_filter, safe=':|/')}&per-page=25&select=doi,title,publication_year,abstract_inverted_index"
    st, body = fetch_text(batch_url, timeout=10)
    by_doi = {}
    if st == 200:
        for w in json.loads(body).get("results", []):
            d_key = (w.get("doi") or "").lower().replace("https://doi.org/", "")
            by_doi[d_key] = w
        print(f"OpenAlex batch fetched {len(by_doi)}/{len(checks)} works (HTTP 200)")
    else:
        print(f"OpenAlex batch HTTP={st}")
    for label, doi, needles in checks:
        data = by_doi.get(doi.lower())
        if not data:
            print(f"[{label}] DOI={doi} NOT_IN_BATCH")
            continue
        title = data.get("title", "")
        year = data.get("publication_year", "")
        ab = reconstruct_abstract(data.get("abstract_inverted_index"))
        norm_ab = re.sub(r"\s+", " ", ab).replace("\u2013", "-").replace("\u2014", "-")
        norm_ab_plain = re.sub(r"<[^>]+>", "", norm_ab)
        print(f"[{label}] ({year}) title='{title[:85]}' ab_len={len(ab)}")
        for nd in needles:
            ok = nd.lower() in norm_ab_plain.lower()
            print(f"    quote '{nd[:55]}': {'MATCH' if ok else 'NOT_IN_OPENALEX_AB'}")
            if not ok and ab:
                print(f"      (snippet: {norm_ab_plain[:180]}...)")


def check_pmc_fulltext():
    print("\n=== 2. Europe PMC full-text verification (Moberg 2019 & Jordan 2019) ===")
    for label, pmcid, needles in [
        ("Moberg 2019", "PMC6900515", [
            "parallel evolutionary algorithm",
            "extremely rapidly freezing to the desired temperature",
            "equally stable within the error bars at T = 100 and 150 K",
            "upper limits for the onset size",
            "provided in electronic form upon request",
            "crystalline core with an amorphous surface layer",
            "between n",
            "140",
        ]),
        ("Jordan 2019", "PMC6900708", [
            "90 to 300",
        ]),
    ]:
        url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
        st, body = fetch_text(url, timeout=6)
        if st != 200:
            print(f"[{label}] {pmcid} HTTP={st}")
            continue
        # Strip XML tags to plain text
        txt = re.sub(r"<[^>]+>", " ", body)
        txt = re.sub(r"\s+", " ", txt)
        txt = txt.replace("&nbsp;", " ").replace("&#x2013;", "-").replace("&#x223c;", "~").replace("&#x2248;", "≈")
        print(f"[{label}] {pmcid} fullTextXML len={len(body)} plain_len={len(txt)}")
        for nd in needles:
            idx = txt.lower().find(nd.lower())
            if idx >= 0:
                print(f"    quote '{nd}': MATCH")
            else:
                print(f"    quote '{nd}': MISS")


def check_ccd_and_water_py():
    print("\n=== 3. CCD TIP4P page + water.py positive control ===")
    ccd_url = "https://www-wales.ch.cam.ac.uk/~wales/CCD/TIP4P-water.html"
    st, html = fetch_text(ccd_url)
    print(f"CCD TIP4P page HTTP={st} len={len(html)}")
    if st == 200:
        for pat in ["-872.98875", "-916.70743", "TIP4P-20", "TIP4P-21"]:
            print(f"  contains '{pat}': {pat in html}")
        # Check max cluster size linked in TIP4P-water.html
        nums = sorted({int(m) for m in re.findall(r"TIP4P-(\d+)\.xyz", html)})
        if nums:
            print(f"  TIP4P xyz links: min={nums[0]}, max={nums[-1]}, count={len(nums)}")
        # Check license words
        print(f"  license mention ('CC BY'|'GPL'|'MIT'|'license'): {bool(re.search(r'(?i)(cc\s*by|gpl|mit license|creative commons|licence|license)', html))}")

    with tempfile.TemporaryDirectory() as td:
        paths = []
        for n in (20, 21):
            xyz_url = f"https://www-wales.ch.cam.ac.uk/~wales/CCD/TIP4P/xyz/TIP4P-{n}.xyz"
            st, xyz = fetch_text(xyz_url)
            print(f"  download TIP4P-{n}.xyz HTTP={st} len={len(xyz)}")
            if st == 200 and xyz.strip():
                p = os.path.join(td, f"TIP4P-{n}.xyz")
                with open(p, "w", encoding="utf-8") as f:
                    f.write(xyz)
                paths.append(p)
        if paths:
            res = subprocess.run(
                [sys.executable, "problems/ice/tools/water.py", "check", *paths],
                capture_output=True, text=True, timeout=15
            )
            print(f"  water.py exit={res.returncode}")
            for line in res.stdout.strip().splitlines():
                # Redact temporary local directory path so output stays portable
                print(f"    {line.replace(td + os.sep, '')}")
            if res.stderr.strip():
                print(f"    STDERR: {res.stderr.strip()[:200]}")


def check_hartke_page():
    print("\n=== 4. Hartke group TTM2-F water clusters page ===")
    url = "https://ravel.pctc.uni-kiel.de/research-topics/ttm2-f-water-clusters/"
    st, html = fetch_text(url)
    print(f"Hartke page HTTP={st} len={len(html)}")
    if st == 200:
        print(f"  contains '-1629.658': {'-1629.658' in html}")
        nums = sorted({int(m) for m in re.findall(r"(?i)([a-z0-9_-]*?\d{1,3})\.xyz", html) if re.search(r"\d+$", m)})
        raw_xyz = re.findall(r'href="([^"]+\.xyz)"', html, flags=re.I)
        print(f"  total .xyz href links: {len(raw_xyz)}, sample={raw_xyz[:5]} ... {raw_xyz[-5:]}")
        print(f"  mentions '90' or '105' xyz link: {bool(re.search(r'(?:90|105)\.xyz', html))}")


def check_counterexample_searches():
    print("\n=== 5. OpenAlex counterexample searches (n > 55 TIP4P/TIP4P-2005/TIP4P-Ice/MB-pol global minima) ===")
    queries = [
        'TIP4P "global minimum" water cluster "60" OR "80" OR "100" OR "123"',
        '"TIP4P/2005" "global minima" water cluster',
        '"TIP4P/Ice" "global minimum" water cluster',
        '"MB-pol" "global minimum" water cluster',
    ]
    for q in queries:
        enc = urllib.parse.quote(q)
        url = f"https://api.openalex.org/works?search={enc}&per-page=5&select=title,publication_year,doi"
        st, body = fetch_text(url)
        print(f"  Query: {q} -> HTTP={st}")
        if st == 200:
            items = json.loads(body).get("results", [])
            for it in items:
                print(f"    ({it.get('publication_year')}) {(it.get('title') or '')[:90]} | {it.get('doi')}")


def check_lanza_unit_math():
    print("\n=== 6. Exact unit-conversion check on Lanza 2023 quote (0.1-0.5% vs 0.06-0.23 kcal/mol) ===")
    E_123_kj = -6028.1520
    kj_per_kcal = 4.184
    e_per_mol_kj = E_123_kj / 123.0
    e_per_mol_kcal = e_per_mol_kj / kj_per_kcal
    p_lo = abs(e_per_mol_kcal) * 0.001
    p_hi = abs(e_per_mol_kcal) * 0.005
    pct_lo = 0.06 / abs(e_per_mol_kcal) * 100.0
    pct_hi = 0.23 / abs(e_per_mol_kcal) * 100.0
    print(f"  E_123/123 = {e_per_mol_kj:.4f} kJ/mol = {e_per_mol_kcal:.4f} kcal/mol")
    print(f"  0.1-0.5% of |E/n| = {p_lo:.4f}-{p_hi:.4f} kcal/mol/mol (total {p_lo*123*kj_per_kcal:.2f}-{p_hi*123*kj_per_kcal:.2f} kJ/mol)")
    print(f"  0.06-0.23 kcal/mol/mol = {pct_lo:.2f}%-{pct_hi:.2f}% of |E/n| (total {0.06*123*kj_per_kcal:.2f}-{0.23*123*kj_per_kcal:.2f} kJ/mol)")


def main():
    check_openalex_abstracts()
    check_pmc_fulltext()
    check_ccd_and_water_py()
    check_hartke_page()
    check_counterexample_searches()
    check_lanza_unit_math()
    print("\nDONE")


if __name__ == "__main__":
    main()
