"""Independent live-source verification script for OpenSciLang record legacy-c1f7bc387921
(Claude Conjectures Genome Gazing #22 / Yoon et al. 2026).

Queries NCBI Datasets v2, ENA Portal API, NCBI SRA E-utilities, and Europe PMC API
(including fullTextXML term checks for the 4 OA PMC papers), and verifies exact
Fraction and small-sample statistical calculations independently.
Single-threaded standard-library Python only.
"""
from collections import Counter
from fractions import Fraction
import json
import math
import re
import urllib.request

UA = "OpenSciLang-Verifier/1.0"


def fetch_json(url, timeout=25):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))


def fetch_text(url, timeout=30):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")


def pearson_r(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    return sxy / math.sqrt(sxx * syy)


def t_p_small_df(t_stat, df):
    t = abs(t_stat)
    if df == 1:
        return 1.0 - 2.0 * math.atan(t) / math.pi
    if df == 2:
        return 1.0 - t / math.sqrt(t * t + 2.0)
    raise ValueError(df)


def wilson_ci(k, n, z=1.959963984540054):
    p = k / n
    d = 1.0 + z * z / n
    c = (p + z * z / (2.0 * n)) / d
    h = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / d
    return c - h, c + h


def main():
    print("=== 1. NCBI Datasets v2 (14 chondrichthyan + 3 jawless assemblies) ===")
    accs = [
        "GCF_020745735.1", "GCA_020745765.1", "GCF_036365525.1", "GCA_036365495.1",
        "GCF_030144855.1", "GCA_030144785.1", "GCA_037043375.1", "GCF_030684315.1",
        "GCF_047496885.1", "GCF_048418815.1", "GCA_054367945.1", "GCF_028641065.1",
        "GCF_018977255.1", "GCA_052327205.1",
        "GCA_035128595.1", "GCA_046128765.1", "GCF_015708825.1",
    ]
    ds = fetch_json("https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/" + ",".join(accs) + "/dataset_report", timeout=30)
    reports = ds.get("reports", [])
    print(f"  total_count={ds.get('total_count')}, returned={len(reports)}")
    found, bs_by_sp, dates = set(), [], []
    for rep in reports:
        acc = rep.get("accession", "")
        found.add(acc)
        org = rep.get("organism", {}).get("organism_name", "")
        info = rep.get("assembly_info", {})
        bs = info.get("biosample", {}).get("accession", "")
        rdate = info.get("release_date", "")
        atype = info.get("assembly_type", "")
        level = info.get("assembly_level", "")
        tlen = rep.get("assembly_stats", {}).get("total_sequence_length", "")
        print(f"  {acc} | {org} | {bs} | {rdate} | {atype} | {level} | {tlen} bp")
        if acc in accs[:14]:
            bs_by_sp.append((acc, org, bs))
            dates.append(rdate)
    bs_cnt = Counter(bs for _, _, bs in bs_by_sp)
    print(f"  missing={sorted(set(accs) - found)}")
    print(f"  chondrichthyans: {len(bs_by_sp)} assemblies, {len({o for _, o, _ in bs_by_sp})} species, {len(bs_cnt)} BioSamples")
    print(f"  paired BioSamples: {sorted(k for k, v in bs_cnt.items() if v == 2)}; dates={min(dates)}..{max(dates)}")
    j_lamp = fetch_json("https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCF_015708825.1/dataset_report", timeout=20)
    print(f"  GCF_015708825.1 individual query: {j_lamp}")

    print("\n=== 2. ENA Portal API RNA-seq metadata ===")
    ena_fields = "run_accession,study_accession,scientific_name,library_layout,library_strategy,read_count,base_count,tissue_type,sex,dev_stage,sample_title"
    for acc in [
        "DRR400779", "DRR400780",
        "ERR6338398", "ERR6338413", "ERR6338424", "ERR6338425",
        "SRR19140257", "SRR19140278",
        "DRR111831", "DRR111742",
    ]:
        rows = fetch_json(f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}&result=read_run&fields={ena_fields}&format=json", timeout=20)
        r = rows[0]
        print(
            f"  {acc} | {r.get('study_accession')} | {r.get('scientific_name')} | "
            f"{r.get('library_strategy')}/{r.get('library_layout')} | reads={r.get('read_count')} | "
            f"tissue={r.get('tissue_type')!r} | sex={r.get('sex')!r} | stage={r.get('dev_stage')!r} | title={r.get('sample_title','')[:45]!r}"
        )
    for proj, label in [("PRJDB14248", "frilled_shark"), ("PRJNA703743", "zebra_shark")]:
        rows = fetch_json(f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={proj}&result=read_run&fields=run_accession,scientific_name,library_strategy,tissue_type,sample_title&format=json", timeout=25)
        rna_rows = [r for r in rows if r.get("library_strategy") == "RNA-Seq"]
        print(f"  PROJECT {proj} ({label}): total_runs={len(rows)}, rna_runs={len(rna_rows)}")
        if proj == "PRJDB14248":
            sp_cnt = Counter(r.get("scientific_name") for r in rna_rows)
            has_nose = any("olfac" in (r.get("tissue_type", "") + r.get("sample_title", "")).lower() or "nose" in (r.get("tissue_type", "") + r.get("sample_title", "")).lower() for r in rna_rows)
            print(f"    species_counts={dict(sp_cnt)}, has_nose_or_olfactory={has_nose}")
        else:
            z_rows = [r for r in rna_rows if "sSteFas3" in r.get("sample_title", "") or "Stegostoma" in r.get("scientific_name", "")]
            print(f"    Stegostoma rna_runs={len(z_rows)}: {sorted(r.get('tissue_type', '') for r in z_rows)}")

    print("\n=== 3. NCBI SRA E-utilities (Greenland shark SRP580788) ===")
    es_proj = fetch_json("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra&term=SRP580788&retmax=50&retmode=json", timeout=20)
    print(f"  SRP580788 count={es_proj['esearchresult']['count']}, ids_returned={len(es_proj['esearchresult']['idlist'])}")
    for srr in ["SRR33286451", "SRR33286464", "SRR33286394", "SRR33286396", "SRR33286397", "SRR33286398", "SRR33286421", "SRR33286429"]:
        es = fetch_json(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra&term={srr}&retmode=json", timeout=20)
        ids = es["esearchresult"]["idlist"]
        if not ids:
            print(f"  {srr}: NOT FOUND")
            continue
        ef = fetch_text(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id={ids[0]}&retmode=xml", timeout=20)
        m_title = re.search(r"<TITLE>([^<]+)</TITLE>", ef)
        m_strat = re.search(r"<LIBRARY_STRATEGY>([^<]+)</LIBRARY_STRATEGY>", ef)
        m_spots = re.search(r'total_spots="(\d+)"', ef)
        t_str = m_title.group(1)[:75] if m_title else ""
        st_str = m_strat.group(1) if m_strat else ""
        sp_str = m_spots.group(1) if m_spots else ""
        print(f"  {srr}: strat={st_str} | spots={sp_str} | title={t_str!r}")

    print("\n=== 4. Europe PMC metadata & fullTextXML key term checks ===")
    for qid, label in [
        ("PMC6368271", "Sharma 2019"), ("PMC10116579", "Syed 2023"),
        ("PMC10869828", "Policarpo 2024"), ("PMC11979771", "Mayeur 2024"),
        ("30297745", "Hara 2018"), ("PMC6410855", "Marra 2019"),
        ("26349500", "Liu 2015"), ("PMC4912422", "Greer 2016"),
        ("26337547", "Yun 2015"), ("PMC6504862", "Rinne 2019"),
    ]:
        key = "PMCID" if qid.startswith("PMC") else "EXT_ID"
        res = fetch_json(f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={key}:{qid}&format=json&resultType=core", timeout=20).get("resultList", {}).get("result", [])
        if res:
            r = res[0]
            print(f"  {label} ({qid}): {r.get('pubYear')} | abs_len={len(r.get('abstractText', ''))} | {r.get('title', '')[:60]}")
    for pmc, terms in [
        ("PMC6368271", ["V2RL", "TAS1R", "TAS2R"]),
        ("PMC10116579", ["5.94", "2.76", "cross-react", "ciliated neurons"]),
        ("PMC10869828", ["43.8", "1,527", "2,210"]),
        ("PMC11979771", ["PRJEB35946", "PRJEB36280", "ERR6338398", "moxd2", "trpc2", "s100z"]),
    ]:
        try:
            xml = fetch_text(f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML", timeout=35)
            hits = {t: (t.lower() in xml.lower()) for t in terms}
            print(f"  XML {pmc}: len={len(xml)}, hits={hits}")
        except Exception as e:
            print(f"  XML {pmc}: ERR {type(e).__name__}: {e}")

    print("\n=== 5. Exact Fraction & statistical recomputation ===")
    fig3a = {"zebra_shark": (4080, 141), "catshark": (2423, 101), "frilled_shark": (1110, 91)}
    for sp, (g, c) in fig3a.items():
        print(f"  Fig3a {sp}: {g}/{c}={Fraction(g,c)} (~{g/c:.4f}x), share={Fraction(g,g+c)} (~{g/(g+c)*100:.2f}%), x50={g-c}, 2-gene>{(g-c)/2:.1f}")
    print(f"  TR 24-42x -> {float(Fraction(24,25))*100:.2f}%-{float(Fraction(42,43))*100:.2f}%")
    print(f"  Web 92-98% -> {float(Fraction(92,8)):.1f}x-{float(Fraction(98,2)):.0f}x; +GPRC6A 85% -> {Fraction(85,15)} (~{85/15:.2f}x)")
    zs_gpr = Fraction(4080, 1270)
    print("  zebra GPR139-like/gene =", zs_gpr, f"(~{float(zs_gpr):.2f}); classical proxies:",
          ", ".join(f"{d}:{float(Fraction(141,1)/Fraction(str(d))):.2f}" for d in [20, 43.8, 54, 62]))
    print(f"  MS4A 2-gene threshold vs zebra GPR139-like/gene = {Fraction(3939,2)/zs_gpr} (~{float(Fraction(3939,2)/zs_gpr):.2f}x)")
    R, B = 4080 + 141, 1_000_000 - (4080 + 141)
    g_bg2 = Fraction(4080 * 1_000_000, R + 2 * B)
    print(f"  TPM B->2B: G_new={g_bg2} (~{float(g_bg2):.2f}) vs exact half=2040")
    print(f"  Epaulette shark Fig 5d: 3704/52={Fraction(3704,52)} (~{3704/52:.2f}x), share={Fraction(3704,3756)} (~{3704/3756*100:.2f}%)")
    print(f"  Zebra nose/max-4 = {Fraction(4080,147)} (~{4080/147:.2f}x), 4/19 = {4/19*100:.2f}%")
    print(f"  Illustrative testis 10-45%: zebra 408-1836 TPM ({408/141:.2f}-{1836/141:.2f}x), catshark {2423*0.1:.2f}-{2423*0.45:.2f} TPM ({2423*0.1/101:.2f}-{2423*0.45/101:.2f}x)")
    # Fig 4a transcribed SVG coordinates
    x0, x1, y0, y1 = 78.0, 368.0, 362.0, 100.0
    m1 = (x1 - x0) / (261.4 - x0)
    m2 = (y0 - 196.3) / (y0 - y1)
    print(f"  Fig4a SVG dashed slopes: m1={m1:.6f}, m2={m2:.6f}, ratio={m1/m2:.6f}")

    def dec(cx, cy):
        return (cx - x0) / ((x1 - x0) / 1.5), (y0 - cy) / ((y0 - y1) / 1.5)

    for label, pts in [
        ("contig", [(186.3, 257.6), (264.6, 196.3), (305.5, 155.7), (329.0, 139.7)]),
        ("raw_read", [(173.7, 248.8), (249.2, 201.6), (324.7, 137.5), (337.7, 161.5)]),
    ]:
        dpts = sorted((dec(cx, cy) for cx, cy in pts), key=lambda p: p[0])
        xs, ys = [p[0] for p in dpts], [p[1] for p in dpts]
        ratios = [y / x for x, y in dpts]
        r4 = pearson_r(xs, ys)
        t4 = r4 * math.sqrt(2.0 / (1.0 - r4 * r4))
        p4 = t_p_small_df(t4, 2)
        loos = []
        for i in range(4):
            sx = [x for j, x in enumerate(xs) if j != i]
            sy = [y for j, y in enumerate(ys) if j != i]
            r3 = pearson_r(sx, sy)
            t3 = r3 * math.sqrt(1.0 / (1.0 - r3 * r3))
            p3 = t_p_small_df(t3, 1)
            loos.append(f"d{i+1}:r={r3:.4f},p={p3:.4f}")
        print(f"  Fig4a {label}: fold={max(ratios)/min(ratios):.3f}x, r4={r4:.4f}, p4={p4:.4f}, top2_mono={ys[-1]>ys[-2]}, LOO=[{'; '.join(loos)}]")
    alphas = [Fraction(1, 5), Fraction(2, 5), Fraction(3, 5), Fraction(4, 5)]
    mratios = [(a * 4080) / (a * 420) for a in alphas]
    print(f"  Mixing counterexample: ratios={set(mratios)}, fold={max(mratios)/min(mratios):.2f}x")
    ov = [Fraction(str(v)) for v in [34.2, 18.9, 17.6, 11.6, 7.1, 6.9]]
    ov_s = sorted(ov)
    med = (ov_s[2] + ov_s[3]) / 2
    gmean = math.exp(sum(math.log(float(v)) for v in ov) / 6)
    print(f"  Fig4b comparators: min={float(min(ov))}, median={float(med)}, gmean={gmean:.2f}, max={float(max(ov))}")
    print(f"  Fig4b zebra gap={Fraction('6.9')/Fraction('0.24')} ({6.9/0.24:.2f}x), catshark gap={Fraction('6.9')/Fraction('0.14')} ({6.9/0.14:.2f}x)")
    print(f"  Fig4b +GPR139: zebra implied={Fraction('9.46')/Fraction('0.24')} ({9.46/0.24:.2f}x), catshark implied={Fraction('3.66')/Fraction('0.14')} ({3.66/0.14:.2f}x), cat rem gap={Fraction('6.9')/Fraction('3.8')} ({6.9/3.8:.2f}x)")
    lo, hi = wilson_ci(10, 30)
    print(f"  Wilson 95% CI (10/30): [{lo*100:.2f}%, {hi*100:.2f}%]")


if __name__ == "__main__":
    main()
