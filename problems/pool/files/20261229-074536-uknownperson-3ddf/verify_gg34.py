"""Independent live-source verification script for OpenSciLang record legacy-357922b9f835
(Claude Conjectures Genome Gazing #34 / Yoon et al. 2026).

Queries NCBI Datasets v2 (13 assemblies), ENA Portal API (11 sampled runs),
InterPro API (PF14890, PF05203, PF05204), RCSB PDB (2CW7), Europe PMC (4 papers),
and Crossref (2 papers), and independently verifies all exact Fraction/binomial/
Poisson/Fisher/Clopper-Pearson statistics.
Single-threaded standard-library Python only.
"""
from datetime import date
from fractions import Fraction
import json
import math
import urllib.request

UA = "OpenSciLang-Verifier/1.0"


def fetch_json(url, timeout=25):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))


def betacf(a, b, x):
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    d = 1.0 / (1e-300 if abs(d) < 1e-300 else d)
    h = d
    for m in range(1, 401):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        d = 1.0 / (1e-300 if abs(d) < 1e-300 else d)
        c = 1.0 + aa / (1e-300 if abs(c) < 1e-300 else c)
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        d = 1.0 / (1e-300 if abs(d) < 1e-300 else d)
        c = 1.0 + aa / (1e-300 if abs(c) < 1e-300 else c)
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 3e-15:
            break
    return h


def betainc(a, b, x):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(
        math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
        + a * math.log(x) + b * math.log(1.0 - x)
    )
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * betacf(a, b, x) / a
    return 1.0 - bt * betacf(b, a, 1.0 - x) / b


def beta_inv(p, a, b):
    lo, hi = 0.0, 1.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if betainc(a, b, mid) < p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def cp95(k, n):
    lo = 0.0 if k == 0 else beta_inv(0.025, k, n - k + 1)
    hi = 1.0 if k == n else beta_inv(0.975, k + 1, n - k)
    return lo, hi


def binom_2s_half(k, n):
    tail = min(k, n - k)
    num = sum(math.comb(n, i) for i in range(tail + 1))
    return Fraction(1, 1) if 2 * tail == n else min(Fraction(1, 1), Fraction(2 * num, 1 << n))


def main():
    print("=== 1. NCBI Datasets v2 (13 cited assemblies) ===")
    accs = [
        "GCA_964187785.1", "GCA_964266695.1", "GCA_965120465.1", "GCA_977019725.1",
        "GCA_051362365.1", "GCA_973358045.1", "GCA_978679055.1", "GCA_021229015.1",
        "GCA_907163375.1", "GCA_003991215.1", "GCF_964204645.1", "GCA_046119055.2",
        "GCA_038502155.1",
    ]
    ds = fetch_json("https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/" + ",".join(accs) + "/dataset_report", timeout=30)
    reports = ds.get("reports", [])
    print(f"  total_count={ds.get('total_count')}, returned={len(reports)}")
    for rep in sorted(reports, key=lambda x: x.get("accession", "")):
        org = rep.get("organism", {}).get("organism_name", "")
        rdate = rep.get("assembly_info", {}).get("release_date", "")
        tlen = int(rep.get("assembly_stats", {}).get("total_sequence_length", 0))
        lvl = rep.get("assembly_info", {}).get("assembly_level", "")
        print(f"  {rep.get('accession')} | {org} | {rdate} | {lvl} | {tlen/1e9:.2f} Gb")

    print("\n=== 2. ENA Portal API (11 sampled sequencing runs) ===")
    fields = "run_accession,scientific_name,tax_id,library_strategy,library_layout,read_count,first_public,sample_title"
    runs = [
        "SRR6155949", "SRR6155952", "ERR14986701", "ERR13385455", "ERR13385457",
        "ERR13762718", "ERR15564197", "SRR33745536", "ERR15466313", "SRR15211944", "SRR8217824",
    ]
    for acc in runs:
        rows = fetch_json(f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}&result=read_run&fields={fields}&format=json", timeout=20)
        if not rows:
            print(f"  {acc}: EMPTY")
            continue
        r = rows[0]
        print(
            f"  {acc} | {r.get('scientific_name')} (taxid={r.get('tax_id')}) | "
            f"{r.get('library_strategy')}/{r.get('library_layout')} | reads={r.get('read_count')} | "
            f"pub={r.get('first_public')} | title={r.get('sample_title','')[:40]!r}"
        )

    print("\n=== 3. InterPro Pfam models & RCSB PDB 2CW7 ===")
    for pf in ["PF14890", "PF05203", "PF05204"]:
        d = fetch_json(f"https://www.ebi.ac.uk/interpro/api/entry/pfam/{pf}", timeout=20)
        m = d["metadata"]
        print(f"  {pf}: name={m.get('name',{}).get('short')} | type={m.get('type')} | integrated={m.get('integrated')}")
    pdb = fetch_json("https://data.rcsb.org/rest/v1/core/entry/2CW7", timeout=20)
    print(f"  PDB 2CW7: title={pdb.get('struct',{}).get('title')!r} | rel={pdb.get('rcsb_accession_info',{}).get('initial_release_date','')[:10]}")

    print("\n=== 4. Europe PMC (4 papers) & Crossref (2 papers) ===")
    for doi, label in [
        ("10.1093/molbev/msad274", "Jeong 2023"),
        ("10.1073/pnas.2405771121", "Krupovic 2024"),
        ("10.1073/pnas.2306381120", "Gallot-Lavallee 2023"),
        ("10.1186/s13100-018-0111-x", "Green 2018"),
    ]:
        res = fetch_json(f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:{doi}&format=json&resultType=core", timeout=20).get("resultList", {}).get("result", [])
        if res:
            r = res[0]
            ab = r.get("abstractText", "")
            extra = ""
            if "2306381120" in doi:
                extra = f" | 45-103={('45' in ab and '103' in ab)}"
            elif "0111-x" in doi:
                extra = f" | metazoan_absent={'metazoan' in ab.lower()}"
            print(f"  EPMC {label} ({doi}): {r.get('pubYear')} | abs_len={len(ab)}{extra}")
        else:
            print(f"  EPMC {label} ({doi}): NOT FOUND")
    for doi, label in [
        ("10.1073/pnas.0600833103", "Kapitonov & Jurka 2006"),
        ("10.1111/syen.12285", "Narayanan Kutty 2018"),
    ]:
        d = fetch_json(f"https://api.crossref.org/works/{doi}", timeout=20)["message"]
        title = (d.get("title") or [""])[0][:55]
        journal = (d.get("container-title") or [""])[0]
        yr = d.get("published", {}).get("date-parts", [[""]])[0][0]
        print(f"  CR {label} ({doi}): {yr} | {journal} | {title!r}")

    print("\n=== 5. Exact Fraction & statistical recomputation ===")
    excl = (date(2026, 2, 6) - date(2025, 9, 3)).days
    print(f"  Overlap 2025-09-03..2026-02-06: {excl} d (incl {excl+1} d)")
    print(f"  Yoon intact 1659/4802 = {Fraction(1659,4802)} (~{1659/4802*100:.2f}%), non-intact={4802-1659}/4802 (~{(4802-1659)/4802*100:.2f}%)")
    print(f"  Excision 571/574 (~{571/574*100:.2f}%), gapped 3/574 (~{3/574*100:.2f}%)")
    d_pre, d_int, d_post = Fraction(37, 100), Fraction(13, 1000), Fraction(43, 100)
    print(f"  Phyllidia displayed ratios: pre={d_int/d_pre} (~{float(d_int/d_pre):.4f}), post={d_int/d_post} (~{float(d_int/d_post):.4f}), mid={d_int/((d_pre+d_post)/2)} ({float(d_int/((d_pre+d_post)/2)):.4f})")
    for label, k, n in [
        ("Main (3/7)", 3, 7), ("Main clear (2/7)", 2, 7),
        ("Repeat (5/16)", 5, 16), ("Repeat (5/20)", 5, 20),
        ("Repeat strong (3/16)", 3, 16), ("Repeat strong (3/20)", 3, 20),
        ("Repeat +nonsyn (1/5)", 1, 5), ("Repeat cond (1/16)", 1, 16), ("Repeat cond (1/20)", 1, 20),
        ("Short-read (2/20)", 2, 20), ("Scenario (10/43)", 10, 43), ("Scenario (10/47)", 10, 47),
        ("PURExpress (1/5)", 1, 5),
    ]:
        lo, hi = cp95(k, n)
        print(f"  {label:24s}: {Fraction(k,n)} ({k/n*100:.2f}%, CP95 [{lo*100:.2f}%, {hi*100:.2f}%])")
    print(f"  Control attrition 4/(5+4) = {Fraction(4,9)} (~{4/9*100:.2f}%)")
    r_dis = Fraction(35, 120)
    p_pois = math.exp(-100.0) * 101.0
    print(f"  Splicing residues: intact 1/200..1/100 (Poisson P<=1|100 ~ {p_pois:.3e}), disrupted={r_dis} (~{float(r_dis)*100:.2f}%, {r_dis/Fraction(1,100)}..{r_dis/Fraction(1,200)}x = ~{float(r_dis/Fraction(1,100)):.2f}x..{float(r_dis/Fraction(1,200)):.2f}x)")
    print(f"  RNA-seq Phyllidia 68/71 (~{68/71*100:.2f}%, p~{float(binom_2s_half(68,71)):.3e}); Tylodina 210/222={Fraction(210,222)} (~{210/222*100:.2f}%, p~{float(binom_2s_half(210,222)):.3e}, 30%={210*Fraction(3,10)})")
    p_fisher = Fraction(1, math.comb(213, 14))
    print(f"  Podonomus 199/199 vs 0/14: Fisher p=1/C(213,14) (~{float(p_fisher):.3e})")


if __name__ == "__main__":
    main()
