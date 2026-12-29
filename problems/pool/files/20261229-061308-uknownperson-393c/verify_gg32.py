"""Independent live-source verification script for OpenSciLang record legacy-dc594828bef7
(Claude Conjectures Genome Gazing #32 / Yoon et al. 2026).

Queries public primary databases (NCBI RefSeq, UniProtKB, RCSB PDB, PubChem, Europe PMC)
and verifies all exact rational / Fraction arithmetic for molecular weights, turnovers,
slowdown bounds, equilibrium conversions, comparator ratios, and genomics rounding envelopes.
Single-threaded standard-library Python only.
"""
import json
import math
import re
import urllib.request
from fractions import Fraction

UA = "OpenSciLang-Verifier/1.0"


def fetch(url, timeout=25):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def fetch_json(url, timeout=25):
    return json.loads(fetch(url, timeout=timeout).decode("utf-8"))


def main():
    print("=== 1. NCBI RefSeq NC_000913.3 (3,220,000..3,233,000) ===")
    gb_url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        "?db=nuccore&id=NC_000913.3&seq_start=3220000&seq_stop=3233000"
        "&rettype=gb&retmode=text"
    )
    txt = fetch(gb_url).decode("utf-8", errors="replace")
    offset = 3220000 - 1
    genes = {}
    for b in re.split(r"\n     gene            ", txt)[1:]:
        loc_line = b.splitlines()[0].strip()
        m_gene = re.search(r'/gene="([^"]+)"', b)
        m_tag = re.search(r'/locus_tag="([^"]+)"', b)
        if m_tag and m_tag.group(1) in {"b3075", "b3076", "b3077", "b3078", "b3079", "b3080"}:
            m_coords = re.match(r"(\d+)\.\.(\d+)", loc_line)
            if m_coords:
                s = int(m_coords.group(1)) + offset
                e = int(m_coords.group(2)) + offset
                tag = m_tag.group(1)
                gname = m_gene.group(1) if m_gene else ""
                strand = "+" if "complement" not in loc_line else "-"
                genes[tag] = (gname, s, e, e - s + 1, strand)
    m_origin = re.search(r"ORIGIN\s+(.*)//", txt, re.S)
    seq = re.sub(r"[^acgt]", "", m_origin.group(1).lower()) if m_origin else ""
    for tag in sorted(genes):
        gname, s, e, length, strand = genes[tag]
        print(f"  {tag} ({gname}): {s}..{e} ({strand}) len={length} bp")
    ov_s = genes["b3077"][1] - 3220000
    ov_e = genes["b3076"][2] - 3220000 + 1
    print(f"  ebgA-ebgC overlap: {ov_e - ov_s} bp, seq={seq[ov_s:ov_e].upper()}")
    for a, b in [("b3075", "b3076"), ("b3077", "b3078"), ("b3078", "b3079"), ("b3079", "b3080")]:
        print(f"  gap {a}->{b}: {genes[b][1] - genes[a][2] - 1} bp")
    print(f"  span ebgR-ygjK: {genes['b3080'][2] - genes['b3075'][1] + 1} bp")
    print(f"  span ebgA-ebgC: {genes['b3077'][2] - genes['b3076'][1] + 1} bp")
    print(f"  span ebgR-ebgC: {genes['b3077'][2] - genes['b3075'][1] + 1} bp")
    print(f"  span ebgA-ygjK: {genes['b3080'][2] - genes['b3076'][1] + 1} bp")
    print(
        f"  ebgA_end..ygjK_start intervening bases: {genes['b3080'][1] - genes['b3076'][2] - 1} "
        f"(coord diff: {genes['b3080'][1] - genes['b3076'][2]})"
    )

    print("\n=== 2. UniProtKB (7 reviewed entries) ===")
    uniprot_seqs = {}
    uniprot_mws = {}
    for acc in ["P06846", "P06864", "P0AC73", "P42590", "P42591", "P42592", "P00722"]:
        d = fetch_json(f"https://rest.uniprot.org/uniprotkb/{acc}.json")
        gene = d.get("genes", [{}])[0].get("geneName", {}).get("value", "")
        useq = d["sequence"]["value"]
        length = d["sequence"]["length"]
        mw = d["sequence"]["molWeight"]
        uniprot_seqs[acc] = useq
        uniprot_mws[acc] = mw
        xrefs = d.get("uniProtKBCrossReferences", [])
        pdbs = [x for x in xrefs if x["database"] == "PDB"]
        afdb = [x for x in xrefs if x["database"] == "AlphaFoldDB"]
        smr = [x for x in xrefs if x["database"] == "SMR"]
        pfam = [x["id"] for x in xrefs if x["database"] == "Pfam"]
        feats = d.get("features", [])
        sigs = [
            (f["location"]["start"]["value"], f["location"]["end"]["value"], [e.get("evidenceCode") for e in f.get("evidences", [])])
            for f in feats if f["type"] == "Signal"
        ]
        acts = [
            (
                f["location"]["start"]["value"],
                f.get("description", ""),
                [e.get("evidenceCode") for e in f.get("evidences", [])],
                [e.get("id") for e in f.get("evidences", []) if e.get("id")],
            )
            for f in feats if f["type"] == "Active site"
        ]
        print(f"  {acc} ({gene}): {length} aa, {mw} Da, PDB={len(pdbs)}, AFDB={len(afdb)}, SMR={len(smr)}, Pfam={pfam}, Signal={sigs}, ActiveSite={acts}")
        if acc == "P42592":
            for x in pdbs:
                if x["id"] in {"3D3I", "3W7S", "5GW7", "3W7W", "3W7X"}:
                    props = {p["key"]: p["value"] for p in x.get("properties", [])}
                    print(f"    PDB {x['id']}: {props}")
    p64, p92, p22 = uniprot_seqs["P06864"], uniprot_seqs["P42592"], uniprot_seqs["P00722"]
    print(f"  P06864 E512 context (508-516): {p64[507:516]}, C511={p64[510]}, E512={p64[511]}")
    print(f"  P06864 D92-E93 context (87-97): {p64[86:97]}, D92={p64[91]}, E93={p64[92]}")
    print(f"  P06864 W976 context (971-981): {p64[970:981]}, W976={p64[975]}")
    print(f"  P00722 E538 context (534-542): {p22[533:542]}, C537={p22[536]}, E538={p22[537]}")
    print(f"  P42592 pos23 start: {p92[22:30]}; pos24 start: {p92[23:31]}")
    print(f"  P42592 pos727: {p92[723:730]} ({p92[726]}727); pos750: {p92[746:753]} ({p92[749]}750)")
    print(f"  P42592 pos524: {p92[520:527]} ({p92[523]}524); pos347: {p92[343:350]} ({p92[346]}347)")

    print("\n=== 3. RCSB PDB polymer entities (3D3I, 3W7S, 5GW7, 3W7W, 3W7X) ===")
    for pdb_id in ["3D3I", "3W7S", "5GW7", "3W7W", "3W7X"]:
        d = fetch_json(f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb_id}/1")
        pseq = d["entity_poly"]["pdbx_seq_one_letter_code_can"]
        muts = d.get("entity_poly", {}).get("rcsb_mutation_count", 0)
        print(f"  {pdb_id}: len={len(pseq)}, mut_count={muts}, start={pseq[:10]}")
        for start_pos in (23, 24):
            ref = p92[start_pos - 1:]
            if len(ref) == len(pseq):
                diffs = [(i + 1, ref[i], pseq[i], i + start_pos) for i in range(len(pseq)) if ref[i] != pseq[i]]
                print(f"    vs P42592[{start_pos}..783]: {len(diffs)} diffs -> {diffs}")

    print("\n=== 4. PubChem CID 123986 ===")
    dp = fetch_json(
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/123986"
        "/property/MolecularFormula,MolecularWeight,InChI,InChIKey,Title/JSON"
    )
    print("  props:", json.dumps(dp["PropertyTable"]["Properties"][0], ensure_ascii=False))
    dc = fetch_json("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/123986/JSON")
    print("  count:", json.dumps(dc["PC_Compounds"][0].get("count", {})))
    ds = fetch_json("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/123986/synonyms/JSON")
    syns = ds["InformationList"]["Information"][0]["Synonym"]
    print(f"  CAS 32448-36-5 present: {'32448-36-5' in syns}")

    print("\n=== 5. Europe PMC verification (18 PMIDs) ===")
    pmids = [
        "4124306", "4594529", "6793063", "1540130", "9718732", "12868605",
        "18586271", "23826932", "27688023", "3127029", "3134655", "26303108",
        "25947163", "6254948", "3939708", "2515108", "7492325", "8554546",
    ]
    for pmid in pmids:
        u = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:{pmid}&format=json&resultType=core"
        res = fetch_json(u).get("resultList", {}).get("result", [])
        if not res:
            print(f"  PMID {pmid}: NOT FOUND")
            continue
        r = res[0]
        abs_txt = r.get("abstractText", "")
        print(f"  PMID {pmid} ({r.get('pubYear')}, pmcid={r.get('pmcid','')}): abs_len={len(abs_txt)} | {r.get('title','')[:65]}")
        if pmid == "1540130":
            print(f"    key_terms: a4b4={'alpha 4 beta 4' in abs_txt}, 152+/-19={'152 +/- 19 M' in abs_txt}, 44M={'approx. 44 M' in abs_txt}, 40M={'approx. 40 M' in abs_txt}, Asp-97={'Asp-97' in abs_txt}, Trp-977={'Trp-977' in abs_txt}")
        elif pmid == "7492325":
            print(f"    key_terms: 6-200-fold={'6-200-fold' in abs_txt}, 200-fold_degal={'200-fold decrease in degalactosylation' in abs_txt}")
        elif pmid == "8554546":
            print(f"    key_terms: Asp92={'Asp92-->Asn' in abs_txt}, Glu93={'Glu93-->Lys' in abs_txt}, Trp977={'Trp977-->Cys' in abs_txt}")
        elif pmid == "6254948":
            print(f"    key_terms: 79000={'79,000' in abs_txt}, Tn5_Tn9={'Tn5 and Tn9' in abs_txt}")

    print("\n=== 6. Exact Fraction Arithmetic ===")
    mw_ebgA = uniprot_mws["P06864"]
    mw_ebgC = uniprot_mws["P0AC73"]
    mw_lacZ = uniprot_mws["P00722"]
    ab = mw_ebgA + mw_ebgC
    a4b4 = 4 * ab
    lacZ4 = 4 * mw_lacZ
    print(f"  alpha-beta={ab} Da, alpha4beta4={a4b4} Da, LacZ4={lacZ4} Da")
    conc_E = Fraction(67, 100)
    conc_holo = conc_E / 4
    S0_uM = Fraction(10000, 1)
    print(f"  holoenzyme={conc_holo} ({float(conc_holo)}) uM; EbgAC={float(conc_holo*1e-6*a4b4*1000):.2f} ug/mL; LacZ={float(conc_holo*1e-6*lacZ4*1000):.2f} ug/mL")
    print(f"  [S]0/[E] = {S0_uM / conc_E} ≈ {float(S0_uM / conc_E):.2f}")
    t1, t3 = 300, 64800
    dt = t3 - t1
    print(f"  dt={dt} s, dt/t1={Fraction(dt, t1)}")
    for label, f in [("20%", Fraction(1, 5)), ("26.5%", Fraction(53, 200)), ("33%", Fraction(33, 100))]:
        turn = S0_uM * f / conc_E
        kapp = turn / t1
        print(f"  0->5m {label}: turnovers={turn} ≈ {float(turn):.1f}, k_app={kapp} ≈ {float(kapp):.3f} s^-1")
    k1_20 = S0_uM * Fraction(1, 5) / conc_E / t1
    k2_20_40 = S0_uM * Fraction(1, 5) / conc_E / dt
    k1_mid = S0_uM * Fraction(53, 200) / conc_E / t1
    k2_mid = S0_uM * Fraction(6, 100) / conc_E / dt
    print(f"  20%->40%: k2={k2_20_40} ≈ {float(k2_20_40):.5f} s^-1, slowdown={k1_20/k2_20_40}")
    print(f"  26.5%->32.5%: k2={k2_mid} ≈ {float(k2_mid):.5f} s^-1, slowdown={k1_mid/k2_mid} ≈ {float(k1_mid/k2_mid):.2f}x")
    print(f"  30%->31%: slowdown={Fraction(dt, t1) * 30}x")
    S0_M = Fraction(1, 100)
    for name, Kc in [("152 M", 152.0), ("44 M", 44.0), ("40 M", 40.0), ("0.40 M", 0.40)]:
        r = Kc / float(S0_M)
        eq = (-r + math.sqrt(r * r + 4 * r)) / 2
        print(f"  eq conv at Kc={name}: {eq*100:.4f}%")
    for label, f in [("25%", Fraction(1, 4)), ("33%", Fraction(33, 100)), ("40%", Fraction(2, 5))]:
        Kc_req = S0_M * f * f / (1 - f)
        print(f"  req Kc for {label}: {Kc_req} ≈ {float(Kc_req):.6e} M")
    print(f"  EbgAC(5m)/LacZ(18h) rate ratio (at exact 1/3) = {3 * Fraction(t3, t1)}x")
    for label, f in [("20%", Fraction(1, 5)), ("33%", Fraction(33, 100))]:
        lk = S0_uM * (f / 3) / conc_E / t3
        ef = f * Fraction(t3, t1) / 200
        print(f"  {label}: LacZ_18h k_app≈{float(lk):.5f} s^-1; EbgA_18h(1/200)={float(ef)*100:.2f}%")
    print(f"  genomics 5.9/0.9={Fraction(59,9)} ≈ {float(Fraction(59,9)):.4f}x, envelope=[{Fraction(585,95)}, {Fraction(595,85)}] ≈ [{float(Fraction(585,95)):.4f}x, {float(Fraction(595,85)):.4f}x]")


if __name__ == "__main__":
    main()
