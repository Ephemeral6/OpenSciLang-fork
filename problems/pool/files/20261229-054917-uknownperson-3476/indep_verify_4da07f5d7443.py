#!/usr/bin/env python3
"""Independent verification of legacy-4da07f5d7443 (Genome Gazing #33 Eco29kI coral homologs).

Fetches live public records directly from:
  - UniProt REST API (Q46944, A0A3M6UGL8, A0A2B4RYT1)
  - NCBI E-utilities (XP_027035911.1, XM_027180110.1, OZ118730.1 slices, BLFK01000994.1 slice)
  - RCSB PDB REST API (3NIC, 3MX1)
  - InterPro/Pfam API (A0A2B4RYT1 domain architecture)
And verifies exact ORF translations, stop codons, catalytic/recognition residues,
species metadata, structural construct specs, exact Fisher/Clopper-Pearson stats,
and denominator sensitivity. Uses only Python stdlib (single-threaded, low RAM).
"""
from __future__ import annotations

import json
import math
import urllib.request

UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}

CODON = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def fetch(url: str, timeout: int = 30) -> bytes:
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
        return r.read()


def revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def translate(nt: str) -> str:
    nt = nt.upper()
    return "".join(CODON.get(nt[i : i + 3], "X") for i in range(0, len(nt) - 2, 3))


def parse_fasta(txt: str) -> str:
    return "".join(l.strip() for l in txt.splitlines() if l.strip() and not l.startswith(">"))


def fisher_two_sided(a: int, b: int, c: int, d: int) -> float:
    n = a + b + c + d
    r1, r2, c1 = a + b, c + d, a + c
    def p_hyp(x: int) -> float:
        return math.comb(r1, x) * math.comb(r2, c1 - x) / math.comb(n, c1)
    p0 = p_hyp(a)
    lo, hi = max(0, c1 - r2), min(r1, c1)
    return sum(p_hyp(x) for x in range(lo, hi + 1) if p_hyp(x) <= p0 * (1.0 + 1e-12))


def main() -> None:
    print("=== 1. UNIPROT PRIMARY RECORDS ===")
    for acc in ["Q46944", "A0A3M6UGL8", "A0A2B4RYT1"]:
        j = json.loads(fetch(f"https://rest.uniprot.org/uniprotkb/{acc}.json").decode("utf-8"))
        seq = j["sequence"]["value"]
        org = j["organism"]["scientificName"]
        xrefs = [(x["database"], x["id"]) for x in j.get("uniProtKBCrossReferences", []) if x["database"] in ("Pfam", "RefSeq")]
        print(f"{acc}: len={len(seq)}, org={org}, xrefs={xrefs[:10]}")
        if acc == "Q46944":
            cat = {p: seq[p - 1] for p in (49, 76, 104, 108, 142, 154)}
            rec = {p: seq[p - 1] for p in (86, 163, 169)}
            print(f"  Q46944 catalytic={cat}, recognition={rec}")
        if acc == "A0A3M6UGL8":
            print(f"  A0A3M6UGL8 res 134={seq[133]}")

    print("\n=== 2. NCBI REFSEQ & GENOMIC ORF SLICES ===")
    xp = parse_fasta(fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=XP_027035911.1&rettype=fasta&retmode=text").decode("utf-8"))
    xm = parse_fasta(fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=XM_027180110.1&rettype=fasta&retmode=text").decode("utf-8"))
    print(f"XP_027035911.1: len={len(xp)}, res134={xp[133]}; XM_027180110.1: len={len(xm)}")

    def fetch_slice(acc: str, start: int, stop: int, strand: int = 1) -> str:
        url = (
            f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
            f"?db=nuccore&id={acc}&seq_start={start}&seq_stop={stop}&strand={strand}&rettype=fasta&retmode=text"
        )
        return parse_fasta(fetch(url).decode("utf-8"))

    # W08 OZ118730.1:1802562-1803605 and upstream 1794601-1795644
    for lbl, acc, s, e, res_chk in [
        ("W08", "OZ118730.1", 1802562, 1803605, 296),
        ("W08_up", "OZ118730.1", 1794601, 1795644, 296),
        ("W09", "BLFK01000994.1", 727243, 727995, 179),
    ]:
        nt_fwd = fetch_slice(acc, s, e, 1)
        aa_fwd = translate(nt_fwd)
        aa_rev = translate(revcomp(nt_fwd))
        # Pick strand with internal stops == 0 and ending in '*'
        if aa_fwd.count("*") == 1 and aa_fwd.endswith("*"):
            chosen, st = aa_fwd, "+"
        elif aa_rev.count("*") == 1 and aa_rev.endswith("*"):
            chosen, st = aa_rev, "-"
        else:
            chosen, st = f"fwd_stops={aa_fwd.count('*')},rev_stops={aa_rev.count('*')}", "?"
        aa_len = len(chosen) - 1 if chosen.endswith("*") else -1
        chk = chosen[res_chk - 1] if aa_len >= res_chk else "?"
        print(f"{lbl} ({acc}:{s}-{e}, len={len(nt_fwd)} bp, strand={st}): aa={aa_len}+stop, M-start={chosen.startswith('M')}, internal_stops={chosen[:-1].count('*')}, res{res_chk}={chk}")
    print(f"OZ118730.1 tandem start-to-start={1802562-1794601} bp, inter-ORF={1802562-1795644-1} bp")
    print(f"W04 exon/intron arithmetic: 79+864={79+864}, intron={234873-232914+1}, CDS={235737-234880+1}={285}*3+3")

    print("\n=== 3. RCSB PDB 3NIC & 3MX1 ===")
    for pdb in ["3NIC", "3MX1"]:
        j = json.loads(fetch(f"https://data.rcsb.org/rest/v1/core/entry/{pdb}").decode("utf-8"))
        res = j["rcsb_entry_info"]["resolution_combined"]
        pe = json.loads(fetch(f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/1").decode("utf-8"))
        seq_p = pe["entity_poly"]["pdbx_seq_one_letter_code_can"]
        mut = pe["entity_poly"].get("rcsb_mutation_count")
        desc = pe["rcsb_polymer_entity"]["pdbx_description"]
        print(f"{pdb}: res={res} A, len={len(seq_p)}, mut_count={mut}, desc={desc}")

    print("\n=== 4. INTERPRO/PFAM A0A2B4RYT1 ===")
    ip = json.loads(fetch("https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/A0A2B4RYT1").decode("utf-8"))
    pfams = [(x["metadata"]["accession"], x["metadata"]["name"]) for x in ip.get("results", [])]
    print(f"A0A2B4RYT1 Pfam: {pfams}")

    print("\n=== 5. EXACT ARITHMETIC & STATISTICS ===")
    print(f"Expression rates: 3/12={3/12*100:.2f}%, 3/11={3/11*100:.2f}%, 3/8={3/8*100:.2f}%")
    print(f"Species: 40/83={40/83*100:.2f}%, 50/98={50/98*100:.2f}%, 4/48={4/48*100:.2f}%, 50/71={50/71*100:.2f}%, 0/27=0.00%")
    print(f"Cat/rec asymmetry: 60/70={60/70*100:.2f}%, 1/57={1/57*100:.2f}%, Fisher(60,10,1,56)={fisher_two_sided(60,10,1,56):.4e}")
    # Exact Clopper-Pearson 95% bounds for 139/139, 0/36, 0/42
    cp_139_lo = 0.025 ** (1.0 / 139.0)
    cp_36_hi = 1.0 - 0.025 ** (1.0 / 36.0)
    cp_42_hi = 1.0 - 0.025 ** (1.0 / 42.0)
    print(f"CP 95%: 139/139 lo={cp_139_lo*100:.2f}%, 0/36 hi={cp_36_hi*100:.2f}%, 0/42 hi={cp_42_hi*100:.2f}%")
    # Denominator sensitivity: if k=60 intact-catalytic copies represent (1-d) of N_tot,
    # for d=40% -> N_tot=100 (gap 30 vs n=70); for d in [35%, 45%] -> N_tot in [93, 109] (gap 23..39).
    n_lo = math.ceil(60 / 0.65)
    n_hi = math.floor(60 / 0.55)
    print(f"Hypothetical denom (k=60 intact, d=disrupted): d=40%->N_tot=100 (gap 30), d in [35%,45%]->N_tot in [{n_lo}, {n_hi}] (gap [{n_lo-70}, {n_hi-70}]), k=57 & d=40%->N_tot=95 (gap 25)")
    print(f"Synteny combinatorics: C(16,2)={math.comb(16,2)}, 15+93={15+93}, diff={math.comb(16,2)-108}")
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
