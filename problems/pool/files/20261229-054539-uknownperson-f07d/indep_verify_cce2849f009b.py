#!/usr/bin/env python3
"""Independent verification of legacy-cce2849f009b (Genome Gazing #294 copepod Cys mirror hairpins).

Fetches live public records directly from:
  - UniProt REST API (A0A553NCY7, A0A553PNG6, A0A553P8R4, Q9BLZ1)
  - NCBI E-utilities / RefSeq FASTA (XP_059082307.1)
  - AlphaFold DB v6 API & PDB coordinates (A0A553NCY7, A0A553PNG6, A0A553P8R4, Q9BLZ1)
  - RCSB PDB (1PG1 solution NMR Model 1)
And computes exact combinatorics, mirror-sum pairing geometry, shift retention,
AFDB coordinate distances & pLDDT, and exact binomial/sign-test statistics.
Uses only Python stdlib (single-threaded, low memory).
"""
from __future__ import annotations

import json
import math
import urllib.request
from collections import Counter

UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}


def fetch(url: str, timeout: int = 30) -> bytes:
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def double_fact(n: int) -> int:
    res = 1
    for k in range(n, 0, -2):
        res *= k
    return res


def parse_pdb_ca_cb_sg(pdb_text: str, model: int | None = 1):
    """Return dict res_num -> {'resname': ..., 'atoms': {atom_name: (x,y,z)}, 'bfac': float}."""
    out = {}
    cur_model = 1
    in_models = "MODEL " in pdb_text
    for line in pdb_text.splitlines():
        if line.startswith("MODEL "):
            try:
                cur_model = int(line[10:14].strip())
            except ValueError:
                cur_model = 1
            continue
        if in_models and model is not None and cur_model != model:
            continue
        if not line.startswith("ATOM  "):
            continue
        atom_name = line[12:16].strip()
        alt = line[16]
        if alt not in (" ", "A"):
            continue
        resname = line[17:20].strip()
        resnum = int(line[22:26].strip())
        x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        bfac = float(line[60:66])
        rec = out.setdefault(resnum, {"resname": resname, "atoms": {}, "bfac": bfac})
        rec["atoms"][atom_name] = (x, y, z)
        if atom_name == "CA":
            rec["bfac"] = bfac
    return out


def dist(a, b) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def max_ca_span(residues: dict, lo: int, hi: int) -> float:
    pts = [residues[r]["atoms"]["CA"] for r in sorted(residues) if lo <= r <= hi and "CA" in residues[r]["atoms"]]
    best = 0.0
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i + 1, len(pts)):
            d = dist(pi, pts[j])
            if d > best:
                best = d
    return best


def binom_two_sided_exact(k: int, n: int, p0: float) -> float:
    def pmf(x: int) -> float:
        return math.comb(n, x) * (p0 ** x) * ((1.0 - p0) ** (n - x))
    p_obs = pmf(k)
    return sum(pmf(x) for x in range(n + 1) if pmf(x) <= p_obs * (1.0 + 1e-12))


def charged_opposite_baseline(seq: str, pairs: list[tuple[int, int]]) -> tuple[int, int, float]:
    """Random opposite-charge probability given arm residue charge composition (K,R vs D,E)."""
    pos = set("KR")
    neg = set("DE")
    a_pos = a_neg = b_pos = b_neg = 0
    for i, j in pairs:
        ci, cj = seq[i - 1], seq[j - 1]
        if ci in pos:
            a_pos += 1
        elif ci in neg:
            a_neg += 1
        if cj in pos:
            b_pos += 1
        elif cj in neg:
            b_neg += 1
    tot_a = a_pos + a_neg
    tot_b = b_pos + b_neg
    prob = (a_pos * b_neg + a_neg * b_pos) / (tot_a * tot_b) if tot_a and tot_b else 0.0
    return (a_pos, a_neg), (b_pos, b_neg), prob


def analyze_arm_charges(seq: str, s: int, c_lo: int, c_hi: int, shift_j: int = 0) -> float:
    """Compute random opposite-charge baseline across all residues on two arms."""
    pos, neg = set("KR"), set("DE")
    arm1 = seq[c_lo - 1 : s // 2]
    arm2 = seq[s // 2 : c_hi]
    # Use charged residues in each arm
    ap, an = sum(c in pos for c in arm1), sum(c in neg for c in arm1)
    bp, bn = sum(c in pos for c in arm2), sum(c in neg for c in arm2)
    return (ap * bn + an * bp) / ((ap + an) * (bp + bn)) if (ap + an) and (bp + bn) else 0.0


def main() -> None:
    print("=== 1. COMBINATORICS & UNIPROT SEQUENCES ===")
    df17 = double_fact(17)
    rel_34m = abs(df17 - 34_000_000) / df17
    print(f"17!! = {df17:,}, diff vs 34,000,000 = {rel_34m*100:.4f}%")

    seqs = {}
    for acc in ["A0A553NCY7", "A0A553PNG6", "A0A553P8R4", "Q9BLZ1"]:
        j = json.loads(fetch(f"https://rest.uniprot.org/uniprotkb/{acc}.json").decode("utf-8"))
        seq = j["sequence"]["value"]
        seqs[acc] = seq
        cys = [i + 1 for i, ch in enumerate(seq) if ch == "C"]
        diffs = [cys[i + 1] - cys[i] for i in range(len(cys) - 1)]
        sp_feats = [f["location"] for f in j.get("features", []) if f.get("type") == "Signal"]
        sp_str = [(f["start"]["value"], f["end"]["value"]) for f in sp_feats]
        print(f"{acc}: len={len(seq)}, nCys={len(cys)}, signal={sp_str}, name={j.get('proteinDescription', {}).get('recommendedName', {}).get('fullName', {}).get('value') or j.get('proteinDescription', {}).get('submissionNames', [{}])[0].get('fullName', {}).get('value')}")
        print(f"  Cys: {cys}")
        print(f"  diffs: {diffs}")
        # Check mirror pairing sums
        sums = [cys[i] + cys[-1 - i] for i in range(len(cys) // 2)]
        print(f"  raw mirror sums: {Counter(sums).most_common(4)}")
        if len(cys) == 19:
            mc = cys[1:]
            ms = [mc[i] + mc[-1 - i] for i in range(len(mc) // 2)]
            print(f"  mature 18-Cys (excl C{cys[0]}) sums: {Counter(ms).most_common(4)}")
            md = [mc[i + 1] - mc[i] for i in range(len(mc) - 1)]
            print(f"  mature diffs: {md}")

    # Shift retention on A0A553NCY7 (±44)
    c_ncy = [i + 1 for i, ch in enumerate(seqs["A0A553NCY7"]) if ch == "C"]
    c_set = set(c_ncy)
    s_ncy = 289
    for sh in (0, 44, -44):
        hits = sum(1 for i in range(9) if (c_ncy[i] + sh) in c_set and (s_ncy - c_ncy[i] + sh) in c_set)
        hits_pair = sum(1 for i in range(9) if (c_ncy[i] + sh) in c_set and (c_ncy[-1 - i] - sh) in c_set)
        hits_shift_mirror = sum(1 for x in c_ncy if x < s_ncy / 2 and (s_ncy - x + sh) in c_set)
        print(f"  A0A553NCY7 shift {sh:+d} on second arm: {hits_shift_mirror}/9 match")

    # Q9BLZ1 check (paired sums)
    c_q9 = [i + 1 for i, ch in enumerate(seqs["Q9BLZ1"]) if ch == "C"]
    print("  Q9BLZ1 pairwise sums around 174-175:")
    for i in range(len(c_q9)):
        for j in range(i + 1, len(c_q9)):
            if c_q9[i] + c_q9[j] in (173, 174, 175, 176):
                print(f"    ({c_q9[i]}, {c_q9[j]}) sum={c_q9[i]+c_q9[j]}")

    print("\n=== 2. NCBI REFSEQ XP_059082307.1 ===")
    fa = fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=XP_059082307.1&rettype=fasta&retmode=text").decode("utf-8")
    lines = [l.strip() for l in fa.splitlines() if l.strip()]
    xp_seq = "".join(l for l in lines if not l.startswith(">"))
    c_xp = [i + 1 for i, ch in enumerate(xp_seq) if ch == "C"]
    print(f"XP_059082307.1: len={len(xp_seq)}, total Cys={len(c_xp)}, first5={c_xp[:5]}, last5={c_xp[-5:]}")
    # Core mirror sum mode
    pair_sums = Counter()
    for i in range(len(c_xp)):
        for j in range(i + 1, len(c_xp)):
            pair_sums[c_xp[i] + c_xp[j]] += 1
    top_sum, top_cnt = pair_sums.most_common(1)[0]
    print(f"  mode mirror sum = {top_sum}, count = {top_cnt} pairs ({2*top_cnt} Cys)")
    c_xp_set = set(c_xp)
    core = sorted([x for x in c_xp if (top_sum - x) in c_xp_set])
    excl = sorted(c_xp_set - set(core))
    print(f"  core nCys={len(core)} ({len(core)//2} pairs), excluded={excl}")
    arm1 = [x for x in core if x < top_sum / 2]
    arm2 = [x for x in core if x > top_sum / 2]
    d1 = [arm1[i + 1] - arm1[i] for i in range(len(arm1) - 1)]
    d2 = [arm2[i + 1] - arm2[i] for i in range(len(arm2) - 1)]
    print(f"  arm1 diffs count={len(d1)}: {Counter(d1).most_common()}")
    print(f"  arm2 diffs count={len(d2)}: {Counter(d2).most_common()}")
    print(f"  arms mirror exact? {d1 == list(reversed(d2))}")
    for sh in (0, 8, -8, 16, -16):
        m = sum(1 for x in arm1 if (top_sum - x + sh) in c_xp_set)
        print(f"  XP_059082307.1 shift {sh:+d}: {m}/{len(arm1)} = {m/len(arm1)*100:.2f}%")
    # Charged residue baseline on XP_059082307.1 arms
    p_xp_base = analyze_arm_charges(xp_seq, top_sum, arm1[0], arm2[-1])
    print(f"  XP_059082307.1 arm charge-opposite random baseline = {p_xp_base*100:.2f}%")

    print("\n=== 3. ALPHAFOLD DB v6 COORDINATES & pLDDT ===")
    af_data = {}
    for acc in ["A0A553NCY7", "A0A553PNG6", "A0A553P8R4", "Q9BLZ1"]:
        meta = json.loads(fetch(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}").decode("utf-8"))[0]
        pdb_url = meta["pdbUrl"]
        ver = meta.get("latestVersion")
        pdb_txt = fetch(pdb_url).decode("utf-8")
        res = parse_pdb_ca_cb_sg(pdb_txt, model=1)
        af_data[acc] = (meta, res)
        all_plddt = [res[r]["bfac"] for r in sorted(res)]
        print(f"{acc} (AFDB v{ver}): nRes={len(res)}, mean_pLDDT(full)={sum(all_plddt)/len(all_plddt):.6f}, url={pdb_url}")

    # A0A553NCY7 detailed geometry
    _, r_ncy = af_data["A0A553NCY7"]
    pl40 = [r_ncy[r]["bfac"] for r in sorted(r_ncy) if 40 <= r <= 250]
    span_40 = max_ca_span(r_ncy, 40, 250)
    span_all = max_ca_span(r_ncy, 1, 250)
    print(f"  A0A553NCY7 pLDDT(40-250)={sum(pl40)/len(pl40):.6f}, span(40-250)={span_40:.4f} A, span(1-250)={span_all:.4f} A")
    # Pairs i + j = 289
    cys_ncy = [i + 1 for i, ch in enumerate(seqs["A0A553NCY7"]) if ch == "C"]
    cys_pairs = [(i, 289 - i) for i in cys_ncy if i < 289 - i]
    cys_ca = [dist(r_ncy[i]["atoms"]["CA"], r_ncy[j]["atoms"]["CA"]) for i, j in cys_pairs]
    cys_sg = [dist(r_ncy[i]["atoms"]["SG"], r_ncy[j]["atoms"]["SG"]) for i, j in cys_pairs if "SG" in r_ncy[i]["atoms"] and "SG" in r_ncy[j]["atoms"]]
    # Facing non-Cys pairs in stem (excluding bend 133..156, i.e., i in 44..132, j = 289 - i in 157..245)
    c0 = cys_ncy[0]
    non_cys_ca = []
    hb_ca, nhb_ca = [], []
    hb_cb_p2, hb_cb_m2 = [], []
    for i in range(44, 132):
        j = 289 - i
        if j <= i or j > 245 or i not in r_ncy or j not in r_ncy:
            continue
        if seqs["A0A553NCY7"][i - 1] == "C" or seqs["A0A553NCY7"][j - 1] == "C":
            continue
        d = dist(r_ncy[i]["atoms"]["CA"], r_ncy[j]["atoms"]["CA"])
        non_cys_ca.append(d)
        parity = (i - c0) % 2
        if parity == 1:
            hb_ca.append(d)
            if "CB" in r_ncy[i]["atoms"]:
                if (j + 2) <= 245 and (j + 2) in r_ncy and "CB" in r_ncy[j + 2]["atoms"]:
                    hb_cb_p2.append(dist(r_ncy[i]["atoms"]["CB"], r_ncy[j + 2]["atoms"]["CB"]))
                if (j - 2) >= 157 and (j - 2) in r_ncy and "CB" in r_ncy[j - 2]["atoms"]:
                    hb_cb_m2.append(dist(r_ncy[i]["atoms"]["CB"], r_ncy[j - 2]["atoms"]["CB"]))
        else:
            nhb_ca.append(d)
    print(f"  NCY7 Cys CA-CA ({len(cys_ca)}): mean={sum(cys_ca)/len(cys_ca):.4f} A, SG-SG: [{min(cys_sg):.4f}, {max(cys_sg):.4f}] A")
    print(f"  NCY7 non-Cys facing stem CA-CA: all={sum(non_cys_ca)/len(non_cys_ca):.4f} A (n={len(non_cys_ca)}), HB={sum(hb_ca)/len(hb_ca):.4f} A (n={len(hb_ca)}), NHB={sum(nhb_ca)/len(nhb_ca):.4f} A (n={len(nhb_ca)})")
    print(f"  NCY7 stem HB CB-CB: j=S-i+2 mean={sum(hb_cb_p2)/len(hb_cb_p2):.4f} A (n={len(hb_cb_p2)}), j=S-i-2 mean={sum(hb_cb_m2)/len(hb_cb_m2):.4f} A (n={len(hb_cb_m2)})")

    # PNG6 & P8R4 spans & stem CB-CB
    for acc, lo, hi, a1_end, a2_start in [("A0A553PNG6", 38, 250, 130, 158), ("A0A553P8R4", 29, 205, 107, 127)]:
        _, r = af_data[acc]
        sp_w = max_ca_span(r, lo, hi)
        sp_f = max_ca_span(r, 1, len(seqs[acc]))
        cys_acc = [i + 1 for i, ch in enumerate(seqs[acc]) if ch == "C"][1:]
        sc = Counter(cys_acc[i] + cys_acc[-1 - i] for i in range(len(cys_acc) // 2)).most_common(1)[0][0]
        c0a = cys_acc[0]
        p2, m2 = [], []
        for i in range(lo, a1_end):
            j = sc - i
            if (i - c0a) % 2 == 1 and i in r and "CB" in r[i]["atoms"]:
                if a2_start <= j + 2 <= hi and (j + 2) in r and "CB" in r[j + 2]["atoms"]:
                    p2.append(dist(r[i]["atoms"]["CB"], r[j + 2]["atoms"]["CB"]))
                if a2_start <= j - 2 <= hi and (j - 2) in r and "CB" in r[j - 2]["atoms"]:
                    m2.append(dist(r[i]["atoms"]["CB"], r[j - 2]["atoms"]["CB"]))
        print(f"  {acc}: S={sc}, c0={c0a}, span({lo}-{hi})={sp_w:.4f} A, span(full)={sp_f:.4f} A, stem CB-CB +2={sum(p2)/len(p2):.4f} A (n={len(p2)}), -2={sum(m2)/len(m2):.4f} A (n={len(m2)})")

    # Q9BLZ1 SG-SG disulfide pairs in AFDB
    _, r_q9 = af_data["Q9BLZ1"]
    cys_q9 = [i + 1 for i, ch in enumerate(seqs["Q9BLZ1"]) if ch == "C"]
    close_sg = []
    paired_set = set()
    for i in range(len(cys_q9)):
        for j in range(i + 1, len(cys_q9)):
            a, b = cys_q9[i], cys_q9[j]
            if a in r_q9 and b in r_q9 and "SG" in r_q9[a]["atoms"] and "SG" in r_q9[b]["atoms"]:
                d = dist(r_q9[a]["atoms"]["SG"], r_q9[b]["atoms"]["SG"])
                if d < 3.0:
                    close_sg.append((a, b, a + b, d))
                    paired_set.add(a)
                    paired_set.add(b)
    unpaired_q9 = [x for x in cys_q9 if x not in paired_set]
    print(f"  Q9BLZ1 AFDB SG-SG < 3 A ({len(close_sg)} pairs): {[(a,b,s,round(d,3)) for a,b,s,d in close_sg]}")
    print(f"  Q9BLZ1 unpaired modeled Cys: {unpaired_q9}")

    print("\n=== 4. RCSB PDB 1PG1 ===")
    pdb_1pg1 = fetch("https://files.rcsb.org/download/1PG1.pdb").decode("utf-8")
    r_1pg1 = parse_pdb_ca_cb_sg(pdb_1pg1, model=1)
    span_1pg1 = max_ca_span(r_1pg1, 1, 18)
    print(f"1PG1 Model 1: nRes={len(r_1pg1)}, max CA span(1-18)={span_1pg1:.4f} A, NCY7(40-250)/1PG1 = {span_40/span_1pg1:.4f}x")
    ssbonds = [l for l in pdb_1pg1.splitlines() if l.startswith("SSBOND")]
    print(f"  1PG1 SSBOND count = {len(ssbonds)}")

    print("\n=== 5. EXACT SUMMARY STATISTICS ===")
    p_ctl_half = binom_two_sided_exact(223, 394, 0.5)
    p_para_half = binom_two_sided_exact(77, 187, 0.5)
    print(f"503/522 = {503/522*100:.2f}%, 223/394 = {223/394*100:.2f}%, ctl vs 0.5 two-sided binom p = {p_ctl_half:.5f}")
    print(f"193/215 = {193/215*100:.2f}%, 77/187 = {77/187*100:.2f}%, para vs 0.5 two-sided binom p = {p_para_half:.5f}")
    # Also exact 2x2 Fisher exact test
    def fisher_two_sided(a, b, c, d):
        n = a + b + c + d
        r1, r2, c1 = a + b, c + d, a + c
        def p_hyp(x):
            return math.comb(r1, x) * math.comb(r2, c1 - x) / math.comb(n, c1)
        p0 = p_hyp(a)
        lo, hi = max(0, c1 - r2), min(r1, c1)
        return sum(p_hyp(x) for x in range(lo, hi + 1) if p_hyp(x) <= p0 * (1 + 1e-12))
    print(f"Fisher 503/19 vs 223/171 = {fisher_two_sided(503, 19, 223, 171):.6e}")
    print(f"Fisher 193/22 vs 77/110 = {fisher_two_sided(193, 22, 77, 110):.6e}")
    print(f"3/39 = {3/39*100:.2f}%, 36/39 = {36/39*100:.2f}%, 40/73 = {40/73*100:.2f}%, sign test n_eff=2 p = {binom_two_sided_exact(2,2,0.5):.2f}")
    # Check HB-face charge-opposite random baselines (arm1: (i - c0) % 2 == 1, arm2: (S - j - c0) % 2 == 1)
    def hb_baseline(seq, s_val, c0, a1_lo, a1_hi, a2_lo, a2_hi):
        pos, neg = set("KR"), set("DE")
        a1 = [seq[i - 1] for i in range(a1_lo, a1_hi + 1) if (i - c0) % 2 == 1]
        a2 = [seq[j - 1] for j in range(a2_lo, a2_hi + 1) if (s_val - j - c0) % 2 == 1]
        ap, an = sum(c in pos for c in a1), sum(c in neg for c in a1)
        bp, bn = sum(c in pos for c in a2), sum(c in neg for c in a2)
        bg = (ap * bn + an * bp) / ((ap + an) * (bp + bn))
        return (ap, an), (bp, bn), bg
    for lbl, seq, s_val, c0, a1l, a1h, a2l, a2h in [
        ("NCY7", seqs["A0A553NCY7"], 289, 44, 44, 132, 157, 245),
        ("PNG6", seqs["A0A553PNG6"], 288, 38, 38, 130, 158, 250),
        ("P8R4", seqs["A0A553P8R4"], 234, 29, 29, 107, 127, 205),
        ("XP_059082307.1", xp_seq, top_sum, arm1[0], arm1[0], arm1[-1], arm2[0], arm2[-1]),
    ]:
        a1c, a2c, bg = hb_baseline(seq, s_val, c0, a1l, a1h, a2l, a2h)
        print(f"HB-face baseline {lbl}: a1={a1c}, a2={a2c}, bg={bg*100:.2f}%")
    print("ALL FETCHES AND CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
