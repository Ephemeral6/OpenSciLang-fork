#!/usr/bin/env python3
"""Independent verification of legacy-b600f5120f99 (flex-15-additives-unified-benchmark).

Live-fetches all 11 pinned CSVs from AI4QC/FLEX@4605fff16a2378ef3a188ed457557915bda4731d,
verifies every SHA-256 digest byte-for-byte, and recomputes all anchor, registry,
BE, dose trade-off, tie-aware Spearman rho / Kendall tau_b, 5-model pool, and
metadata/chemistry audit claims using Python stdlib only.
"""
from __future__ import annotations

import csv
import hashlib
import io
import math
import statistics
import urllib.request
from typing import Dict, List, Tuple

BASE = "https://raw.githubusercontent.com/AI4QC/FLEX/4605fff16a2378ef3a188ed457557915bda4731d/"
UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}

FILES = {
    "model_prompt_top20.csv": (
        "LLM_Virtual_Screening/results/second_round/rankings/model_prompt_top20.csv",
        "906f8a07649f29adabbf00ab8f8c972e898b83c26b97997ca623a06f0deaf735",
    ),
    "scores.csv": (
        "LLM_Virtual_Screening/results/comparisons/expert_review/data/scores.csv",
        "73a1160ba90fd20c00409dd15915fd96cacd36268d4842a33eaf3af61290f2e4",
    ),
    "p4_review_pool_internal.csv": (
        "LLM_Virtual_Screening/results/second_round/expert_review/p4_review_pool_internal.csv",
        "c8e7925bfb977045cf091a05b3974aa0e177343e28c950bb07f3fcc90cf744b6",
    ),
    "F4_a_identities.csv": (
        "LLM_Virtual_Screening/data/source_data/panels/F4_a_identities.csv",
        "06f97df9659fca41b057d9232e3c6d7667ef2c29de07038d947e5d67058b7d5b",
    ),
    "F4_b_CE.csv": (
        "LLM_Virtual_Screening/data/source_data/panels/F4_b_CE.csv",
        "34dfd4d7064dd046d89500406cca6d298a4e820734ac63ec11b1d4a0461ec958",
    ),
    "F4_e_scores.csv": (
        "LLM_Virtual_Screening/data/source_data/panels/F4_e_scores.csv",
        "153f49d89ed3937a156a95b957c965b8cfbdaaba83d2ee40ca3fbef62e1d61cf",
    ),
    "F4_e_observations.csv": (
        "LLM_Virtual_Screening/data/source_data/panels/F4_e_observations.csv",
        "391f177bec1b58a664cf377d8295fa2f4c533614ac08325f11433580c9bc24ac",
    ),
    "F4_e_anchors.csv": (
        "LLM_Virtual_Screening/data/source_data/panels/F4_e_anchors.csv",
        "cf9dcc66a53efbcce754cab9fc78b021839a5f77dd1baec8c0118164ddcedd14",
    ),
    "F6_b_DFT_reduction.csv": (
        "LLM_Virtual_Screening/data/source_data/panels/F6_b_DFT_reduction.csv",
        "04461a45ccc896a2856d7c96d9865ce8c995bdf2a2cb9e8f0c7fd83117529ce4",
    ),
    "F6_b_MD_shell_counts.csv": (
        "LLM_Virtual_Screening/data/source_data/panels/F6_b_MD_shell_counts.csv",
        "92c9701a9475fef00390821523bed611c535b87aba993e941bdc8f77e531ab92",
    ),
    "F6_c_paired_inputs.csv": (
        "LLM_Virtual_Screening/data/source_data/panels/F6_c_paired_inputs.csv",
        "4c0993a44819d1d5f10d8dcee0da0af48c0451225fb02177153e30510520e460",
    ),
}


def avg_ranks(xs: List[float]) -> List[float]:
    n = len(xs)
    idx = sorted(range(n), key=lambda i: xs[i])
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and xs[idx[j + 1]] == xs[idx[i]]:
            j += 1
        r = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[idx[k]] = r
        i = j + 1
    return ranks


def spearman_rho(xs: List[float], ys: List[float]) -> float:
    rx, ry = avg_ranks(xs), avg_ranks(ys)
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = math.sqrt(sum((a - mx) ** 2 for a in rx))
    dy = math.sqrt(sum((b - my) ** 2 for b in ry))
    return num / (dx * dy)


def kendall_tau_b(xs: List[float], ys: List[float]) -> float:
    n = len(xs)
    conc = disc = tx = ty = 0
    for i in range(n):
        for j in range(i + 1, n):
            dx = xs[i] - xs[j]
            dy = ys[i] - ys[j]
            if dx == 0 and dy == 0:
                continue
            elif dx == 0:
                tx += 1
            elif dy == 0:
                ty += 1
            elif (dx > 0 and dy > 0) or (dx < 0 and dy < 0):
                conc += 1
            else:
                disc += 1
    n0 = n * (n - 1) // 2
    denom = math.sqrt((n0 - (n0 - conc - disc - ty)) * (n0 - (n0 - conc - disc - tx)))
    # Correct tau-b ties: (conc+disc+ty) vs (conc+disc+tx)
    denom = math.sqrt((conc + disc + tx) * (conc + disc + ty))
    return (conc - disc) / denom if denom else 0.0


def load_csv(raw: bytes) -> List[Dict[str, str]]:
    return list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))


def main() -> None:
    print("=== 1. PINNED FLEX CSVs SHA-256 CHECKS ===")
    data: Dict[str, List[Dict[str, str]]] = {}
    for name, (rel, exp) in FILES.items():
        b = urllib.request.urlopen(urllib.request.Request(BASE + rel, headers=UA), timeout=25).read()
        h = hashlib.sha256(b).hexdigest()
        assert h == exp, f"{name} mismatch: {h}"
        data[name] = load_csv(b)
        print(f"  {name:28s} {len(b):6d} B  rows={len(data[name]):3d}  [SHA-256 MATCH]")

    # Quick positive control on Spearman/Kendall
    assert abs(spearman_rho([1, 2, 3], [2, 4, 6]) - 1.0) < 1e-12
    assert abs(kendall_tau_b([1, 2, 3], [6, 4, 2]) + 1.0) < 1e-12

    top20 = data["model_prompt_top20.csv"]
    p4_rows = [(i + 2, r) for i, r in enumerate(top20) if r["prompt"].upper() == "P4"]
    nonempty = sum(1 for _, r in p4_rows if r["innovation_statement"].strip())
    print(f"\n=== 2. P4 SCREENING POOL & ANCHOR F062 ===")
    print(f"P4 rows={len(p4_rows)}, nonempty innovation_statement={nonempty}, R2 pool={len(data['p4_review_pool_internal.csv'])}")
    assert len(p4_rows) == 100 and nonempty == 79 and len(data["p4_review_pool_internal.csv"]) == 74

    # Map (model, candidate_id) -> (line_no, row)
    p4_map: Dict[Tuple[str, str], Tuple[int, Dict[str, str]]] = {}
    for ln, r in p4_rows:
        p4_map[(r["model"].lower(), r["candidate_id"])] = (ln, r)

    ln_f062, r_f062 = p4_map[("claude", "VS_C02589")]
    print(f"F062 claude L{ln_f062}: rank={r_f062['model_rank']} smiles={r_f062['smiles_canonical']} LUMO={r_f062['dft_LUMO_eV']} llm={r_f062['llm_score_0to100']} comb={r_f062['combined_score_0to100']}")
    print(f"  L321 innovation snippet: {r_f062['innovation_statement'][:120]}")
    ln_mm, r_mm = p4_map[("minimax", "VS_C17720")]
    print(f"Excluded MiniMax VS_C17720 L{ln_mm}: smiles={r_mm['smiles_canonical']}")

    # Registered 15 proposals
    measured_keys = [
        ("claude", "VS_C02589", "F062"),
        ("gpt", "VS_C03559", "F034"),
        ("gpt", "VS_C01352", "F026"),
        ("gpt", "VS_C01019", "F012"),
        ("gpt", "VS_C04130", "F027"),
        ("minimax", "VS_C07659", "F064"),
    ]
    unmeas_keys = [
        ("claude", "VS_C01838"),
        ("claude", "VS_C02881"),
        ("gpt", "VS_C01306"),
        ("gpt", "VS_C07258"),
        ("gpt", "VS_C01838"),
        ("gemini", "VS_C14142"),
        ("gemini", "VS_C09311"),
        ("gemini", "VS_C08370"),
        ("minimax", "VS_C03424"),
    ]

    r2_map = {r["candidate_id"]: r for r in data["scores.csv"] if r["round"] in ("2", "R2", "round2", "second") or r["round"] == "2"}
    if not r2_map:
        r2_map = {r["candidate_id"]: r for r in data["scores.csv"] if "VS_" in r["candidate_id"]}
    # Prefer round 2 if candidate appears multiple times
    for r in data["scores.csv"]:
        if "2" in r["round"]:
            r2_map[r["candidate_id"]] = r
    f4_scores = {r["additive_id"]: r for r in data["F4_e_scores.csv"]}
    f6_dft = {r["molecule"]: r for r in data["F6_b_DFT_reduction.csv"]}
    f6_md = {r["molecule"]: r for r in data["F6_b_MD_shell_counts.csv"]}
    f6_paired = {r["molecule"]: r for r in data["F6_c_paired_inputs.csv"]}

    # BE anchors & composite score
    print("\n=== 3. BASE ELECTROLYTE (BE) & F4 DOSE OBSERVATIONS ===")
    be_ce_rows = [r for r in data["F4_b_CE.csv"] if r["is_BE_reference"].lower() == "true"]
    be_ce = float(be_ce_rows[0]["ce_pct"])
    be_eq = sum(float(r["normalised_BE_value"]) for r in data["F4_e_anchors.csv"]) / 4.0
    print(f"BE CE={be_ce:.2f}%, BE equal_weight_score={be_eq:.6f}, anchors={ {r['endpoint']: float(r['BE_value']) for r in data['F4_e_anchors.csv']} }")
    assert abs(be_ce - 85.16) < 0.01 and abs(be_eq - 0.376077) < 1e-5

    obs = data["F4_e_observations.csv"]
    fb_obs = [r for r in obs if r["group"] == "Feedback"]
    print(f"Total F4_e_observations={len(obs)}, Feedback rows={len(fb_obs)}")

    def med_of(aid: str, ep: str) -> float:
        vals = [float(r["endpoint_value"]) for r in obs if r["additive_id"] == aid and r["endpoint"] == ep]
        return statistics.median(vals)

    def by_dose(aid: str, ep: str) -> Dict[str, float]:
        return {r["concentration_wt_pct"]: float(r["endpoint_value"]) for r in obs if r["additive_id"] == aid and r["endpoint"] == ep}

    for aid in ("F062", "F026", "F034", "F012"):
        print(f"  {aid} dCE={by_dose(aid, 'delta_ce_pp')} R80={by_dose(aid, 'retention80_pct')} float={by_dose(aid, 'float49_uA')} pol4={by_dose(aid, 'pol4_mV') if any(r['endpoint']=='pol4_mV' for r in obs) else by_dose(aid, 'polarisation_step4_mV')}")

    # Determine exact endpoint keys in F4_e_observations
    eps = sorted({r["endpoint"] for r in obs})
    print("  Endpoints:", eps)
    ep_dce, ep_r80, ep_flt, ep_pol = "delta_ce_pp", "retention80_pct", "float49_uA", [e for e in eps if "pol" in e][0]

    # Verify beats-BE counts on n=6
    b_eq = b_dce = b_r80 = b_flt = b_pol = 0
    recs6 = []
    for mod, cid, aid in measured_keys:
        ln, pr = p4_map[(mod, cid)]
        sr = r2_map[cid]
        eq = float(f4_scores[aid]["equal_weight_score"])
        mdce = med_of(aid, ep_dce)
        mean_dce = float(f6_paired[aid]["mean_delta_ce_pp"])
        mr80 = med_of(aid, ep_r80)
        mflt = med_of(aid, ep_flt)
        mpol = med_of(aid, ep_pol)
        b_eq += eq > be_eq
        b_dce += mdce > 0.5
        b_r80 += mr80 > 11.255433134539572
        b_flt += mflt < 5.0
        b_pol += mpol < 46.5
        recs6.append({
            "mod": mod, "cid": cid, "aid": aid, "ln": ln,
            "llm": float(pr["llm_score_0to100"]), "comb": float(pr["combined_score_0to100"]),
            "conf": float(pr["confidence"]), "p4_rank": float(pr["model_rank"]),
            "pract": float(sr["practical_score"]), "eq": eq,
            "mdce": mdce, "mean_dce": mean_dce, "mr80": mr80, "mflt": mflt, "mpol": mpol,
        })
        print(f"  {aid} ({mod:7s} {cid} L{ln}): llm={pr['llm_score_0to100']} pract={sr['practical_score']} dCE={mdce:+.2f} R80={mr80:.2f} flt={mflt:.1f} pol={mpol:.1f} eq={eq:.4f}")
    print(f"Beats BE (n=6): eq={b_eq}/6 dCE>0.5={b_dce}/6 R80={b_r80}/6 float<5={b_flt}/6 pol<46.5={b_pol}/6")
    print(f"F034 eq={f4_scores['F034']['equal_weight_score']}, P016 eq={f4_scores['P016']['equal_weight_score']}")

    print("\n=== 4. TIE-AWARE SPEARMAN RHO & KENDALL TAU_B ===")
    def stat(label: str, xs: List[float], ys: List[float]) -> None:
        print(f"  {label:32s}: rho={spearman_rho(xs, ys):+.4f}  tau_b={kendall_tau_b(xs, ys):+.4f}")

    stat("n=6  llm vs eq", [r["llm"] for r in recs6], [r["eq"] for r in recs6])
    stat("n=6  comb vs eq", [r["comb"] for r in recs6], [r["eq"] for r in recs6])
    stat("n=6  llm vs med_R80", [r["llm"] for r in recs6], [r["mr80"] for r in recs6])
    stat("n=6  p4_rank vs med_R80", [r["p4_rank"] for r in recs6], [r["mr80"] for r in recs6])
    stat("n=6  llm vs med_dCE", [r["llm"] for r in recs6], [r["mdce"] for r in recs6])
    stat("n=6  llm vs mean_dCE", [r["llm"] for r in recs6], [r["mean_dce"] for r in recs6])
    r5 = [r for r in recs6 if r["aid"] != "F034"]
    stat("n=5  no-F034 llm vs eq", [r["llm"] for r in r5], [r["eq"] for r in r5])
    stat("n=5  no-F034 comb vs eq", [r["comb"] for r in r5], [r["eq"] for r in r5])
    stat("n=5  no-F034 llm vs med_R80", [r["llm"] for r in r5], [r["mr80"] for r in r5])
    stat("n=6  pract vs eq", [r["pract"] for r in recs6], [r["eq"] for r in recs6])
    stat("n=5  no-F034 pract vs eq", [r["pract"] for r in r5], [r["eq"] for r in r5])
    stat("n=6  pract vs med_dCE", [r["pract"] for r in recs6], [r["mdce"] for r in recs6])
    stat("n=6  pract vs mean_dCE", [r["pract"] for r in recs6], [r["mean_dce"] for r in recs6])
    stat("n=6  pract vs med_R80", [r["pract"] for r in recs6], [r["mr80"] for r in recs6])

    all15 = [(mod, cid) for mod, cid, _ in measured_keys] + unmeas_keys
    assert len(all15) == 15
    llms15 = [float(p4_map[k][1]["llm_score_0to100"]) for k in all15]
    practs15 = [float(r2_map[k[1]]["practical_score"]) for k in all15]
    ranks15 = [float(p4_map[k][1]["model_rank"]) for k in all15]
    confs15 = [float(p4_map[k][1]["confidence"]) for k in all15]
    stat("n=15 llm vs pract", llms15, practs15)
    stat("n=15 p4_rank vs pract", ranks15, practs15)
    stat("n=15 conf vs pract", confs15, practs15)

    print("\n=== 5. METADATA, CHEMISTRY & FIG. 6 DFT/MD AUDIT ===")
    for k in [("gpt", "VS_C04130"), ("gpt", "VS_C03559"), ("minimax", "VS_C03424"), ("gemini", "VS_C14142")]:
        ln, r = p4_map[k]
        print(f"  {k[0]:7s} {k[1]} L{ln}: formula={r['formula']} roles={r['roles']} family={r['electrolyte_family']} smiles={r['smiles_canonical']}")
    for aid in ("F027", "F012", "F034"):
        d = f6_dft[aid]
        print(f"  DFT {aid}: first_electron_cleavage={d['first_electron_cleavage']} E_red_free={d['E_red_free_V'][:7]}")
    md_f034 = [float(r["additive_molecules_per_100_Li_shells"]) for r in data["F6_b_MD_shell_counts.csv"] if r["molecule"] == "F034"]
    print(f"  MD F034 per 100 Li+ shells: {md_f034}, paired oriented_MD_enrichment={f6_paired['F034']['oriented_MD_enrichment']}")
    print("  ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
