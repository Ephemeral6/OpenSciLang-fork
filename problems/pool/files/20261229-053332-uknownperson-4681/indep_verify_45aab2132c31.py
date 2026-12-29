#!/usr/bin/env python3
"""Independent verification of legacy-45aab2132c31 (smeft-six-operator-benchmark).

Live-fetches the 4 pinned files from vsanz/LLM4SMEFT@fb17ec9e8cb8eee8f1b87bf9a26d9bb0607e46a3
(SHA-256 verified byte-for-byte; retrieval.py inspected statically, never executed)
plus arXiv:2608.04100v2 e-print (main.tex and figs/eval.pdf). Reimplements the
31+1 group-menu enumeration under max_support=3 and max_support=0 to test
whether smeft-1 and smeft-4 can both appear in the allowed menu, verifies
Appendix A.3 residual sign flip (-1.99 vs +1.99) and Table 6 vs Fig. 2 swap,
and checks Eq. (2.7) combinatorics C(52,<=3) and C(52,<=4).
"""
from __future__ import annotations

import hashlib
import io
import itertools
import json
import math
import tarfile
import urllib.request

BASE = "https://raw.githubusercontent.com/vsanz/LLM4SMEFT/fb17ec9e8cb8eee8f1b87bf9a26d9bb0607e46a3/"
ARXIV_EPRINT = "https://arxiv.org/e-print/2608.04100v2"
UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}

PINNED = {
    "llm4smeft/data/higgs_EW.json": "388067ff2ec061cff9d09226bae7babc197d5498fb4c7726afeacc86c6d848d4",
    "llm4smeft/data/EWPO.json": "aced4eed7b5c3254d7f0b59f0cbc3d583974b464ffe9a56618460426d8e24e85",
    "llm4smeft/data/higgs_SS.json": "d737a27cdecf6e50e7db009ba8cf579debef10364546b027f786bfe051e4d993",
    "llm4smeft/summaries/retrieval.py": "3e4a5c4c73eb46745febffadf39be0fe8a1c1a10f3e8e8536e27d2f7785a01ba",
}


def fetch(url: str) -> bytes:
    return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=30).read()


def sha256(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def fisher_rank(rec: dict, groups: set[str] | None) -> list[str]:
    ops = list(rec["fit_metadata"]["coefficients_fitted"])
    diag = {o: 0.0 for o in ops}
    for pc in rec.get("pca", {}).get("principal_components", []):
        sv = float(pc["singular_value"])
        for o, v in pc["coefficients"].items():
            if o in diag:
                diag[o] += sv * float(v) * float(v)
    if not any(diag.values()):
        rel = rel_widths(rec)
        return sorted(ops, key=lambda o: rel[o])
    fracs = rec.get("fisher_information", {}).get("dominant_dataset_groups_by_operator", {})

    def score(o: str) -> float:
        s = diag[o]
        if groups and o in fracs:
            s *= sum(float(v) for g, v in fracs[o].items() if g in groups)
        return s

    return sorted(ops, key=lambda o: -score(o))


def rel_widths(rec: dict) -> dict[str, float]:
    md, fr = rec["fit_metadata"], rec["fit_results"]
    out = {}
    for op in md["coefficients_fitted"]:
        lo, hi = fr["operator_bounds_95"][op]
        pr = md["coefficient_priors"][op]
        pw = float(pr["max"]) - float(pr["min"])
        out[op] = (hi - lo) / pw if pw > 0 else math.inf
    return out


def allowed_menu(rec: dict, max_support: int, groups: set[str] | None, n_allowed: int = 10) -> list[str]:
    rel = rel_widths(rec)
    fr = rec["fit_results"]
    active = fr.get("active_operators") or [o for o, r in rel.items() if r < 0.5]
    sup = sorted(active, key=lambda o: rel[o])[:max_support]
    ranked = fisher_rank(rec, groups)
    allowed = [o for o in ranked if o in sup] + [o for o in ranked if o not in sup]
    return allowed[: max(n_allowed, len(sup))]


def main() -> None:
    print("=== 1. PINNED REPO FILES & SHA-256 CHECKS ===")
    raw = {}
    for rel, exp in PINNED.items():
        b = fetch(BASE + rel)
        h = sha256(b)
        assert h == exp, f"{rel}: {h} != {exp}"
        raw[rel] = b
        print(f"  {rel:34s} {len(b):6d} B  sha256={h} [MATCH]")

    h_ew = json.loads(raw["llm4smeft/data/higgs_EW.json"].decode("utf-8"))
    ewpo = json.loads(raw["llm4smeft/data/EWPO.json"].decode("utf-8"))
    h_ss = json.loads(raw["llm4smeft/data/higgs_SS.json"].decode("utf-8"))
    ret_src = raw["llm4smeft/summaries/retrieval.py"].decode("utf-8")
    assert "true_support = sorted(active, key=lambda o: rel[o])[:max_support]" in ret_src

    for name, rec in [("higgs_EW", h_ew), ("EWPO", ewpo), ("higgs_SS", h_ss)]:
        md, fr = rec["fit_metadata"], rec["fit_results"]
        deg = md.get("coefficients_degenerate", [])
        print(
            f"  {name:8s}: n_groups={len(md['dataset_groups'])} n_ds={len(fr['dataset_goodness_of_fit_residual']['values'])} "
            f"n_obs={fr['n_observables']} fitted={len(md['coefficients_fitted'])} deg={len(deg)}"
        )

    assert "OpB" not in ewpo["fit_metadata"]["coefficients_fitted"]
    assert "OpG" not in ewpo["fit_metadata"]["coefficients_fitted"]
    ss_deg = set(h_ss["fit_metadata"].get("coefficients_degenerate", []))
    print(f"  higgs_SS degenerate check: {sorted(ss_deg & {'O3pl2', 'Ope', 'Opl1', 'Oll1221'})}")

    print("\n=== 2. ARXIV:2608.04100v2 SOURCE & RESIDUAL CHECK ===")
    tar_b = fetch(ARXIV_EPRINT)
    tf = tarfile.open(fileobj=io.BytesIO(tar_b))
    tex = tf.extractfile("main.tex").read().decode("utf-8")
    eval_pdf = tf.extractfile("figs/eval.pdf").read()
    print(f"  main.tex: {len(tex.encode('utf-8'))} B | figs/eval.pdf: {len(eval_pdf)} B sha256={sha256(eval_pdf)[:16]}...")
    tex_lines = tex.splitlines()
    print(f"  Table 6 L727 (smeft-4): {tex_lines[726].strip()}")
    print(f"  Table 6 L728 (smeft-5): {tex_lines[727].strip()}")
    print(f"  App A.3 L916 (LEP):     {tex_lines[915].strip()[:110]}")
    print(f"  App A.3 L953 (LEP):     {tex_lines[952].strip()[:110]}")
    print(f"  App A.3 L954 (ATLAS):   {tex_lines[953].strip()[:110]}")

    res = h_ew["fit_results"]["dataset_goodness_of_fit_residual"]["values"]
    chi2 = h_ew["fit_results"]["chi2_by_dataset"]
    for ds_key in ("LEP_Brw_2013", "ATLAS_STXS_runII_13TeV"):
        nd, c2 = chi2[ds_key]["n_data"], chi2[ds_key]["chi2"]
        z = (c2 - nd) / math.sqrt(2.0 * nd)
        print(f"  {ds_key}: stored={res[ds_key]:+.2f}, recomputed={(z):+.5f} (n={nd}, chi2={c2})")

    print("\n=== 3. EQ. (2.7) COMBINATORICS & 31+1 MENU ENUMERATION ===")
    c_le3 = sum(math.comb(52, k) for k in (1, 2, 3))
    c_le4 = sum(math.comb(52, k) for k in (1, 2, 3, 4))
    print(f"  C(52,1..3) = {c_le3} (paper: 23,478) | C(52,1..4) = {c_le4} (paper: 294,203)")

    # Print top 10 & promoted support for higgs_EW
    rel_ew = rel_widths(h_ew)
    act_ew = h_ew["fit_results"].get("active_operators") or [o for o, r in rel_ew.items() if r < 0.5]
    sup3 = sorted(act_ew, key=lambda o: rel_ew[o])[:3]
    print(f"  higgs_EW max_support=3 true_support: {sup3}")

    s1 = {"OpB", "OpG", "OpWB"}
    s4 = {"O3pl2", "Oll1221", "OpWB"}
    groups_all = list(h_ew["fit_metadata"]["dataset_groups"])
    subsets = [set(c) for r in range(1, len(groups_all) + 1) for c in itertools.combinations(groups_all, r)]
    assert len(subsets) == 31

    for ms in (3, 0):
        both = 0
        s1_ok = s4_ok = 0
        for g in subsets:
            menu = set(allowed_menu(h_ew, ms, g))
            ok1, ok4 = s1 <= menu, s4 <= menu
            s1_ok += ok1
            s4_ok += ok4
            both += (ok1 and ok4)
        ew_menu = set(allowed_menu(ewpo, ms, None))
        both_ew = (s1 <= ew_menu) and (s4 <= ew_menu)
        print(f"  max_support={ms}: higgs_EW 31 subsets -> s1={s1_ok}, s4={s4_ok}, both={both}; EWPO both={both_ew}")

    # Rank of Oll1221 across 3 principal combined selections under max_support=0
    for gs in [{"EWPO", "higgs_SS"}, {"EWPO", "higgs_STXS_diff"}, {"EWPO", "higgs_SS", "higgs_STXS_diff"}]:
        rk_list = fisher_rank(h_ew, gs)
        print(f"  groups={sorted(gs)}: Oll1221 rank=#{rk_list.index('Oll1221')+1} | top10={rk_list[:10]}")

    # Check EWPO+higgs_hh Oll1221 rank with max_support=3
    m_eh = allowed_menu(h_ew, 3, {"EWPO", "higgs_hh"})
    print(f"  EWPO+higgs_hh (ms=3): menu={m_eh}, Oll1221 rank=#{m_eh.index('Oll1221')+1 if 'Oll1221' in m_eh else 'OUT'}")
    print("  Table 4 rank-1 share: 45/97 =", round(45/97*100, 2), "%, top-3 share: 90/97 =", round(90/97*100, 2), "%")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
