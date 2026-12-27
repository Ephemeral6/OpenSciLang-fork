"""Compact TSV from eta.json (pure Python).  Usage: python make_table.py eta.json table.tsv"""
import json
import sys

r = json.load(open(sys.argv[1]))
T = "thermal999_g-1.0_f1.0"
cols = ["label", "N", "d_q50_pc", "sigma_dvarpi_q50_mas", "eta_q50", "eta_q90", "eta_q99", "eta_max",
        "frac_eta>0.5", "frac_eta>1.0", "frac_eta>3.0",
        f"{T}:completeness", f"{T}:tail_ratio_u>1", f"{T}:tail_ratio_u>1.2", f"{T}:median_shift_approx",
        "thermal999_g-1.5_f1.0:tail_ratio_u>1.2", "uniform999_g-1.0_f1.0:tail_ratio_u>1.2",
        "a132_999_g-1.0_f1.0:tail_ratio_u>1.2", "thermal999_g-1.0_f1.3:tail_ratio_u>1.2"]
with open(sys.argv[2], "w", encoding="utf-8") as fh:
    fh.write("\t".join(cols) + "\n")
    for row in r["wide_high_acc"] + r["catalog_bins"]:
        out = []
        for c in cols:
            v = row.get(c, "")
            out.append(f"{v:.6g}" if isinstance(v, float) else str(v))
        fh.write("\t".join(out) + "\n")
print(json.dumps(r["checks"]))
