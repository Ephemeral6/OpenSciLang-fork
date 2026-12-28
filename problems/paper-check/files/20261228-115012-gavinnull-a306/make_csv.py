"""Build values.csv / summaries.csv from the HTML table dumps (MDPI tables) plus hand-entered SI tables."""
import csv, sys, os
dump, outdir = sys.argv[1], sys.argv[2]
V = [("paper", "table", "group", "quantity", "item", "value")]
S = [("paper", "table", "group", "quantity", "stat", "reported")]

def lines(name):
    return open(os.path.join(dump, name + ".txt"), encoding="utf-8").read().splitlines()

# --- ma15031002 Table 1 (control) ---
L = lines("ma15031002")
cols = ["thickness_mm", "width_mm", "failure_load_N"]
for ln in L:
    c = [x.strip() for x in ln.split("|")]
    if len(c) == 4 and c[0] in "12345":
        for q, v in zip(cols, c[1:]):
            V.append(("ma15031002", "T1", "all", q, "S" + c[0], v))
    if c[0] == "Average values":
        for q, v in zip(cols, c[1:]):
            S.append(("ma15031002", "T1", "all", q, "mean", v))

# --- buildings13051117 Table 5 ---
L = lines("buildings13051117")
i = [k for k, l in enumerate(L) if l.startswith("CAPTION: Table 5")][0]
system = None
diff_owner = None
for ln in L[i + 1:]:
    if ln.startswith("Traditional"): system = "traditional"; continue
    if ln.startswith("Proposed"): system = "proposed"; continue
    c = [x.strip() for x in ln.split("|")]
    if c[0].startswith("Specimen"):
        g = system + "_" + c[0].replace(" ", "")
        for r in range(7):
            V.append(("buildings13051117", "T5", g, "frequency_Hz", "run%d" % (r + 1), c[1 + r]))
        S.append(("buildings13051117", "T5", g, "frequency_Hz", "mean", c[8]))
        S.append(("buildings13051117", "T5", g, "frequency_Hz", "sd", c[9]))
        diff_owner = c[0].replace(" ", "")
    elif c[0].startswith("Difference"):
        g = "difference_" + diff_owner
        for r in range(7):
            V.append(("buildings13051117", "T5", g, "difference_pct", "run%d" % (r + 1), c[1 + r]))
        S.append(("buildings13051117", "T5", g, "difference_pct", "mean", c[8]))

# --- app152111347 Table 5 ---
L = lines("app152111347")
i = [k for k, l in enumerate(L) if l.startswith("CAPTION: Table 5")][0]
q = ["Pcr_kN", "dcr_mm", "Py_kN", "dy_mm", "Pu_kN", "du_mm", "Pr_kN", "dr_mm", "K1_kN_per_mm", "K2_kN_per_mm", "K3_kN_per_mm"]
group = None; prev = []
for ln in L[i + 1:]:
    c = [x.strip() for x in ln.split("|")]
    if len(c) < 12: continue
    if c[0].startswith(("RS-", "S-")):
        group = c[0].rsplit("-", 1)[0]
        for qq, v in zip(q, c[1:12]):
            if v != "-":
                V.append(("app152111347", "T5", group, qq, c[0], v))
    elif c[0] == "Average":
        for qq, v in zip(q, c[1:12]):
            if v != "-":
                S.append(("app152111347", "T5", group, qq, "mean", v))

# --- s22093425 SI Tables S4, S6 (hand-entered from the supplementary PDF) ---
s4 = {"overall_mm": ["0.262", "0.259", "0.262", "0.264"], "release_paper_mm": ["0.102", "0.099", "0.102", "0.103"],
      "substrate_mm": ["0.104", "0.103", "0.105", "0.105"], "adhesive_mm": ["0.056", "0.057", "0.055", "0.056"]}
for qq, vals in s4.items():
    for k, v in enumerate(vals):
        V.append(("s22093425", "S4", "3M", qq, "%d#" % (k + 1), v))
S.append(("s22093425", "S4", "3M", "adhesive_mm", "mean", "0.056"))
s6 = {"glass_mm": ["0.7195"] * 5 + ["0.72"] * 4,
      "PI_mm": ["0.252", "0.244", "0.246", "0.249", "0.249", "0.244", "0.245", "0.248", "0.244"],
      "total_mm": ["1.003", "0.994", "0.998", "0.995", "1.000", "0.998", "0.994", "0.997", "0.991"],
      "adhesive_mm": ["0.0315", "0.0305", "0.0325", "0.0265", "0.0315", "0.034", "0.029", "0.029", "0.027"]}
for qq, vals in s6.items():
    for k, v in enumerate(vals):
        V.append(("s22093425", "S6", "Loctite401", qq, "%d#" % (21 + k), v))
S.append(("s22093425", "S6", "Loctite401", "adhesive_mm", "mean", "0.0302"))

with open(os.path.join(outdir, "values.csv"), "w", newline="", encoding="utf-8") as f:
    csv.writer(f).writerows(V)
with open(os.path.join(outdir, "summaries.csv"), "w", newline="", encoding="utf-8") as f:
    csv.writer(f).writerows(S)
print(len(V) - 1, "values,", len(S) - 1, "summaries")
