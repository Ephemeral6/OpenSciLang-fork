import csv
from pathlib import Path

dec = list(csv.DictReader(open("problems/wide-binaries/files/20261227-022452-gavinnull-d609/decisions.csv", encoding="utf-8")))
res = list(csv.DictReader(open("problems/wide-binaries/files/wide-orbit-feasibility/results.csv", encoding="utf-8")))
assert len(dec) == len(res) == 4762
res_map = {int(r["row1"]): r for r in res}

settings = ["r3", "r3plus", "r5", "main", "r8", "r8plus", "free"]
print("=== Pair-by-pair decisions.csv vs wide-orbit-feasibility/results.csv ===")
for st in settings:
    agree = 0
    for r in dec:
        rr = res_map[int(r["row1"])]
        d_yes = (r[st] == "Y")
        # results.csv: 'Z' or feasible code vs 'N' (infeasible)
        r_no = (rr[st] in ("N", "I", "F", "X", "0", "False"))
        if rr[st] not in ("Z", "W", "Y", "N"):
            print("  unexpected token:", st, rr[st])
            break
        if (r[st] == "N") == (rr[st] == "N"):
            agree += 1
    vals_r = sorted({rr[st] for rr in res})
    vals_d = sorted({r[st] for r in dec})
    print(f"  {st:7s}: agree={agree}/4762  dec_vals={vals_d}  res_vals={vals_r}")

# Cross-check metadata of the 35 main-infeasible rows using results.csv flags
main_n = [int(r["row1"]) for r in dec if r["main"] == "N"]
n_sqrt2 = sum(1 for rid in main_n if res_map[rid]["above_sqrt2"] == "1")
n_old = sum(1 for rid in main_n if res_map[rid]["old_lower"] == "1")
print(f"Main-N (35 rows): above_sqrt2={n_sqrt2}/35, old_lower={n_old}/35")

# |d0| > R counts from results.csv
for R in (3, 5, 8):
    gt = [int(r["row1"]) for r in res if abs(float(r["d0"])) > R]
    col = {3: "r3plus", 5: "main", 8: "r8plus"}[R]
    still_n = sum(1 for rid in gt if res_map[rid][col] == "N")
    print(f"|d0| > {R}: {len(gt)} pairs, {col} still N: {still_n}")

# Verify exact 35-row list matches d609 output.txt NROWS
txt = Path("problems/wide-binaries/files/20261227-022452-gavinnull-d609/output.txt").read_text(encoding="utf-8")
for line in txt.splitlines():
    if line.startswith("NROWS "):
        ref_n = [int(x) for x in line[6:].strip().split(",")]
        print(f"Main-N exact row1 list matches d609/output.txt NROWS: {main_n == ref_n}")
        break

# Inspect rounded display precision in decisions.csv for the worst-case difference
# (purely descriptive check)
print("Sample main_r_au decimals:", [r["main_r_au"] for r in dec[:5]])
print("Sample main_L decimals:", [r["main_L"] for r in dec[:5]])
