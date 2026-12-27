"""Extract the record's per-pair N lists for the models I recompute. Usage: python -I claimed.py results.csv models.csv out.json"""
import csv, json, sys
models = [r["label"] for r in csv.DictReader(open(sys.argv[2]))]
want = {"e": "x00", "a": "x63", "x07": "x07", "x56": "x56", "e160": "e_f160", "a160": "a_f160"}
idx = {k: models.index(v) for k, v in want.items()}
out = {k: [] for k in want}
for r in csv.DictReader(open(sys.argv[1])):
    for k, i in idx.items():
        if r["states"][i] == "N":
            out[k].append(r["row1"])
print({k: len(v) for k, v in out.items()}, idx)
json.dump(out, open(sys.argv[3], "w"))
