"""Write the best local optimum of every k (random + hopping runs) to best.jsonl."""
import json, glob
best = {}
for f in glob.glob("runs/*.jsonl"):
    for line in open(f):
        try:
            d = json.loads(line)
        except Exception:
            continue
        k = d["k"]
        if d["deg_x"] == 12 and d["deg_y"] == 12 and d["common"] == k:
            if k not in best or d["m"] > best[k]["m"]:
                best[k] = d
with open("best.jsonl", "w") as f:
    for k in sorted(best):
        f.write(json.dumps(best[k]) + "\n")
        print(k, best[k]["m"], best[k]["active"])
