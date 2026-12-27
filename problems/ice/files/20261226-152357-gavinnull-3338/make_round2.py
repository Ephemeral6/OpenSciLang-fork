"""Write round2.sh: (a) 900 s continuations of the best end structure of each stacking and of the recorded structures,
(b) two more 600 s seeds from every as-built sphere and prism start of stage A."""
import json

d = json.load(open("stage_a.json"))["relaxed"]
best = {}
for r in d:
    k = f"{r['poly']}-{r['shape']}-n{r['n']}"
    if k not in best or r["E"] < best[k][0]:
        best[k] = (r["E"], f"relaxed/{k}-h{r['h']}-t0.xyz", r["n"])
cont = {150: {"ih": "bh/ih-sphere-n150-s11-t0.xyz", "ic": "bh/ic-prism-n150-s11-t0.xyz", "isd": "bh/isd-prism-n150-s11-t0.xyz", "record": "record/tip4p-n150-ice.xyz"},
        175: {"ih": "bh/ih-sphere-n175-s12-t0.xyz", "ic": "bh/ic-sphere-n175-s11-t0.xyz", "isd": "bh/isd-prism-n175-s12-t0.xyz", "record": "bh/record-n175-s12-t0.xyz"}}
a = [f"cont-{p}-n{n}-s{s}={f}:{n}:{s}:900" for n, c in cont.items() for p, f in c.items() for s in (21, 22)]
b = [f"{k}-s{s}={f}:{n}:{s}:600" for k, (e, f, n) in best.items() if "plate" not in k for s in (13, 14)]
py = "python chains.py"
open("round2.sh", "w", newline="\n").write(f"{py} round2a.json 16 {' '.join(a)} > round2a.log 2>&1\n{py} round2b.json 16 {' '.join(b)} > round2b.log 2>&1\n")
print(len(a), len(b))
