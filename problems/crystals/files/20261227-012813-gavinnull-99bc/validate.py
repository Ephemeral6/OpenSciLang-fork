"""Write selected relaxed structures in crystal.py format and recompute their energies with crystal.py (full Ewald).
usage: python validate.py OUTDIR CRYSTAL_PY K  FILES...   (K lowest distinct non-HCP energies, plus best per run class)"""
import json, re, subprocess, sys
from pathlib import Path

outdir, crystal, K = Path(sys.argv[1]), sys.argv[2], int(sys.argv[3])
outdir.mkdir(exist_ok=True)
rows = []
for path in sys.argv[4:]:
    with open(path, encoding="utf-8-sig") as f:
        rows += [json.loads(l) for l in f if l.strip().startswith("{")]
E_HCP = -8.611070459
pick, seen = [], set()
for d in sorted(rows, key=lambda d: d["E"]):
    key = round(d["E"], 8)
    if abs(d["E"] - E_HCP) < 2e-9 or key in seen:
        continue
    seen.add(key)
    pick.append(d)
    if len(pick) >= K:
        break
best = {}
for d in rows:
    k = (d["tag"], d["N"])
    if k not in best or d["E"] < best[k]["E"]:
        best[k] = d
pick += list(best.values())
for i, d in enumerate(pick):
    name = f"{d['tag']}_N{d['N']}_{d.get('seq', d.get('seed'))}_{d.get('start', d.get('rep'))}.json"
    data = {"cell": [[f"{x:.12f}" for x in v] for v in d["H"]], "atoms": [[f"{x:.12f}" for x in v] for v in d["F"]]}
    (outdir / name).write_text(json.dumps(data), encoding="utf-8")
    out = subprocess.run([sys.executable, crystal, "energy", str(outdir / name)], capture_output=True, text=True).stdout
    m = re.search(r"= (-?[\d.]+)", out)
    print(f"{name}: ljsearch {d['E']:.10f}  crystal.py {m.group(1) if m else out.strip()}", flush=True)
