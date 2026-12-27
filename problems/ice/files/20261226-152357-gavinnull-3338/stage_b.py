"""Stage B: basin hopping (rivals.cpp, ice core required) from the best relaxed hydrogen arrangement of every crystallite,
and from the recorded best ice structures as a control. Same time and seeds for all.

  python stage_b.py STAGE_A.json OUT.json SECONDS JOBS SEED...
"""
import json, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

a, out, seconds, jobs, seeds = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5:]
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
res = json.load(open(a))["relaxed"]
starts = {}
for r in res:
    key = f"{r['poly']}-{r['shape']}-n{r['n']}"
    if key not in starts or r["E"] < starts[key][1]:
        starts[key] = (f"relaxed/{key}-h{r['h']}-t0.xyz", r["E"], r["n"])
starts["record-n150"] = ("record/tip4p-n150-ice.xyz", None, 150)
starts["record-n175"] = ("record/tip4p-n175-ice.xyz", None, 175)
os.makedirs("bh", exist_ok=True)


def run(job):
    key, seed = job
    path, _, n = starts[key]
    r = subprocess.run(["./rivals", "--start", path, "--n", str(n), "--seconds", seconds, "--kT", "2.5", "--seed", seed, "--threads", "1", "--core", "yes", "--out", f"bh/{key}-s{seed}"], capture_output=True, text=True, env=env)
    m = re.search(r"done steps=(\d+) accepted=(\d+) rejected_ice=(\d+).*final E=(\S+) maxg=(\S+) core=(\d+)", r.stdout)
    s = re.search(r"start E=(\S+) core=(\d+)", r.stdout)
    return {"start": key, "seed": seed, "n": n, "E0": float(s.group(1)), "core0": int(s.group(2)), "steps": int(m.group(1)), "accepted": int(m.group(2)),
            "rejected_ice": int(m.group(3)), "E": float(m.group(4)), "maxg": float(m.group(5)), "core": int(m.group(6)), "file": f"bh/{key}-s{seed}-t0.xyz"}


cpu = next((l.split(":", 1)[1].strip() for l in open("/proc/cpuinfo") if l.startswith("model name")), "")
with ThreadPoolExecutor(jobs) as ex:
    out_ = list(ex.map(run, [(k, s) for k in starts for s in seeds]))
json.dump({"cpu": cpu, "seconds": seconds, "runs": out_}, open(out, "w"), indent=1)
for r in sorted(out_, key=lambda r: (r["n"], r["E"])):
    print(f"{r['start']:22s} seed {r['seed']} start {r['E0']:.4f} -> {r['E']:.4f} core {r['core']} steps {r['steps']}", flush=True)
