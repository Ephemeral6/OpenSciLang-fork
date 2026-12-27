"""Run basin-hopping chains (rivals.cpp, ice core required, kT 2.5) in parallel, one thread each.

  python chains.py OUT.json JOBS NAME=START:N:SEED:SECONDS ...
"""
import json, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

out, jobs, specs = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
os.makedirs("bh2", exist_ok=True)


def run(spec):
    name, rest = spec.split("=")
    start, n, seed, seconds = rest.split(":")
    r = subprocess.run(["./rivals", "--start", start, "--n", n, "--seconds", seconds, "--kT", "2.5", "--seed", seed, "--threads", "1", "--core", "yes", "--out", f"bh2/{name}"], capture_output=True, text=True, env=env)
    m = re.search(r"done steps=(\d+) accepted=(\d+) rejected_ice=(\d+).*final E=(\S+) maxg=(\S+) core=(\d+)", r.stdout)
    s = re.search(r"start E=(\S+) core=(\d+)", r.stdout)
    return {"name": name, "start": start, "n": int(n), "seed": seed, "seconds": seconds, "E0": float(s.group(1)), "steps": int(m.group(1)),
            "E": float(m.group(4)), "maxg": float(m.group(5)), "core": int(m.group(6)), "file": f"bh2/{name}-t0.xyz"}


with ThreadPoolExecutor(jobs) as ex:
    res = list(ex.map(run, specs))
json.dump({"runs": res}, open(out, "w"), indent=1)
for r in sorted(res, key=lambda r: (r["n"], r["E"])):
    print(f"{r['name']:28s} {r['start']:34s} {r['E0']:.4f} -> {r['E']:.4f} core {r['core']} steps {r['steps']}", flush=True)
