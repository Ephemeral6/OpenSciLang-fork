"""Stage A: build every crystallite with K hydrogen arrangements and relax each locally in TIP4P (rivals.cpp --seconds 0).

  python stage_a.py OUT.json K JOBS
"""
import json, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

out, K, jobs = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
subprocess.run(["g++", "-O3", "-march=native", "-ffast-math", "-std=c++17", "-pthread", "-o", "rivals", "rivals.cpp"], check=True)
CASES = [(n, p, s) for n in (150, 175) for p in ("ih", "ic", "isd") for s in ("sphere", "prism", "plate")]
built = {}
for n, p, s in CASES:
    r = subprocess.run([sys.executable, "build.py", str(n), p, s, str(K), "2026", "built"], capture_output=True, text=True, env=env, check=True)
    built[(n, p, s)] = r.stdout.strip()
    print(r.stdout.strip(), flush=True)


def relax(job):
    n, p, s, h = job
    name = f"built/{p}-{s}-n{n}-h{h}.xyz"
    r = subprocess.run(["./rivals", "--start", name, "--n", str(n), "--seconds", "0", "--threads", "1", "--core", "any", "--out", f"relaxed/{p}-{s}-n{n}-h{h}"], capture_output=True, text=True, env=env)
    m = re.search(r"final E=(\S+) maxg=(\S+) core=(\d+)", r.stdout)
    return {"n": n, "poly": p, "shape": s, "h": h, "E": float(m.group(1)), "maxg": float(m.group(2)), "core": int(m.group(3))}


os.makedirs("relaxed", exist_ok=True)
with ThreadPoolExecutor(jobs) as ex:
    res = list(ex.map(relax, [(n, p, s, h) for n, p, s in CASES for h in range(K)]))
json.dump({"built": {f"{p}-{s}-n{n}": v for (n, p, s), v in built.items()}, "relaxed": res}, open(out, "w"), indent=1)
for n, p, s in CASES:
    es = sorted(r["E"] for r in res if (r["n"], r["poly"], r["shape"]) == (n, p, s))
    print(f"n={n} {p:4s} {s:7s} best {es[0]:.4f} median {es[len(es) // 2]:.4f} worst {es[-1]:.4f}", flush=True)
