"""Compile the Lean source closure in modules.txt in a new build directory.
Run after lake exe cache get. An optional argument is the worker count for
the independent frequency chunks only. This driver never evaluates a proof.
"""
import concurrent.futures
import os
from pathlib import Path
import subprocess
import sys
import time

root = Path(__file__).resolve().parent
deps = root / ".lake/packages"
target = root / ".lake/separation"
workers = int(sys.argv[1]) if len(sys.argv) == 2 else 1
if workers < 1 or len(sys.argv) > 2:
    raise SystemExit("usage: python rebuild.py [workers]")
manifest = (root / "modules.txt").read_text(encoding="utf-8").splitlines()
if len(manifest) != len(set(manifest)) or manifest[-1] != "Ramp.Main":
    raise SystemExit("unexpected module list")
libs = [x / ".lake/build/lib/lean" for x in deps.iterdir() if x.is_dir()]
env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, [target] + libs)))
env["LEAN_NUM_THREADS"] = "2"
t0 = time.monotonic()

def compile_one(mod):
    before = time.monotonic()
    name = Path(mod.replace(".", "/"))
    dest = target / name.with_suffix(".olean")
    dest.parent.mkdir(parents=True, exist_ok=True)
    run = subprocess.run(["lean", "-j2", "-s65536", "-DrelaxedAutoImplicit=false",
                          "-DmaxSynthPendingDepth=3", "-o", str(dest),
                          str(name.with_suffix(".lean"))], cwd=root, env=env,
                         capture_output=True, text=True, encoding="utf-8", errors="replace")
    out = run.stdout + run.stderr
    dest.with_suffix(".log").write_text(out, encoding="utf-8")
    if run.returncode != 0:
        print(out, flush=True)
        raise RuntimeError(f"{mod} returned {run.returncode}")
    print(f"{mod} OK {time.monotonic()-before:.2f}s", flush=True)
    for line in out.splitlines():
        if "depends on axioms" in line:
            print(line, flush=True)
            if any(x.strip() not in {"propext", "Classical.choice", "Quot.sound"}
                   for x in line.split("[")[-1].split("]")[0].split(",")):
                raise RuntimeError("unexpected axiom")

if __name__ == "__main__":
    subprocess.run(["lean", "--version"], check=True, cwd=root)
    # State files depend only on Ramp.Decode. Half and Rest need all Part modules.
    late = manifest[manifest.index("Ramp.Half"):]
    early = manifest[:manifest.index("Ramp.Half")]
    independent = [m for m in manifest if m.startswith("Ramp.Part")]
    states = [m for m in manifest if m.startswith("Ramp.State")]
    for m in early:
        if m not in independent and m not in states:
            compile_one(m)
    for m in states:
        compile_one(m)
    with concurrent.futures.ThreadPoolExecutor(workers) as pool:
        list(pool.map(compile_one, independent))
    for m in late:
        if m not in independent and m not in states:
            compile_one(m)
    print(f"All {len(manifest)} modules OK, elapsed {time.monotonic()-t0:.2f}s")
