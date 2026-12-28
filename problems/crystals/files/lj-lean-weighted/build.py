"""Build the extension in a fresh output folder. See README.md for prerequisites."""
import argparse, concurrent.futures, hashlib, json, os, re, subprocess, sys, time
from pathlib import Path

root = Path(__file__).resolve().parent
parser = argparse.ArgumentParser()
parser.add_argument("--base", type=Path, default=root.parent/"lj-lean-separation")
parser.add_argument("--base-lib", type=Path)
parser.add_argument("--packages", type=Path)
parser.add_argument("--out", type=Path, default=root/"build")
parser.add_argument("--jobs", type=int, choices=range(1,4), default=1)
args = parser.parse_args()
base = args.base.resolve()
prev = (args.base_lib or base/".lake/separation").resolve()
deps = (args.packages or base/".lake/packages").resolve()
out = args.out.resolve()
lib = out/"lib"
if out.exists():
    raise SystemExit("Please specify a fresh directory with --out")
lib.mkdir(parents=True)
def sha(p):
    return hashlib.sha256(p.read_bytes().replace(b'\r\n', b'\n')).hexdigest()
def source_key():
    names = (base/"modules.txt").read_text(encoding="utf-8").splitlines()
    assert len(names)==len(set(names))==142
    h = hashlib.sha256()
    for name in names:
        p = name.replace(".", "/")
        if not (prev/(p+".olean")).is_file():
            raise SystemExit("Missing compiled base module " + name)
        h.update(bytes.fromhex(sha(base/(p+".lean"))))
    for name in ("lean-toolchain","lakefile.toml","lake-manifest.json"):
        h.update(bytes.fromhex(sha(base/name)))
    return h.hexdigest()
key = source_key()
if key != (root/"base.sha256").read_text().strip():
    raise SystemExit("Base sources or pins differ")
deps_list = [deps/p["name"]/".lake/build/lib/lean" for p in
             json.loads((base/"lake-manifest.json").read_text(encoding="utf8"))["packages"]]
env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str,[lib,prev]+deps_list)), LEAN_NUM_THREADS="2")
files = {p.stem:p for p in root.glob("*.lean")}
imports = {n:set(re.findall(r"^import (\w+)$",p.read_text(encoding="utf-8"),re.M)) & files.keys()
           for n,p in files.items()}
assert len(files)==29 and "GroundState" in imports["WeightedMain"]
t0 = time.monotonic()
version = subprocess.check_output(["lean","--version"],cwd=base,text=True).strip()
if "version 4.35.0" not in version:
    raise SystemExit(version)
print(version, "Python", sys.version.split()[0], "jobs", args.jobs, flush=True)
print("Base inputs", key, "142 modules precompiled", flush=True)
print("Fresh extension output, including GroundState.lean",flush=True)
def memory():
    if os.name != "nt":
        return 100,100
    import ctypes
    m=(ctypes.c_ulonglong*8)()
    m[0]=64
    if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m)):
        raise RuntimeError("memory status")
    return m[2]/2**30,m[4]/2**30
def build(name,slot):
    t = time.monotonic()
    cmd = ["lean","-j2","-s131072","-DrelaxedAutoImplicit=false","-DmaxSynthPendingDepth=3",
           "-R",str(root),"-o",str(lib/(name+".olean")),str(files[name])]
    flags = (subprocess.BELOW_NORMAL_PRIORITY_CLASS|subprocess.CREATE_NO_WINDOW) if os.name=="nt" else 0
    log = out/(name+".log")
    with log.open("wb") as f:
        with subprocess.Popen(cmd,cwd=base,env=env,creationflags=flags,stdout=f,stderr=subprocess.STDOUT) as p:
            while p.poll() is None:
                try:
                    p.wait(timeout=2)
                except subprocess.TimeoutExpired:
                    a,b=memory()
                    if (out/"STOP").exists() or a<2.55+.48*slot or b<3.2+slot:
                        p.terminate()
                        p.wait()
                        raise RuntimeError("Stopped for low memory or stop request")
    text=log.read_text(encoding="utf8",errors="replace").replace(str(root)+os.sep,"")
    log.write_text(text,encoding="utf8")
    if p.returncode or not (lib/(name+".olean")).is_file() or "sorry" in text:
        raise RuntimeError("Build failed for "+name)
    allowed={"propext","Classical.choice","Quot.sound"}
    for ax in re.findall(r"depends on axioms: \[(.*?)\]",text):
        if set(ax.split(", "))-allowed:
            raise RuntimeError("Unexpected dependency "+ax)
    if name=="WeightedMain":
        for th in ("pair96","energy_ge","energy_floor","stability","separation","separation_per_atom"):
            if "'WC."+th+"' depends on axioms:" not in text:
                raise RuntimeError("Missing axiom report for "+th)
    print(name,"OK",round(time.monotonic()-t,2),"s",sha(files[name]),flush=True)

done=set()
running={}
with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
    while len(done)<len(files):
        ready=[n for n in imports if n not in done and n not in running and imports[n]<=done]
        priority="Basic SpectralData Quartic Spatial SpatialProofs Edge Weight Joint Angular Color Directions Rows Quartics Lens Centre Discharge Assemble".split()
        ready.sort(key=lambda n:priority.index(n) if n in priority else 100)
        for slot in range(args.jobs):
            if not ready: break
            if any(s==slot for s,f in running.values()): continue
            a,b=memory()
            if a<[4.8,5.7,6.9][slot] or b<8: break
            n=ready.pop(0)
            running[n]=(slot,pool.submit(build,n,slot))
        if not running:
            raise RuntimeError("Missing memory or dependency cycle")
        concurrent.futures.wait([f for _,f in running.values()],timeout=3,
                                return_when=concurrent.futures.FIRST_COMPLETED)
        for n,(_,f) in list(running.items()):
            if f.done():
                f.result()
                done.add(n)
                del running[n]
for name in ("WeightedMain","Controls"):
    print((out/(name+".log")).read_text(encoding="utf8"))
print("Passed",len(done),"of",len(files),"elapsed",round(time.monotonic()-t0,2),"s",flush=True)
