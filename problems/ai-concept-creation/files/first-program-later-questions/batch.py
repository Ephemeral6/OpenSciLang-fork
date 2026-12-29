"""Run the reviewed host programs once, up to six concurrent participants.
Only run after inspecting all submitted code and measurement banks in a clean working copy."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys,os,subprocess,json

def call(*args):
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
    p=subprocess.run([sys.executable,"-B","-I","-X","utf8",*args],env=env,
                     creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0),
                     stdout=subprocess.PIPE,stderr=subprocess.STDOUT,encoding="utf8")
    print(p.stdout.strip(),flush=True)
    if p.returncode:raise RuntimeError("Failed "+str(args))

def run(section,cores=4):
    assert section in ("D2","U2") and 1<=cores<=6
    suffix="bridge" if section=="D2" else "final"
    assert Path("capture-"+suffix+".json").is_file()
    assert len(json.loads(Path("reviewed.json").read_bytes()))==36
    tags=["X"+str(i) for i in range(1,7)]
    with ThreadPoolExecutor(max_workers=cores) as pool:
        pending=[pool.submit(call,"assay.py","holdout",section,suffix,t) for t in tags]
        for p in pending:p.result()
        call("comparison.py",section)
        baseline=[pool.submit(call,"tool_check.py",section,suffix,t) for t in tags]
        for p in baseline:p.result()
        call("tool_check.py","report",section)
    call("audit_x.py",section)
    with ThreadPoolExecutor(max_workers=cores) as pool:
        pending=[pool.submit(call,"later.py",section,t) for t in tags]
        for p in pending:p.result()
    call("later.py","report",section)
    call("audit_later.py",section)

if __name__=="__main__":run(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 4)
