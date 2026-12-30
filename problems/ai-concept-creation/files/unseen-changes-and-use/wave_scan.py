"""Run one finite batch of reviewed first/second versions, in input order."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib,json,os,subprocess,sys,time
def run(tag):
    result=Path("probe-"+tag+".json")
    env=dict(os.environ)
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):env[key]="1"
    if result.exists():
        print(tag,"already saved",flush=True)
        return 0
    tic=time.perf_counter()
    p=subprocess.run([sys.executable,"-B","-I","-X","utf8","probe.py",tag],env=env)
    print(tag,"exit",p.returncode,round(time.perf_counter()-tic,3),flush=True)
    return p.returncode
if __name__=="__main__":
    wave=int(sys.argv[1]);count=int(sys.argv[2])
    assert wave in (3,4) and 1<=count<=4
    ids=["L"+str(wave)+str(i) for i in range(1,7)]
    assert json.loads(Path("lens-lock.json").read_bytes())["sha256"]["directions.py"]==hashlib.sha256(Path("directions.py").read_bytes()).hexdigest()
    assert json.loads(Path("lens-lock.json").read_bytes())["sha256"]["probe.py"]==hashlib.sha256(Path("probe.py").read_bytes()).hexdigest()
    for tag in ids:
        for s in (1,2):
            name=tag+"_model"+str(s)+".py"
            assert json.loads(Path("reviewed.json").read_bytes())[name]==hashlib.sha256(Path(name).read_bytes()).hexdigest()
    with ThreadPoolExecutor(max_workers=count) as ex:
        marks=list(ex.map(run,ids))
    print("Batch",wave,marks,flush=True)
    if any(marks):sys.exit(1)
