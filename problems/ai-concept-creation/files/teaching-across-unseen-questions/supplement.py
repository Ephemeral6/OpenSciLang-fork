"""Optional parallel replay of the independently specified response and source tests.
The sequential programs remain available. Run after reviewing all predictor listings."""
from pathlib import Path
import os,sys,json
from concurrent.futures import ProcessPoolExecutor
import experiment as E
import response as R
import trace as T

def signals(tag):
    if not Path("effects-"+tag+".npy").exists():T.sweep([tag])
    if tag.startswith("L"):
        r=R.signals(tag)
        print(tag,r["repeat"],r["bend"],flush=True)
        return tag,r
    return tag,None

def start(count):
    assert 1<=count<=6
    for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):os.environ[k]="1"
    students=list(E.read("random.json")["groups"])
    assert len(students)==24 and len(E.read("exchanges.json"))==30
    out=dict(controls=R.controls(),responses={})
    with ProcessPoolExecutor(max_workers=count) as pool:
        for tag,record in pool.map(signals,students+list(E.ORIGINS)):
            if record is not None:out["responses"][tag]=record
    data=json.dumps(out,allow_nan=False,separators=(",",":")).encode("ascii")
    p=Path("response-students.json")
    if not p.exists():
        with p.open("xb") as f:f.write(data)
    assert p.read_bytes()==data
    T.report()
if __name__=="__main__":start(int(sys.argv[1]))
