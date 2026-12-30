"""Finite evaluation of the six frozen witness sets followed by a numerical replay."""
from concurrent.futures import ThreadPoolExecutor
import os,sys,subprocess
from pathlib import Path
def session(cmd):
    env=dict(os.environ)
    for k in ("MKL_NUM_THREADS","OMP_NUM_THREADS","OPENBLAS_NUM_THREADS"):env[k]="1"
    subprocess.run([sys.executable,"-B","-I","-X","utf8",*cmd],env=env,check=True)
def grade(k):
    tag="J"+str(k)
    session(["recognize.py","score",tag])
    session(["audit.py",tag])
    return tag
if __name__=="__main__":
    count=int(sys.argv[1])
    assert 1<=count<=6
    assert Path("host-J1-r3.json").exists()
    with ThreadPoolExecutor(max_workers=count) as ex:
        for who in ex.map(grade,range(1,7)):print(who,"checked",flush=True)
    session(["report.py","report"])
    session(["audit.py","summary"])
