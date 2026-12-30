"""Run one archived series of six participants. Explicit batch invocation, no scheduling."""
import sys,subprocess,os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
def individual(k):
    tag="Y"+str(k)
    def stage(final,args):
        if Path(final).exists():return 0
        env=dict(os.environ)
        for t in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):env[t]="1"
        return subprocess.run([sys.executable,"-B","-I","-X","utf8",*args],env=env).returncode
    if stage("results-"+tag+".json",["trials.py","test",tag]):return 1
    return stage("checks-"+tag+".json",["audit.py",tag])
if __name__=="__main__":
    n=int(sys.argv[1])
    assert 1<=n<=6
    with ThreadPoolExecutor(max_workers=n) as pool:
        statuses=list(pool.map(individual,range(1,7)))
    print(statuses,flush=True)
    if any(statuses):sys.exit(1)
