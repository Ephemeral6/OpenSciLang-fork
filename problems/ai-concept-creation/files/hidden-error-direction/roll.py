"""Launcher for independent serial-program cases. Inspect source before use.
Run inside the prepared X folder, supplying dev, D2 or U2."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess,sys,os

def call(tag,period,loss):
    src=Path(__file__).resolve().parent/"reflect.py"
    args=[sys.executable,"-B","-I","-X","utf8",str(src),tag,period,loss]
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1")
    result=subprocess.run(args,env=env,encoding="utf8",stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                          creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0))
    print(result.stdout.strip(),flush=True)
    if result.returncode:raise ValueError("calculation failed "+tag)
def run(period,count):
    assert period in ("dev","D2","U2") and 1<=count<=6
    with ThreadPoolExecutor(max_workers=count) as p:
        for loss in ("square","absolute"):
            jobs=[p.submit(call,"X"+str(j),period,loss) for j in range(1,7)]
            for job in jobs:job.result()
if __name__=="__main__":run(sys.argv[1],int(sys.argv[2]))
