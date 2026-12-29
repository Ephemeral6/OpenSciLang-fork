"""Reproduce the fixed entries in separate working directories. Executable submissions:
inspect all generators and measure functions before running. Uses Python and NumPy."""
from pathlib import Path
import json,sys,hashlib,subprocess,tempfile
import numpy as np

def sha(b):return hashlib.sha256(b).hexdigest()

def run():
    sources=json.loads(Path("generators.json").read_bytes())
    original=json.loads(Path("origin.json").read_bytes())["sha256"]
    reviewed=json.loads(Path("reviewed.json").read_bytes())
    results={}
    for j in range(1,7):
        tag="Z"+str(j)
        with tempfile.TemporaryDirectory(dir=".") as tmp:
            folder=Path(tmp)
            for key in ("q","r"):
                name=tag+"_"+key+".py"
                raw=Path(name).read_bytes()
                assert sha(raw)==reviewed[name]
                (folder/(key+".py")).write_bytes(raw)
            for name in ("train.csv","v1.csv","v2.csv"):
                raw=Path(name).read_bytes()
                assert sha(raw)==original[name]
                (folder/name).write_bytes(raw)
            program=sources[tag]["source"].encode("utf8")
            assert sha(program)==sources[tag]["sha256"]
            (folder/"fixed_make.py").write_bytes(program)
            subprocess.run([sys.executable,"-E","-s","-B","-X","utf8","fixed_make.py"],
                           cwd=folder,timeout=60,check=True)
            archive=Path(tag+"_fixed.csv")
            generated=folder/"fixed.csv"
            a,b=[np.loadtxt(p,delimiter=",",skiprows=1) for p in (archive,generated)]
            assert a.shape==b.shape==(20,2) and np.isfinite(a).all() and np.isfinite(b).all()
            results[tag]=dict(sha256=sha(archive.read_bytes()),numbers=int(a.size),
                              max_absolute_error=float(np.max(abs(a-b))),
                              exact=int((a==b).sum()),same_bytes=archive.read_bytes()==generated.read_bytes())
            print(tag,results[tag])
    Path("fixed-check.json").write_text(json.dumps(results,indent=1)+"\n",encoding="ascii")

if __name__=="__main__":run()
