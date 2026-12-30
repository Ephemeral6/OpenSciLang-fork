"""Anonymous instrument panels from the earlier magnetic experiments.
Run from first-program-later-questions with the other prior folders alongside."""
from pathlib import Path
import sys,json,hashlib
import numpy as np
SRC=Path(__file__).resolve().parent
folder=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(folder))
import reflect as R
def save(a,p):
    np.savetxt(SRC/p,a,delimiter=",",fmt="%.17g")
def data(section):
    period="D2" if section!=3 else "U2"
    loss="square" if section!=3 else "absolute"
    which=slice(0,6) if section==1 else (slice(6,12) if section==2 else slice(0,12))
    rng=np.random.default_rng(27035+section)
    old=R.public_bank(1)
    samples=[];keys=[];meta=[]
    for tag in R.TAGS:
        cases,m,sd,mu,scl=R.build_case(tag,period)
        for i,b,a,h,y in cases[which]:
            p=rng.permutation(33)
            j=int(np.where(p==32)[0][0])
            bank=R.problem(m,sd,a,mu,scl,loss,old)
            probe=[b]
            for eps in (.01,.08,.4,1.2):
                for k in range(4):
                    v=rng.uniform(-1,1,size=(15,6))
                    probe.append(b+eps*v)
            values=np.array([np.r_[m(v)/sd,bank(v)[p]] for v in probe])
            assert values.shape==(17,34)
            samples.append(values)
            keys.append([j+1,(2*a-y)/sd])
            meta.append(dict(tag=tag,start=i,scale=sd,actual=y,prediction=a))
    order=rng.permutation(len(keys))
    p=str(section)
    save(np.array(samples)[order].reshape(-1,34),"panel"+p+".csv")
    save(np.array(keys)[order],"truth"+p+".csv")
    (SRC/("cases"+p+".json")).write_bytes((json.dumps([meta[k] for k in order],indent=1)+chr(10)).encode("utf8"))
    print(section,len(keys))
if __name__=="__main__":
    for s in (1,2,3):data(s)
