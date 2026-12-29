"""Descriptive checks of duplicate questions on the shared 465 training targets.
Rank and correlation on finite observations cannot prove semantic novelty."""
from pathlib import Path
import sys,json,itertools
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from audit_x import TAGS,valid,earlier,loaded,js

def run(stage):
    assert stage in (1,2)
    x=np.loadtxt("train.csv",delimiter=",",skiprows=1)
    idx=valid(x)
    assert len(idx)==465
    names=[f"Z{j}_{l}" for j in range(1,7) for l in "qr"]+["J","V"]
    new=[t+"_w"+str(k) for k in range(1,stage+1) for t in TAGS]
    names+=new
    fs=[loaded(k+".py","measure") for k in new]
    blocks=[x[i:i+15,:6] for i in idx]
    v=np.array([earlier(b)+[m(b) for m in fs] for b in blocks])
    sd=v.std(0)
    assert np.isfinite(v).all() and min(sd)>1.e-6
    a=(v-v.mean(0))/sd
    cor=(a.T@a)/len(a)
    exact=[]
    large=[]
    for i,j in itertools.combinations(range(len(names)),2):
        if j<14:continue
        gap=float(min(np.max(abs(a[:,i]-a[:,j])),np.max(abs(a[:,i]+a[:,j]))))
        if gap<=1.e-8:exact.append([names[i],names[j],gap])
        if abs(cor[i,j])>=.95:large.append([names[i],names[j],float(cor[i,j])])
    singular={str(j):np.linalg.svd(a[:,:j],compute_uv=False).tolist() for j in (12,14,20,26) if j<=len(names)}
    rank={k:int(sum(s>1.e-8 for s in vec)) for k,vec in singular.items()}
    assert rank["12"]==4
    result=dict(names=names,sd=sd.tolist(),mean=v.mean(0).tolist(),corr=cor.tolist(),
                duplicate=exact,strong=large,singular=singular,rank=rank)
    print("rank",rank,"duplicates",exact,"strong pairs",large)
    Path(f"variety-{stage}.json").write_text(json.dumps(result,indent=1,allow_nan=False)+"\n",encoding="ascii")

if __name__=="__main__":run(int(sys.argv[1]))
