"""Secondary test of the reviewers' nonlinear-output warning.
Uses actual accepted edits only. See the study for interpretation."""
from pathlib import Path
import json,sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import recognize as R
from produce import save,world
def spectrum(a):
    s=np.linalg.svd(a,compute_uv=False)
    return dict(counts=[int((s>t).sum()) for t in (.001,.0001,.00001,.000001)],first=s[:10].tolist())
def analysis(panel,tag):
    x,y,judge=world(panel)
    key="2" if panel=="P" else "Q"
    path=Path("locked",tag,"2" if panel=="P" else "3","edits"+key+".csv")
    H,meta=R.yardstick(x)
    good=json.loads(Path(tag+"-outcomes.json").read_bytes())[key]["gain"]["indices"]
    raw,status=R.parse(path,y.size)
    if not good:return {"n":0,"status":status}
    d=raw[good]
    m=len(d)
    extra=np.loadtxt("panels/B.csv",skiprows=1,delimiter=",")
    at=np.vstack((x,extra))
    base=judge(y,at)
    def fit(v):
        return judge(y+v.reshape(y.shape),at)-base
    plus=np.vstack((d,-d))
    coeff=plus@H
    values=np.stack([fit(q) for q in plus])
    assert abs(values[:,0]).max()<=1.e-7
    full=values[:,1]
    cut=coeff@H.T
    rebuilt=np.stack([fit(q)[1] for q in cut])
    residual=plus-cut
    # Within any one clip the local map may not be linear.
    alone=np.stack([fit(q)[1] for q in residual])
    rest=np.stack([fit(q*H[:,0])[1] for q in coeff[:,0]])
    alt=np.stack([fit(h)[1] for h in H.T[1:]])
    model=rest+np.einsum("ij,jkl->ikl",coeff[:,1:],alt)
    main=full[:,:len(x)].reshape(len(plus),-1)
    odd=(main[:m]-main[m:])/2.
    even=(main[:m]+main[m:])/2.
    # Primary diagnostic reported by J1 uses the plus changes on the original rows.
    out=dict(n=m,indices=good,input=spectrum(coeff[:m]),positive=spectrum(main[:m]),
         both=spectrum(main),odd=spectrum(odd),even=spectrum(even),
         additional=spectrum(full[:,len(x):].reshape(len(plus),-1)),
         max_even=float(abs(even).max()),max_old=float(abs(values[:,0]).max()),
         rebuild=float(abs(full-rebuilt).max()),residual=float(abs(alone).max()),
         nonlinear_axis=float(abs(model-full).max()))
    return out
def path(panel):
    x,y,judge=world(panel)
    H,_=R.yardstick(x)
    out={}
    for j,h in enumerate(H.T):
        samples=np.array([judge(y+t*h.reshape(y.shape),x) for t in (-1.,-.5,0.,.5,1.)])
        v=samples-samples[2]
        out[str(j)]=dict(old=float(abs(v[:,0]).max()),even=float(np.linalg.norm((v[0,1]+v[-1,1])/2)),
                    rank=spectrum(v[:,1].reshape(5,-1)))
    return out
if __name__=="__main__":
    assert Path("judgment.json").exists()
    data={}
    for panel in ("P","Q"):
        rows={tag:analysis(panel,tag) for tag in ("J1","J2","J3","J4","J5","J6")}
        one=path(panel)
        data[panel]=dict(records=rows,path=one)
        for tag,r in rows.items():
            if not r["n"]:print(tag,"no accepted rows");continue
            print(panel,tag,r["n"],r["input"]["counts"],r["positive"]["counts"],r["both"]["counts"],
                  [float("%.3g"%r[i]) for i in ("rebuild","residual","nonlinear_axis")])
        for j,info in one.items():print(panel,j,info["rank"]["counts"],info["even"])
    save("curve.json",data)
