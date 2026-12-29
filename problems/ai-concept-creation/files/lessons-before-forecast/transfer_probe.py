"""Additional receiver diagnostic after the Z3 case. See transfer-probe.zh.md.
Requires factorial.json with the four numerical blocks, from unasked-covariance."""
from pathlib import Path
import json,sys
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from trial import load,build,Panel,predict,mentor

def panel():
    data=json.loads(Path("factorial.json").read_bytes())
    entries=data["observations"]
    keys=[str((v,l)) for v in (1,-1) for l in (1,-1)]
    return [np.asarray(entries[k]["block"],dtype=float) for k in keys]

def contrast(p,sd):
    a,b,c,d=map(float,p)
    result=dict(raw=[a,b,c,d],L=((a+c)-(b+d))/2,V=((a+b)-(c+d))/2,
                joint=((a+d)-(b+c))/2,span=max(p)-min(p))
    result["relative"]={k:float(result[k]/sd) for k in ("L","V","joint","span")}
    return result

def run():
    x=build()[:7200]
    pert=panel()
    out={}
    for j in range(1,13):
        tag="K"+str(j)
        z=mentor(tag)
        records={}
        for k,key in enumerate(("q","r")):
            m=load(z+"_"+key,"measure")
            sd=Panel(x,m).scale
            for stage in ([3] if k else [1,2,3]):
                f=load(f"{tag}_m{stage}","predict")
                q={}
                for i in (7200,7140):
                    h=x[:i-5].copy()
                    h[-16:,6:]=1.
                    val=[]
                    for b in pert:
                        h[-16:,:6]=b
                        val.append(predict(f,h,m,k))
                    a,c=np.array(val).T
                    q[str(i)]=dict(main=contrast(a,sd),alternative=contrast(c,sd))
                records[key+str(stage)]=q
        out[tag]=dict(teacher=z,records=records)
    Path("transfer-probe.json").write_text(json.dumps(out,indent=1,allow_nan=False)+"\n",encoding="ascii")
    for tag,d in out.items():
        print(tag,[format(float(r["7200"]["main"]["relative"]["span"]),".6f") for r in d["records"].values()])

if __name__=="__main__":run()
