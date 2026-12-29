"""Post hoc diagnostic of one forecast term in the first four pre-instruction programs.
Compute only on source already reviewed. The underlying files remain unchanged."""
import json,csv,sys
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from trial import build,Panel,load,predict,mentor,digest

changes={
    "K1":("weight = 0.5 * np.minimum(1.0, count / 30.0)","weight = np.zeros_like(count)"),
    "K2":("drift = .5 * (phase + np.clip(.047 * (gap + 2.), -1.6, 1.6))","drift = phase"),
    "K3":("w = 0.30 + 0.40 * low","w = 0.0"),
    "K4":("return 0.5 * (spatial + clock)","return clock"),
}

def drop(t):
    name=t+"_m1.py"
    path=Path(name)
    assert digest(path)==json.loads(Path("reviewed.json").read_bytes())[name]
    src=path.read_text(encoding="utf-8-sig")
    old,new=changes[t]
    assert src.count(old)==1,(name,old)
    ns={}
    exec(compile(src.replace(old,new),name,"exec",dont_inherit=True),ns)
    return ns["predict"]

def run(stage,suffix=None):
    assert stage in ("dev","D","U") and (stage=="U")==bool(suffix)
    x=build(suffix)
    if stage=="dev":x=x[:8640]
    result={}
    with open("before-"+stage+".csv","w",newline="",encoding="ascii") as f:
        wr=csv.writer(f)
        wr.writerow(["person","section","start","truth","sd","main","clock_only_drift"])
        for t in changes:
            a=load(t+"_m1","predict")
            b=drop(t)
            m=load(mentor(t)+"_q","measure")
            p=Panel(x,m)
            for period in ([1,2] if stage=="dev" else [stage]):
                I=p.points(period)
                if not len(I):continue
                y=p.y(I)
                vals=np.array([[predict(fn,x[:i-5],m,0)[0] for fn in (a,b)] for i in I])
                for i,v,(s,r) in zip(I,y,vals):wr.writerow([t,period,i,v,p.scale,s,r])
                err=abs(vals-y[:,None])/p.scale
                diff=abs(vals[:,0]-vals[:,1])/p.scale
                out=dict(n=len(I),changed=int((diff>1.e-8).sum()),mean_change=float(diff.mean()),
                         mae=err.mean(axis=0).tolist(),won=int((err[:,0]<err[:,1]).sum()))
                result.setdefault(t,{})[str(period)]=out
    Path("before-"+stage+".json").write_text(json.dumps(result,allow_nan=False,indent=1)+"\n",encoding="ascii")
    for k,z in result.items():
        print(k,[(v["changed"],[round(r,5) for r in v["mae"]]) for v in z.values()])

if __name__=="__main__":run(*sys.argv[1:])
