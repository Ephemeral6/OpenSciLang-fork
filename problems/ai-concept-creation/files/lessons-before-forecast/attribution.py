"""Diagnostics added AFTER D and before U. No change to the primary comparison.
How much preceded instruction? Did the largest r contrast come from the teacher's term?
Read the reviewed K3 program first. The changes below operate only on copies."""
import sys,json,itertools
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from trial import Panel,load,predict,build,digest

def allocation_summary(y):
    groups=list(y["groups"].values())
    desc={}
    ratios=[]
    def tail(v):
        signs=np.array(list(itertools.product((-1.,1.),repeat=len(v))))
        return int(sum(signs@v>=np.sum(v)-1.e-12))
    for k in "123":
        a,b=[np.array([g["q"]["scores"][n+k]["standard"] for g in groups]) for n in ("T","G")]
        ratios.append(np.divide(b-a,a+b,out=np.zeros_like(a),where=(a+b)>0))
        desc[k]=dict(T=float(a.mean()),G=float(b.mean()),wins=int(sum(a<b)),
            fraction=float(1-a.mean()/b.mean()) if b.mean()>0 else None,
            contrast=ratios[-1].tolist(),tail=tail(ratios[-1]))
    change=ratios[-1]-ratios[-2]
    leave=[]
    for j in range(len(groups)):
        a,b=[np.array([g["r"]["scores"][n+"3"]["standard"] for i,g in enumerate(groups) if i!=j])
              for n in ("T","G")]
        leave.append(dict(omit=groups[j]["arms"]["Z"],T=float(a.mean()),G=float(b.mean()),
                          fraction=float(1-a.mean()/b.mean()) if b.mean()>0 else None))
    return dict(q=desc,change_sum=float(change.sum()),change_tail=tail(change),omit_r=leave)

def modify(radial,angular):
    p=Path("K3_m3.py")
    assert digest(p)==json.loads(Path("reviewed.json").read_bytes())[p.name]
    src=p.read_text(encoding="utf-8-sig")
    for active,old in [(radial,"0.60*change[k]*radial"),(angular,"0.27*angular")]:
        assert src.count(old)==1
        if not active:src=src.replace(old,"0.0")
    ns={}
    exec(compile(src,"diagnostic_copy","exec",dont_inherit=True),ns)
    return ns["predict"]

def check(section,suffix=None):
    assert section in ("D","U") and (section=="U")==bool(suffix)
    y=json.loads(Path(f"measures-{section}.json").read_bytes())
    if not y["complete"]:return
    out=allocation_summary(y)
    x=build(suffix)
    assert y["groups"]["Z2"]["arms"]["T"]=="K3"
    tools=[modify(bool(i),bool(j)) for i,j in itertools.product(range(2),repeat=2)]
    m=load("Z2_r","measure")
    p=Panel(x,m)
    I=p.points(section)
    yy=p.y(I)
    pred=np.array([[predict(f,x[:i-5],m,1)[0] for f in tools] for i in I])
    assert np.max(abs(pred[:,0]+pred[:,3]-pred[:,1]-pred[:,2]))<1.e-10
    loss=np.mean(abs(pred-yy[:,None]),axis=0)/p.scale
    assert abs(loss[3]-y["groups"]["Z2"]["r"]["scores"]["T3"]["standard"])<1.e-12
    out["K3_r"]=dict(scale=p.scale,order=["neither","angular","radial","both"],loss=loss.tolist(),
                    columns=["start","true","neither","angular","radial","both"],
                    rows=np.column_stack((I,yy,pred)).tolist())
    print(out["q"],out["change_tail"],out["omit_r"],out["K3_r"]["loss"])
    Path(f"attribution-{section}.json").write_text(json.dumps(out,indent=1,allow_nan=False)+"\n",encoding="ascii")

if __name__=="__main__":check(*sys.argv[1:])
