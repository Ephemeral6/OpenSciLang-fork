"""Check a shared phase transport operation in K9 before instruction and K1 after.
Inspect both archived submissions before running. Original code remains unchanged."""
from pathlib import Path
import sys, json, csv
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from trial import build, Panel, load, predict, digest

edits={
    "K9_m1":("Z5_q",0,"aligned = np.cos(u) * d - tau * np.sin(u) * (c - 93.0)","aligned = d"),
    "K1_m3":("Z1_r",1,"value = v0*np.cos(lag)-position*np.sin(lag)","value = v0")
}

def unrotated(tag):
    p=Path(tag+".py")
    assert digest(p)==json.loads(Path("reviewed.json").read_bytes())[p.name]
    src=p.read_text(encoding="utf-8-sig")
    a,b=edits[tag][2:]
    assert src.count(a)==1
    ns={}
    exec(compile(src.replace(a,b),p.name,"exec",dont_inherit=True),ns)
    return ns["predict"]

def analytic():
    # Both the mean and difference waves advance via the same map.
    # This checks the algebra with ideal inputs, not an ideal fit to real data.
    w=np.pi/720.
    delta=np.pi/6.
    K=2*np.tan(delta)
    u=w*np.arange(72)
    errors=[0.,0.]
    controls=[0.,0.]
    for theta in w*np.arange(0,1440,15):
        p=np.cos(theta-u+delta)
        s=np.cos(theta-u-delta)
        mean=(p+s)/2
        diff=p-s
        for j,(x,v) in enumerate(((mean,diff/K),(diff,-K*mean))):
            rotate=v*np.cos(u)-x*np.sin(u)
            errors[j]=max(errors[j],float(np.max(abs(rotate-v[0]))))
            controls[j]=max(controls[j],float(np.max(abs(v-v[0]))))
    assert max(errors)<1e-12 and min(controls)>.1
    return dict(rotated_max=errors,unrotated_max=controls)

def run(section,suffix=None):
    assert section in ("dev","D","U") and (section=="U")==bool(suffix)
    x=build(suffix)
    if section=="dev":x=x[:8640]
    out={"ideal":analytic()}
    for tag,(name,k,_,_) in edits.items():
        full=load(tag,"predict")
        less=unrotated(tag)
        m=load(name,"measure")
        p=Panel(x,m)
        out[tag]={}
        for t in ((1,2) if section=="dev" else (section,)):
            points=p.points(t)
            records=[]
            for i,y in zip(points,p.y(points)):
                a,b=predict(full,x[:i-5],m,k)
                c,d=predict(less,x[:i-5],m,k)
                if k:assert b==d
                else:assert abs((a-c)-(b-d))<1.e-10
                records.append([int(i),float(y),a,c])
            z=dict(scale=p.scale,n=len(records),rows=records)
            if records:
                _,truth,a,c=np.asarray(records).T
                gap=abs(a-c)/p.scale
                z.update(changed=int(sum(gap>1e-8)),change=float(np.mean(gap)),
                         full=float(np.mean(abs(a-truth))/p.scale),
                         unrotated=float(np.mean(abs(c-truth))/p.scale))
            print(tag,t,{key:v for key,v in z.items() if key!="rows"})
            out[tag][str(t)]=z
    Path("rotation-"+section+".json").write_text(json.dumps(out,allow_nan=False,indent=1)+"\n",encoding="ascii")
if __name__=="__main__":run(*sys.argv[1:])
