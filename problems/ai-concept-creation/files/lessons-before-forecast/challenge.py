"""Supplement after inspecting easy-question development feedback. See challenge.md."""
import csv,sys,json
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from trial import build, Panel, load, phase, value, stats, STAGES

names=("last","increments","local")

def alternatives(p,i):
    x=p.x
    anchor=x[i-6,:6]
    last=value(p.measure(np.tile(anchor,(15,1))))
    candidates=p.good[(p.good>=15)&(p.good+15<=i-5)]
    candidates=candidates[x[candidates-6,6:].all(axis=1)]
    if not len(candidates):
        return [last]*3
    yy=np.asarray([value(p.measure(anchor+(x[j:j+15,:6]-x[j-6,:6]))) for j in candidates])
    mask=phase(candidates,i)
    mid=float(np.median(yy))
    return [last,mid,float(np.median(yy[mask])) if mask.any() else mid]

def evaluate(stage,suffix=None):
    assert (stage=="D" and suffix is None) or (stage=="U" and suffix)
    x=build(suffix)
    out={}
    with open(f"challenge-{stage}.csv","w",encoding="ascii",newline="") as stream:
        wr=csv.writer(stream)
        wr.writerow(["question","start","true","selected",*names])
        for k in range(1,7):
            for key in ("q","r"):
                name=f"Z{k}_{key}"
                p=Panel(x,load(name,"measure"))
                dev=np.r_[p.points(1),p.points(2)]
                I=p.points(stage)
                if not len(I):continue
                v=np.array([alternatives(p,i) for i in dev])
                c=abs(v-p.y(dev)[:,None]).mean(axis=0)/p.scale
                choose=names[int(np.argmin(c))]
                ans=np.array([alternatives(p,i) for i in I])
                y=p.y(I)
                for i,t,row in zip(I,y,ans):
                    wr.writerow([name,i,t,choose,*row])
                out[name]=dict(selected=choose,dev=dict(zip(names,map(float,c))),
                               errors={n:stats(a,y,p.scale) for n,a in zip(names,ans.T)})
                print(name,choose,out[name]["errors"][choose]["standard"],flush=True)
    Path(f"extra-{stage}.json").write_text(json.dumps(out,allow_nan=False,indent=1)+"\n",encoding="ascii")

if __name__=="__main__":evaluate(*sys.argv[1:])
