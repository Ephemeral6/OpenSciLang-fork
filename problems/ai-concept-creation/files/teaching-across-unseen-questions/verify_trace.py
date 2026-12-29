"""Independent reaggregation of the trace readout from the saved probe tensors."""
from pathlib import Path
import json,math,itertools
import numpy as np
import experiment as E
def ranks(a):
    return [t for i,t in enumerate(a) if all(t>v+1.e-10 for j,v in enumerate(a) if i!=j)]
def highest(vals,names):
    y=ranks(vals)
    if len(y)==0:return None
    assert len(y)==1
    return names[vals.index(y[0])]
def cos(x,y):
    x=np.ravel(x);y=np.ravel(y)
    a=math.sqrt(math.fsum(v*v for v in x))
    b=math.sqrt(math.fsum(v*v for v in y))
    if min(a,b)<=1.e-10:return 0.
    return math.fsum(v*w for v,w in zip(x,y))/(a*b)
def tail(scores):
    # scores rows ordered by actual treatment T, G, F.
    s=np.array(scores)
    n=len(s)
    def statistic(idx):
        return math.fsum((s[i,j]-(s[i,(j+1)%3]+s[i,(j+2)%3])/2)/n for i,j in enumerate(idx))
    values=[statistic(seq) for seq in itertools.product(range(3),repeat=n)]
    def swap(col):
        d=s[:,0]-s[:,col]
        return sum(math.fsum(d*sign)/n>=math.fsum(d)/n-1.e-12 for sign in itertools.product([1,-1],repeat=n))
    return dict(avg=values[0],all=sum(v>=values[0]-1.e-12 for v in values),G=swap(1),F=swap(2))
def run():
    data=E.read("trace.json")
    m=E.read("random.json")["groups"]
    teachers=list(E.ORIGINS)[:4]
    tensor={k:np.load("effects-"+k+".npy",allow_pickle=False) for k in (*E.ORIGINS,*list(m))}
    base=(tensor["R5"][1,0]+tensor["R6"][1,0])/2
    checks=0;worst=0.
    def verify(r,q):
        nonlocal checks,worst
        difference=float(np.max(abs(np.array(r)-q)))
        assert difference<1.e-10
        checks+=1;worst=max(worst,difference)
    out={}
    for label,allvals in data["waves"].items():
        stage,kind,center=label.split("-")
        i=0 if stage=="1" else 1
        j=0 if kind=="main" else 1
        b=base if center=="center" else 0.
        ranks0={};scores={}
        for k,z in tensor.items():
            w=[cos(z[i,j]-b,tensor[t][1,0]-b) for t in teachers]
            c=[(4*v-math.fsum(w))/3 for v in w]
            scores[k]=c
            ranks0[k]=highest(w,teachers)
            record=allvals["data"][k]
            verify(w,record["sim"])
            verify(c,record["contrast"])
            assert ranks0[k]==record["first"]
        out[label]={}
        for group,blocks in (("early",range(1,5)),("late",range(5,9))):
            a=[]
            wins=undecided=0
            observed=[0,0,0]
            for blk in blocks:
                ids=[next(k for k,v in m.items() if v["block"]==blk and v["arm"]==arm) for arm in "TGF"]
                t=m[ids[0]]["mentor"]
                v=[scores[k][teachers.index(t)] for k in ids]
                a.append(v)
                guess=highest(v,list("TGF"))
                wins+=int(guess=="T")
                undecided+=int(guess==None)
                for n,name in enumerate(ids):observed[n]+=int(t==ranks0[name])
            test=tail(a)
            r=allvals[group]
            assert wins==r["identified"] and undecided==r["undecided"]
            assert observed==[r["source_by_arm"][k] for k in "TGF"]
            verify(test["avg"],r["rotation"]["avg"])
            assert test["all"]==r["rotation"]["tail"]
            for k in "GF":assert test[k]==r["rotation"]["pairs"][k]["tail"]
            out[label][group]=dict(wins=wins,undecided=undecided,ids=observed,
                    tail={k:float(v) if k=="avg" else int(v) for k,v in test.items()})
    summary=dict(results=out,checks=checks,max_abs=worst)
    print(summary["results"]["3-main-center"],checks,worst)
    value=(json.dumps(summary,allow_nan=False,indent=1)+"\n").encode("ascii")
    q=Path("verified-trace.json")
    if not q.exists():
        with q.open("xb") as f:f.write(value)
    assert q.read_bytes()==value
if __name__=="__main__":run()
