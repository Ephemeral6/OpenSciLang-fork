"""Secondary clock interventions on second-round alternatives.
Only run after inspecting the listed participant sources. See no-time.zh.md."""
import hashlib,json,sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import trials as T

def program(tag):
    name=tag+"_m2.py"
    assert tag in T.TRIALS
    raw=Path(name).read_bytes()
    assert T.digest(raw)==T.load("reviewed.json")[name]
    m={}
    exec(compile(raw,name,"exec",dont_inherit=True),m)
    x,t=T.learn(2)
    assert len(x)==553
    return [m["build"](T.fixed(x),T.fixed(c))[1] for c in (t,np.zeros_like(t))]

def panel(fns,tag,ym):
    x,t,_=T.archive(ym)
    values={}
    timed,zero=fns
    for kind,a in (("R",x),("F",T.flat(x))):
        counts={k:[] for k in ("usual","zero","six","twelve","both_zero")}
        gaps={k:0. for k in counts}
        for u,r in zip(t,a,strict=True):
            for key,f,t0 in (("usual",timed,int(u)),("zero",timed,0),("six",timed,int((u+360)%1440)),
                             ("twelve",timed,int((u+720)%1440)),("both_zero",zero,0)):
                z=np.asarray([f(T.fixed(v),t0,kind=="F") for v in (r,r[::-1])],float)
                if key=="usual":ref=z
                assert np.isfinite(z).all()
                counts[key].append(T.point(z[0]-z[1]))
                gaps[key]=max(gaps[key],float(np.max(abs(z-ref))))
        values[kind]={k:dict(**T.compact(v),gap=gaps[k]) for k,v in counts.items()}
    return values

def run(tag):
    models=program(tag)
    d={ym:panel(models,tag,ym) for ym in T.MONTHS}
    allrows=[g for m in d.values() for g in m.values()]
    clock=max(g[k]["gap"] for g in allrows for k in ("zero","six","twelve"))
    joint=max(g["both_zero"]["gap"] for g in allrows)
    minima={k:min(o["F"][k]["accuracy"] for o in d.values()) for k in ("usual","zero","both_zero")}
    result=dict(months=d,query_gap=clock,query_same=clock<=1.e-9,all_zero_gap=joint,
                all_zero_same=joint<=1.e-9,minima=minima,
                sufficient={k:v>.55 for k,v in minima.items()})
    print(tag,clock,joint,minima,flush=True)
    return tag,result

def main(count):
    assert 1<=count<=6
    with ProcessPoolExecutor(max_workers=count) as workers:
        records=dict(workers.map(run,T.TRIALS))
    T.write("no-time.json",records)
if __name__=="__main__":main(int(sys.argv[1]))
