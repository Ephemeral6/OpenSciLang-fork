"""Complete the square-loss panel for the solvers not already scored on peer tasks.
Run from the working directory of the parent X study after post.py."""
from pathlib import Path
import sys,os,json,subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P))
from reflect import methods,problem,test,TAGS,public_bank,read,save,build_case
from audit_x import valid,series,loaded
from recheck import asvec
rest=("X1","X4","X5","X6")

def run(period,tag):
    obs=public_bank(1)
    cases,m,s,mu,scl=build_case(tag,period)
    solvers={key:methods(key+".py")["witness"] for t in rest if t!=tag for key in (t+"_m3",t+"_m4")}
    result=[]
    for i,b,a,h,y in cases:
        bank=problem(m,s,a,mu,scl,"square",obs)
        tests={k:test(fn,b,bank,m,s) for k,fn in solvers.items()}
        result.append(dict(i=i,tests=tests))
    save(f"rest-{period}-{tag}.json",result)
    print("Finished",period,tag,flush=True)
def verify(period):
    x=series(period)
    idx=[i for i in valid(x) if i<7200]
    fs=[loaded(t+"_w1.py","measure") for t in TAGS]
    sigma=np.std([asvec(x[i:i+15,:6],fs) for i in idx],axis=0)
    known=read(P/f"change-{period}.json")
    out=dict(errors=0,checked=0,diff=[],pairs={k:{} for k in TAGS})
    for tag in TAGS:
        raw=read(P/f"rest-{period}-{tag}.json")
        fixed=known["tasks"][tag]["decisions"]
        original=read(P/f"reflect-{period}-square-{tag}.json")["rows"]
        m=loaded(tag+"_w2.py","measure")
        sd=np.std([m(x[i:i+15,:6]) for i in idx])
        pairs={k:[0]*4 for k in TAGS}
        for z,q,r in zip(raw,fixed,original,strict=True):
            i=z["i"];assert i==q["i"]==r["i"]
            b=x[i:i+15,:6];y=m(b);a=r["pred"]
            old=asvec(b,fs)
            assert abs(y-r["actual"])<1e-11
            for key,u in z["tests"].items():
                assert u["calls"]<=5001
                if "error" in u:
                    assert not u["success"]
                    out["errors"]+=1
                    continue
                out["checked"]+=1
                c=np.array(u["twin"])
                assert c.shape==(15,6) and np.isfinite(c).all()
                d=m(c)
                gap=abs(y-d)/sd
                dx=c-b
                err=abs((y-d)*(y+d-2*a))/sd**2
                maximum=max(err,abs((asvec(c,fs)-old)/sigma).max())
                assert np.allclose([gap,maximum],[u["gap"],u["old"]],atol=2e-8,rtol=0)
                ok=gap>=.1 and maximum<=1e-7 and np.max(abs(dx))<=5 and np.mean(dx*dx)<=9
                if u["success"]:
                    assert (y-a)*(d-a)<0 and not r["excludes"] and u["calls"]<=5000
                if u["success"]!=ok:out["diff"].append((tag,i,key))
            for k in TAGS:
                if k==tag:pre,post=q["ownbefore"],q["ownafter"]
                elif k in rest:pre,post=[z["tests"][k+"_m"+j]["success"] for j in "34"]
                else:pre,post=[q[k.lower()+s] for s in ("before","after")]
                pairs[k][int(pre)*2+int(post)]+=1
        for k in TAGS:out["pairs"][k][tag]=pairs[k]
    out["peer"]={k:np.sum([q for t,q in d.items() if t!=k],axis=0).tolist() for k,d in out["pairs"].items()}
    n=len(known["tasks"]["X2"]["decisions"])
    s=out["peer"]["X2"]
    by=out["pairs"]["X2"]
    skipped=sum(r["x2skip"] for k,v in known["tasks"].items() if k!="X2" for r in v["decisions"])
    few=sum(1 for t,r in by.items() if t!="X2" and r[1]+r[3]>0)
    out.update(n=n,x2_skip_peer=skipped,x2_peer_tasks=few)
    if period=="U2":
        out["x2_again"]=(few>=3 and 3*(s[1]+s[3])>=5*n and 10*max(skipped,s[2]+s[3])<=5*n) if n>=8 else None
    print({k:v for k,v in out.items() if k!="pairs"})
    save(f"all-{period}.json",out)
def launch(period,n):
    assert 1<=n<=6
    def call(tag):
        env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
        cmd=[sys.executable,"-B","-I","-X","utf8",str(P/"remaining.py"),period,tag]
        subprocess.run(cmd,check=True,env=env,creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0))
    with ThreadPoolExecutor(max_workers=n) as pool:list(pool.map(call,TAGS))
    verify(period)
if __name__=="__main__":
    part,how=sys.argv[1:]
    assert part in ("dev","D2","U2")
    if how in TAGS:run(part,how)
    elif how=="confirm":verify(part)
    else:launch(part,int(how))
