"""Host intervention after seeing the first-program transfer results on D2."""
from pathlib import Path
import sys,hashlib,json,subprocess,os
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from expansion import build,PANELS,starts,blind_bank,methods,instrument,code,TAGS
from assay import test
import audit_x as A

def altered(direction,old_target,counter):
    assert direction in ("current","original")
    # _search resolves the same global _step, now with a bound measure parameter.
    src=code("X6_m1.py")
    prompt="step = _step(c, mat, base - cur, ids, sign, goal, transform)"
    assert src.count(prompt)==1
    ns={}
    exec(compile(src.replace(prompt,prompt[:-1]+", measure)"),"X6_copy","exec",dont_inherit=True),ns)
    def step(c,mat,diff,ids,sign,goal,transform,measure):
        def slope(fn):
            d=2.e-6
            grad=np.empty(c.size)
            for k in range(c.size):
                p=c.copy();p.flat[k]+=d
                q=c.copy();q.flat[k]-=d
                grad[k]=(fn(p)-fn(q))/(2*d)
            return grad
        new=slope(measure)
        old=slope(old_target)
        counter["first_question"]+=180
        needed=goal-sign*measure(c)
        weight=np.maximum(np.linalg.norm(mat,axis=1),1e-10)
        j=mat/weight[:,None]
        rhs=diff/weight
        def solve(a,v):
            return transform@np.linalg.lstsq(a@transform,v,rcond=3e-7)[0]
        x=solve(j,rhs)
        if min(np.linalg.norm(new),np.linalg.norm(old))>1e-10:
            g=new if direction=="current" else old
            q=sign*g/np.linalg.norm(g)
            h=needed/np.linalg.norm(new)
            if h>0 or q@x<h-1e-8:x=solve(np.vstack((j,q)),np.r_[rhs,h])
        return x.reshape(15,6)
    ns["_step"]=step
    return ns["witness"]
def run(tag,sec):
    assert sec in ("D2","U2") and tag in TAGS[:-1]
    x=build("bridge" if sec=="D2" else "final")
    idx=starts(x,*PANELS[sec])
    m,_,sd=instrument(tag,2,x)
    obs=blind_bank(tag,x)
    f=methods("X6_w1.py")["measure"]
    out=[]
    for i in idx:
        r=dict(i=i)
        for k in ("current","original"):
            cnt=dict(new=0,first_question=0)
            # The new-measurement meter excludes the host's final rescoring.
            def witness(b,observe,measure,scale):
                def count(z):
                    cnt["new"]+=1
                    return measure(z)
                return altered(k,f,cnt)(b,observe,count,scale)
            z=test(witness,x[i:i+15,:6],obs,m,sd)
            r[k]=dict(**z,**cnt)
        out.append(r)
    Path(f"swap-{sec}-{tag}.json").write_text(json.dumps(out,allow_nan=False,separators=(",",":")),encoding="ascii")
    print(tag,sec,len(out),[sum(r[k]["success"] for r in out) for k in ("current","original")],flush=True)
def check(sec):
    x=A.series(sec);idx=A.valid(x)
    f=A.reader();v,_,sd=A.tabulate(x,idx,f)
    result=dict(twins=0,errors=0,roundoff=[],max_recomputed_change=0.,table={})
    tests=[i for i in idx if PANELS[sec][0]<=i<PANELS[sec][1]]
    earlier=A.js(f"later-{sec}.json")["periods"][sec]["X6"]
    for j,t in enumerate(TAGS[:-1]):
        raw=A.js(f"swap-{sec}-{t}.json")
        assert [r["i"] for r in raw]==tests
        saved=dict(n=len(tests),prior=earlier[t]["full"])
        for k in ("current","original"):
            stat={u:sum(r[k][u] for r in raw) for u in ("new","calls","first_question")}
            stat["hits"]=[]
            for row in raw:
                i=row["i"]
                if A.decision(row[k],x[i:i+15,:6],i,j,2,f,sd,v[idx.index(i)],["swap",t,k],result):
                    stat["hits"].append(i)
            saved[k]=stat
        result["table"][t]=saved
    print(result)
    Path(f"swap-{sec}.json").write_text(json.dumps(result,allow_nan=False,indent=1)+"\n",encoding="ascii")
def launch(sec,workers):
    assert sec in ("D2","U2") and 1<=workers<=5
    def turn(tag):
        env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
        subprocess.run([sys.executable,"-B","-I","-X","utf8","swap.py",tag,sec],env=env,check=True,
                       creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(turn,TAGS[:-1]))
    check(sec)
if __name__=="__main__":
    if sys.argv[1] in TAGS:run(*sys.argv[1:])
    elif sys.argv[1]=="check":check(sys.argv[2])
    else:launch(sys.argv[1],int(sys.argv[2]))
