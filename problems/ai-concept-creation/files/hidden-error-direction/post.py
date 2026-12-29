"""Follow-up prompted by X2's fourth-round draft. See post.zh.md.
Run from the X working directory, after reflecting and reviewing the square cases."""
from pathlib import Path
import sys,json,os,subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from reflect import TAGS,save,read,methods,code,test,build_case,problem,public_bank
from audit_x import series,earlier,valid,loaded
from recheck import asvec

def ablate():
    src=code("X2_m4.py")
    target="                    return _fold(b, observe, measure, scale, initial, start, dual)"
    assert src.count(target)==1
    ns={}
    exec(compile(src.replace(target,"                    pass"),"X2_skip","exec",dont_inherit=True),ns)
    return ns["witness"]
def run(tag,period):
    assert period in ("D2","U2","dev") and tag in TAGS
    cases,m,s,mu,scl=build_case(tag,period)
    base=public_bank(1)
    solvers=dict(x2before=methods("X2_m3.py")["witness"],x2after=methods("X2_m4.py")["witness"],
                 x2skip=ablate(),x3after=methods("X3_m4.py")["witness"])
    if tag not in ("X2","X3"):solvers["ownafter"]=methods(tag+"_m4.py")["witness"]
    out=[]
    for i,b,a,h,y in cases:
        bank=problem(m,s,a,mu,scl,"square",base)
        res={k:test(fn,b,bank,m,s) for k,fn in solvers.items() if not(k=="x2before" and tag=="X2")}
        out.append(dict(i=i,tests=res))
    save("post-"+period+"-"+tag+".json",out)
    print(period,tag,len(out),flush=True)
def confirm(period):
    x=series(period)
    idx=valid(x)
    fs=[loaded(t+"_w1.py","measure") for t in TAGS]
    sig=np.array([asvec(x[i:i+15,:6],fs) for i in idx if i<7200]).std(0)
    cases=errors=0
    data={};diff=[]
    for tag in TAGS:
        prior=read(HERE/f"reflect-{period}-square-{tag}.json")
        rows=read(HERE/f"post-{period}-{tag}.json")
        m=loaded(f"{tag}_w2.py","measure")
        sd=np.std([m(x[j:j+15,:6]) for j in idx if j<7200])
        details=[]
        for r,q in zip(rows,prior["rows"],strict=True):
            i=r["i"]
            assert i==q["i"] and abs(sd-prior["s"])<1.e-11
            b=x[i:i+15,:6];v=asvec(b,fs)
            y=m(b);a=q["pred"]
            assert abs(y-q["actual"])<1.e-10
            raw=r["tests"]
            checks={}
            for name,z in raw.items():
                assert z["calls"]<=5001
                if "error" in z:
                    errors+=1
                    assert not z["success"]
                else:
                    t=np.array(z["twin"])
                    assert t.shape==b.shape and np.isfinite(t).all()
                    got=m(t)
                    end=max(max(abs(asvec(t,fs)-v)/sig),abs((got-y)*(got+y-2*a))/sd**2)
                    gap=abs(got-y)/sd
                    bound=abs(t-b).max();rms=np.linalg.norm(t-b)/np.sqrt(90)
                    assert np.allclose([end,gap,bound,rms],[z["old"],z["gap"],z["bound"],z["rms"]],rtol=0,atol=2.e-8)
                    passed=end<=1.e-7 and gap>=.1 and bound<=5 and rms<=3
                    if passed!=z["success"]:diff.append([tag,i,name])
                    if z["success"]:
                        assert (got-a)*(y-a)<0. and not q["excludes"] and z["calls"]<=5000
                    cases+=1
                checks[name]=z["success"]
            prev=q["tests"]
            for label,k in [("x3before","free"),("generic","generic"),("oracle","oracle")]:
                checks[label]=prev[k]["success"]
            checks["ownbefore"]=prev["free" if tag=="X3" else "own"]["success"]
            if tag=="X2":
                checks["x2before"]=checks["ownbefore"]
                checks["ownafter"]=checks["x2after"]
            elif tag=="X3":checks["ownafter"]=checks["x3after"]
            details.append(dict(i=i,**checks))
        pairs={}
        for u,w in [("ownbefore","ownafter"),("x2before","x2after"),("x2skip","x2after"),
                    ("x3before","x3after"),("generic","x2after"),("oracle","x2after")]:
            status=[int(z[u])*2+int(z[w]) for z in details]
            pairs[u+"_"+w]=[status.count(a) for a in range(4)]
        data[tag]=dict(pairs=pairs,decisions=details)
        print(period,tag,pairs)
    print("Rechecked",cases,"errors",errors,"disagreements",diff)
    save("change-"+period+".json",dict(inputs=cases,errors=errors,roundoff=diff,tasks=data))

def launch(period,cores):
    assert period in ("D2","U2","dev") and 1<=cores<=6
    def call(tag):
        env=dict(os.environ,OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1")
        cmd=[sys.executable,"-B","-I","-X","utf8",str(HERE/"post.py"),tag,period]
        subprocess.run(cmd,check=True,env=env,creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0))
    with ThreadPoolExecutor(max_workers=cores) as pool:
        list(pool.map(call,TAGS))
    confirm(period)
if __name__=="__main__":
    if sys.argv[1] in TAGS:run(*sys.argv[1:])
    elif sys.argv[1]=="confirm":confirm(sys.argv[2])
    else:launch(sys.argv[1],int(sys.argv[2]))
