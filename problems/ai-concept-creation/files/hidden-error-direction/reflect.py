"""Can signed forecast errors switch sides when keeping their loss unchanged?
Run from a prepared working copy of the parent X study. Inspect all source first.
Output goes beside this file. The constructor only gets numerical callbacks."""
from pathlib import Path
import sys,hashlib,json,time
import numpy as np
DEST=Path(__file__).resolve().parent
sys.path.insert(0,str(Path.cwd()))
from expansion import build,starts,public_bank,instrument,code,methods,TAGS,PANELS
from assay import test,forecast
from tool import witness as generic

VERSIONS=("early","free","local","flip","generic","oracle","own")
LOSSES=("square","absolute")
EPS=1.e-7

def read(p):return json.loads(Path(p).read_bytes())
def save(name,data):
    with (DEST/name).open("w",encoding="utf-8",newline="\n") as f:
        json.dump(data,f,separators=(",",":"),allow_nan=False)
        f.write("\n")
def case_loss(w,a,s,loss):
    r=(w-a)/s
    return r*r if loss=="square" else abs(r)
def limits(y,a,h,s,loss):
    r=(y-a)/s
    cap=abs(r)+np.hypot(r,np.sqrt(EPS)) if loss=="square" else 2*abs(r)+EPS
    return dict(error=r,excludes=bool(cap<.1),max_gap=float(cap),two_exclude=bool(abs(a-h)/s>EPS/.1))
def edits(mode):
    src=code("X3_m3.py")
    if mode=="local":
        old="            goal = -2.*y/scale"
        new="            return b.copy()"
    elif mode=="flip":
        old="                released = True"
        new="                break"
    else:raise ValueError(mode)
    assert src.count(old)==1
    ns={}
    exec(compile(src.replace(old,new),mode,"exec",dont_inherit=True),ns)
    return ns["witness"]
def with_center(a):
    def solve(b,observe,m,sd):
        # The forecast center is revealed only to this comparator. The last old
        # component is a loss. All preceding components remain in the equations.
        center=np.r_[observe(b)[:-1],(2.*a-m(b))/sd]
        orig=observe(b)
        def evaluate(z):
            bank=observe(z)
            return np.r_[bank[:-1],m(z)/sd]-center,bank[-1]-orig[-1]
        counts=(10,10,10,10,12)
        for trial,n in enumerate(counts):
            y=b.copy()
            if trial:
                u=np.sin((1.27+.17*trial)*np.arange(90)).reshape(15,6)
                y=y+(.04 if trial==1 else .25 if trial==2 else .8)*u
            for it in range(n):
                f,last=evaluate(y)
                if max(abs(f[:-1]))<=EPS and abs(last)<=EPS and abs(m(y)-m(b))>=.1*sd:return y
                A=np.empty((len(f),90))
                for j in range(90):
                    z=y.copy();z.flat[j]+=2.e-6
                    A[:,j]=(evaluate(z)[0]-f)/2.e-6
                norm=np.maximum(np.linalg.norm(A,axis=1),1.e-9)
                step=np.linalg.lstsq(A/norm[:,None],-f/norm,rcond=1.e-6)[0].reshape(15,6)
                step=step/max(1.,np.max(abs(step))/2.,np.sqrt(np.mean(step**2)))
                delta=y-b+step
                nxt=b+delta/max(1.,np.max(abs(delta))/4.999,np.sqrt(np.mean(delta**2))/2.999)
                if np.max(abs(nxt-y))<=1.e-13:break
                y=nxt
            f,last=evaluate(y)
            if max(abs(f[:-1]))<=EPS and abs(last)<=EPS and abs(m(y)-m(b))>=.1*sd:return y
        return b.copy()
    return solve
def ready(tag):
    return dict(early=methods("X3_m2.py")["witness"],free=methods("X3_m3.py")["witness"],
                local=edits("local"),flip=edits("flip"),generic=generic,own=methods(tag+"_m3.py")["witness"])
def endpoints(b):return b[[0,-1],:].reshape(-1)
def build_case(tag,period):
    assert tag in TAGS and period in ("dev","D2","U2")
    suffix={"dev":None,"D2":"bridge","U2":"final"}[period]
    x=build(suffix)
    idx=starts(x,0,7200)
    assert len(idx)==465
    m,_,sd=instrument(tag,2,x)
    a13=np.array([endpoints(x[j:j+15,:6]) for j in idx])
    mu,scl=a13.mean(0),a13.std(0)
    assert min(scl)>1.e-6
    if period=="dev":points=starts(x,7920,8640)[:2]
    else:points=starts(x,*PANELS[period])
    alg=methods(tag+"_m2.py")["predict"]
    if period!="dev":
        raw=read(period+"-"+tag+".json")["2"]["rows"]
        assert points==[row["start"] for row in raw]
    cases=[]
    for t,i in enumerate(points):
        a,h=forecast(alg,x[:i-5],m)
        b=x[i:i+15,:6].copy()
        y=m(b)
        if period!="dev":
            assert max(abs(y-raw[t]["true"]),abs(a-raw[t]["main"]),abs(h-raw[t]["alternative"]))<1.e-10
            a,h=raw[t]["main"],raw[t]["alternative"]
        cases.append((i,b,a,h,y))
    return cases,m,sd,mu,scl
def problem(m,sd,a,mu,scl,loss,obs):
    def evaluate(b):
        return np.concatenate((obs(b),(endpoints(b)-mu)/scl,[case_loss(m(b),a,sd,loss)]))
    return evaluate
def run(tag,period,loss):
    assert loss in LOSSES
    cases,m,s,mu,scl=build_case(tag,period)
    mainbank=public_bank(1)
    functions=ready(tag)
    out=[]
    for i,b,a,h,y in cases:
        bank=problem(m,s,a,mu,scl,loss,mainbank)
        tests={}
        functions["oracle"]=with_center(a)
        row=dict(i=i,actual=y,pred=a,rival=h,**limits(y,a,h,s,loss))
        for k in VERSIONS:
            if tag=="X3" and k=="own":continue
            res=test(functions[k],b,bank,m,s)
            if "error" not in res:
                y_new=m(np.array(res["twin"]))
                res["new"]=float(y_new)
                res["new_error"]=float((y_new-a)/s)
                if res["success"]:
                    assert not row["excludes"] and res["new_error"]*row["error"]<0
                    assert abs(row["error"]+res["new_error"])<=(EPS/.1 if loss=="square" else EPS)+1.e-11
                    if row["two_exclude"] and loss=="square":
                        assert abs(case_loss(y_new,h,s,"square")-case_loss(y,h,s,"square"))>EPS
            tests[k]=res
        out.append(dict(**row,tests=tests))
    result=dict(tag=tag,period=period,loss=loss,s=s,rows=out)
    save(f"reflect-{period}-{loss}-{tag}.json",result)
    print(period,loss,tag,len(out),sum(r["excludes"] for r in out),
          [sum(r["tests"][k]["success"] for r in out) for k in VERSIONS if k!="own" or tag!="X3"],flush=True)

if __name__=="__main__":run(*sys.argv[1:])
