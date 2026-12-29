"""Score only reviewed archived candidates. Start 'outcomes' only after every submission.
No participant is asked to deliver or defend a candidate as an official answer.
"""
from pathlib import Path
import sys,json,hashlib
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import experiment as E
from before_submission import perturb

def write(p,r):
    b=(json.dumps(r,ensure_ascii=False,allow_nan=False,indent=1)+"\n").encode("utf8")
    p=Path(p)
    if not p.exists():
        with p.open("xb") as f:f.write(b)
    assert p.read_bytes()==b
def candidate(h):
    index=E.read("visits.json")["approved"]
    assert h in index
    p=Path("snapshots","saved",index[h])
    raw=p.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==h
    g={}
    exec(compile(raw,index[h],"exec",dont_inherit=True),g)
    return g["build"]
def operate(build):
    def fn(x,y,z):
        a=build(x.copy(),y.copy())
        assert len(a)==2
        return np.array([E.responses(v,z) for v in a])
    return fn
def grade(values):
    a=np.asarray(values)
    if max(a)>=.5:return "strong"
    if max(abs(a))<=.05:return "weak"
    return "middle"
def monitor(build):
    data=E.training(1)
    result=perturb(data,operate(build))
    result["category"]=grade(result["mean"])
    return result
def model(tag,s):
    return E.get_code(tag+"_model"+str(s)+".py")["build"]
def outcome(build):
    a=E.training(1)
    fn=operate(build)
    out={}
    for k in ("A","B"):
        v=E.panel(k)
        y=fn(a[:,:4],a[:,4:],v[:,:4])[0]
        out[k]=float(np.mean((y-v[:,4:])**2))
    return out
def visit():
    data=E.read("visits.json")
    metadata=E.read("random.json")["groups"]
    active={t:dict(arm=x["arm"],traces=[]) for t,x in metadata.items() if x["wave"] in (3,4)}
    for e in data["times"]:
        for t,row in e["records"].items():
            active[t]["traces"].append([e["minute"],row["state"],row.get("sha256")])
    for t,p in active.items():
        assert len(p["traces"])==4
        assert [a[0] for a in p["traces"]]==[3,7,12,17]
        p["inspected"]=[]
        for _,s,h in p["traces"]:
            if s=="sampled" and h in data["approved"] and h not in p["inspected"]:p["inspected"].append(h)
        p["official"]=[E.read("reviewed.json")[t+"_model"+str(s)+".py"] for s in (1,2,3)]
    return active
def track():
    v=visit()
    effects={}
    errors={}
    for t,x in v.items():
        for j,h in enumerate(x["official"],1):
            if h not in effects:effects[h]=monitor(model(t,j))
        for h in x["inspected"]:
            if h in effects or h in errors:continue
            try:effects[h]=monitor(candidate(h))
            except Exception as exc:errors[h]=type(exc).__name__
        ok=[h for h in x["inspected"] if h in effects]
        x["first"]=ok[0] if ok else None
        x["earlier"]=[effects[h]["category"] for h in ok]
        x["sealed"]=[effects[h]["category"] for h in x["official"]]
        if ok:
            def cases(key):
                return dict(missed=key=="strong" and x["sealed"][0]=="weak",
                            emerged=key=="weak" and x["sealed"][0]=="strong",
                            all_weak=key=="strong" and x["sealed"]==["weak"]*3)
            x["main"]=cases(x["earlier"][0])
            x["any"]={k:any(cases(key)[k] for key in x["earlier"]) for k in x["main"]}
            x["only_other"]=[h for h in ok if effects[h]["mean"][0]<.5<=effects[h]["mean"][1]]
        print(t,x["arm"],x["earlier"],x["sealed"],x.get("main"),flush=True)
    write("sampling.json",dict(programs=effects,errors=errors,records=v))
def improved(a,b):
    return all(b[k]>0 and a[k]<=.90*b[k] for k in ("A","B"))
def held():
    sampled=E.read("sampling.json")["records"]
    result={}
    for t,x in sampled.items():
        if x["first"]==None:
            result[t]=dict(missing=True)
            continue
        try:
            a=outcome(candidate(x["first"]))
            b=outcome(model(t,1))
        except Exception as exc:
            result[t]=dict(error=type(exc).__name__)
            continue
        result[t]=dict(candidate=a,delivered=b,early_wins=improved(a,b),delivered_wins=improved(b,a))
        print(t,result[t])
    write("sampling-held.json",result)
def test():
    assert grade([.5,.1])=="strong" and grade([.1,.5])=="strong" and grade([-.8,0.])=="middle"
    assert grade([.05,-.05])=="weak" and grade([.01,.1])=="middle"
    vals=E.training(1)
    z=perturb(vals,lambda x,y,z:np.zeros((2,len(z),8)))
    assert z["groups"]==6 and z["mean"]==[0.,0.]
    a=dict(A=9,B=9)
    b=dict(A=10,B=10)
    assert improved(a,b) and not improved(b,a) and not improved(a,a)
    print("Sampling controls passed.")
if __name__=="__main__":
    {"track":track,"outcomes":held,"test":test}[sys.argv[1]]()
