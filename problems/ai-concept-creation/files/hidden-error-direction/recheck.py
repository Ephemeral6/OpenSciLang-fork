"""Recalculate feasibility and all per-example tests with the separate reader.
Use a working X folder with audited source. No new search is performed here."""
from pathlib import Path
import sys,json
import numpy as np
P=Path(__file__).resolve().parent
sys.path.insert(0,str(Path.cwd()))
from audit_x import TAGS,PANELS,series,loaded,earlier,valid

names="early free local flip generic oracle own".split()
def read(n):return json.loads((P/n).read_bytes())
def write(p,a):
    with (P/p).open("w",encoding="utf8",newline="\n") as f:
        f.write(json.dumps(a,allow_nan=False,indent=1)+"\n")
def asvec(b,fs):
    return np.r_[earlier(b),[f(b) for f in fs],b[0],b[-1]]
def check(period):
    x=series(period)
    idx=valid(x);train=[j for j in idx if j<7200]
    tests=[j for j in idx if 7920<=j<8640][:2] if period=="dev" else [j for j in idx if PANELS[period][0]<=j<PANELS[period][1]]
    fs=[loaded(t+"_w1.py","measure") for t in TAGS]
    sig=np.array([asvec(x[i:i+15,:6],fs) for i in train]).std(0)
    assert len(train)==465 and len(sig)==32 and min(sig)>0
    out=dict(period=period,n=len(tests),stats={},different=[],scores=0,inputs=0,
             max_new_errsum=0.,max_abs_errsum=0.,max_old_gap_disagreement=0.)
    for tag in TAGS:
        measure=loaded(tag+"_w2.py","measure")
        s=np.std([measure(x[i:i+15,:6]) for i in train])
        alg=loaded(tag+"_m2.py","predict")
        anchors={i:alg(x[:i-5],measure) for i in reversed(tests)}
        data={}
        for loss in ("square","absolute"):
            st={k:dict(pass_count=0,errors=0,calls=0,maximum=0,hits=[]) for k in names}
            st.update(excluded=[],two_excluded=[],example_count=len(tests),any_success=[],
                      free_after_early=[],early_without_free=[],free_after_flip=[],generic_free=[],
                      free_not_oracle=[],oracle_not_free=[])
            d=read(f"reflect-{period}-{loss}-{tag}.json")
            assert d["tag"]==tag and d["period"]==period and d["loss"]==loss
            assert abs(s-d["s"])<1.e-11 and tests==[z["i"] for z in d["rows"]]
            for rec in d["rows"]:
                i=rec["i"];b=x[i:i+15,:6]
                y=measure(b);a,h=anchors[i];r=(y-a)/s
                assert np.allclose([rec["actual"],rec["pred"],rec["rival"],rec["error"]],[y,a,h,r],atol=1.e-10,rtol=0.)
                old=asvec(b,fs)
                out["scores"]+=1
                # Solve the exclusion bounds for |r| algebraically.
                excluded=abs(r)<(.05-5.e-7 if loss=="square" else .05-5.e-8)
                assert excluded==rec["excludes"] and (abs(a-h)>1.e-6*s)==rec["two_exclude"]
                if excluded:st["excluded"].append(i)
                if rec["two_exclude"]:st["two_excluded"].append(i)
                assert set(rec["tests"])==set(names)-({"own"} if tag=="X3" else set())
                passed={}
                for k,z in rec["tests"].items():
                    q=st[k];assert 0<=z["calls"]<=5001
                    q["calls"]+=z["calls"];q["maximum"]=max(q["maximum"],z["calls"])
                    passed[k]=z["success"]
                    if "error" in z:
                        assert not z["success"]
                        q["errors"]+=1
                        continue
                    out["inputs"]+=1
                    u=np.array(z["twin"])
                    assert u.shape==(15,6) and np.isfinite(u).all()
                    yp=measure(u);rp=(yp-a)/s
                    assert max(abs(yp-z["new"]),abs(rp-z["new_error"]))<1.e-10
                    dif=abs((yp-y)/s)
                    err=abs(rp+r)*dif if loss=="square" else abs(abs(rp)-abs(r))
                    peak=np.max(abs(b-u));rms=np.linalg.norm(b-u)/np.sqrt(90)
                    oldmax=max(abs((asvec(u,fs)-old)/sig).max(),err)
                    delta=float(abs(oldmax-z["old"]))
                    assert delta<2.e-8
                    out["max_old_gap_disagreement"]=max(out["max_old_gap_disagreement"],delta)
                    assert np.allclose([peak,rms,dif],[z["bound"],z["rms"],z["gap"]],rtol=0,atol=1.e-10)
                    ok=peak<=5 and rms<=3 and oldmax<=1.e-7 and dif>=.1
                    if ok!=z["success"]:out["different"].append([loss,tag,i,k,float(oldmax),float(dif)])
                    if z["success"]:
                        assert not excluded and rp*r<0 and z["calls"]<=5000
                        name="max_new_errsum" if loss=="square" else "max_abs_errsum"
                        out[name]=max(out[name],float(abs(rp+r)))
                        if loss=="square" and rec["two_exclude"]:
                            assert abs((yp-y)*(yp+y-2*h))/(s*s)>1.e-7
                        q["pass_count"]+=1;q["hits"].append(i)
                if any(passed.values()):st["any_success"].append(i)
                for stat,k,v in [("free_after_early","free","early"),("early_without_free","early","free"),
                                 ("free_after_flip","free","flip"),("free_not_oracle","free","oracle"),
                                 ("oracle_not_free","oracle","free")]:
                    if passed[k] and not passed[v]:st[stat].append(i)
                if passed["free"] and passed["generic"]:st["generic_free"].append(i)
            if tag=="X3":st["own"]=st["free"].copy()
            data[loss]=st
            print(tag,loss,len(st["excluded"]),[st[k]["pass_count"] for k in names],[st[k]["errors"] for k in names])
        out["stats"][tag]=data
    write("review-"+period+".json",out)
    print("Checks", {k:v for k,v in out.items() if k!="stats"})
    return out
def joint(d,u):
    enough=min(d["n"],u["n"])>=8
    summary=dict(complete=enough)
    for loss in ("square","absolute"):
        good={k:[] for k in names}
        new=[]
        for t in TAGS:
            if t=="X3":continue
            both=[x["stats"][t][loss] for x in (d,u)]
            for k in names:
                if enough and all(2*v[k]["pass_count"]>=v["example_count"] for v in both):good[k].append(t)
            if t in good["free"] and all(4*v[k]["pass_count"]<=v["example_count"] for v in both for k in ("early","local")):
                new.append(t)
        summary[loss]=dict(half=good,added=new,repeated=len(new)>=3 if enough else None)
    print(summary);write("joint-mirror.json",summary)
if __name__=="__main__":
    p=sys.argv[1];assert p in ("dev","D2","U2")
    result=check(p)
    if p=="U2":joint(read("review-D2.json"),result)
