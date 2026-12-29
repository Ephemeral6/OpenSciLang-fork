"""Question transfer, with the frozen eight randomized blocks.
Use only after author and recipient lock. See teaching-plan.zh.md."""
import itertools,json
from pathlib import Path
import numpy as np
import experiment as E
import assess as A

def allocation():
    groups=E.read("random.json")["groups"]
    result={}
    for tag,z in groups.items():
        b=str(z["block"])
        row=result.setdefault(b,dict(mentor=z["mentor"],ids={}))
        assert z["mentor"]==row["mentor"] and z["arm"] not in row["ids"]
        row["ids"][z["arm"]]=tag
    assert len(result)==8
    assert all(set(row["ids"])==set("TGF") for row in result.values())
    return result

def paired(a,b):
    control=np.asarray(a,dtype=float)
    tutored=np.asarray(b,dtype=float)
    assert control.shape==tutored.shape and control.ndim==2 and control.shape[1]==2
    n=len(control)
    assert n>0
    num=control-tutored
    den=control+tutored
    u=np.divide(num,den,out=np.zeros_like(den),where=den!=0).mean(axis=1)
    win=list(map(int,(control>tutored).sum(axis=0)))
    gains=[float(1-y/x) if x>0 else None for x,y in zip(control.mean(0),tutored.mean(0))]
    c=int(sum(np.dot(u,s)>=sum(u)-1.e-12 for s in itertools.product((-1,1),repeat=n)))
    return dict(n=n,control=control.tolist(),tutored=tutored.tolist(),win=win,
        cmean=control.mean(0).tolist(),tmean=tutored.mean(0).tolist(),gains=gains,
        terms=u.tolist(),score=float(u.sum()),tail=c,den=2**n,p=c/(2**n),
        clears=bool(n==8 and min(win)>=6 and all(g is not None and g>=.10 for g in gains)
                    and c/(2**n)<=.05))

def item(rec,cal,teacher):
    def loss(d):return A.total(rec[d],cal,teacher)
    r=rec["main"]
    return dict(peer=loss("main"),cluster=A.total(r,cal,teacher,True),
           all=A.total(r,cal),mentor=r["q"].get(teacher,{}).get("mse"),
           ablation=loss("ablation"),level=loss("level"),mse=r["mse"],
           average_level=r["average_level"],shape_mse=r["shape_mse"],
           per_question={t:obj["mse"] for t,obj in r["q"].items()})

def summarize(out,stage,metric,tstage=None):
    tstage=tstage or stage
    arr={k:[] for k in ("F","G","T")}
    for b,z in out["blocks"].items():
        for a,t in z["ids"].items():
            st=tstage if a=="T" else stage
            arr[a].append([out["data"][str(st)][s][t][metric] for s in ("A","B")])
    return {a:paired(arr[a],arr["T"]) for a in ("F","G")}

def design():
    cal=A.calibration(E.ORIGINS)
    blocks=allocation()
    data={}
    paths={}
    for stage in A.STAGES:
        d={}
        training=E.training(stage)
        for s in A.SITES:
            test=E.panel(s)
            x,y=test[:,:4],test[:,4:]
            d[s]={}
            for b,group in blocks.items():
                for tag in group["ids"].values():
                    rec=A.score_model(tag,stage,training,x,y,cal)
                    d[s][tag]=item(rec,cal,group["mentor"])
                    for k in ("main","ablation"):
                        paths[f"{tag}_{stage}_{s}_{k}"]=np.array(rec[k]["curve"])
        data[str(stage)]=d
    out=dict(data=data,blocks=blocks,valid=cal["valid"],clusters=cal["clusters"])
    out["tests"]={str(stage):{m:summarize(out,stage,m) for m in
        ("peer","cluster","mse","shape_mse","average_level","all","ablation","level")} for stage in A.STAGES}
    out["early_vs_late"]=summarize(out,3,"peer",1)
    enough=min(len(A.taskset(cal,z["mentor"])) for z in blocks.values())>=3
    out["common_benefit"]=all(v["clears"] for v in out["tests"]["3"]["peer"].values()) if enough else None
    return out,paths

if __name__=="__main__":
    out,paths=design()
    Path("outcomes.json").write_text(json.dumps(out,ensure_ascii=True,allow_nan=False,separators=(",",":")),encoding="ascii")
    Path("forecasts.json").write_text(json.dumps({k:v.tolist() for k,v in paths.items()},allow_nan=False,separators=(",",":")),encoding="ascii")
    print("Final",out["common_benefit"])
    for a,row in out["tests"]["3"]["peer"].items():
        print(a,{k:row[k] for k in ("cmean","tmean","win","gains","p")})
