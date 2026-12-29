"""Synthetic controls or a numerical benchmark for the X instruments.
Run from a reviewed copy. Each case accesses only the supplied numerical interfaces."""
from pathlib import Path
import json,sys,math
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from tool import witness, no_constraints
from assay import test
from expansion import public_bank, blind_bank, instrument, TAGS, PANELS, starts, build

METHODS={"full":witness,"deleted":no_constraints}
BUDGETS=[92,365,1457,5000]

def run(section,suffix,tag):
    assert section in ("D2","U2") and tag in TAGS
    x=build(suffix)[:PANELS[section][1]]
    idx=starts(x,*PANELS[section])
    series={}
    for level,read in enumerate((public_bank(0),public_bank(1),blind_bank(tag,x))):
        m,_,sd=instrument(tag,1 if level==0 else 2,x)
        results={}
        for name,w in METHODS.items():
            trials=[]
            for i in idx:
                item=test(w,x[i:i+15,:6],read,m,sd)
                item["start"]=i
                assert item["calls"]<=4373
                trials.append(item)
            success=[t for t in trials if t["success"]]
            errors=[t for t in trials if "error" in t]
            def count(budget):return sum(t["calls"]<=budget for t in success)
            results[name]=dict(counts=[count(c) for c in BUDGETS],errors=len(errors),
                               calls=sum(t["calls"] for t in trials),items=trials)
        series["M"+str(level)]=results
        print(section,tag,level,[(k,v["counts"],v["errors"]) for k,v in results.items()],flush=True)
    p=Path(f"tool-{section}-{tag}.json")
    p.write_text(json.dumps(dict(tag=tag,period=section,n=len(idx),budgets=BUDGETS,banks=series),
                            allow_nan=False,separators=(",",":")),encoding="ascii")

def report(section):
    out={}
    for tag in TAGS:
        readers=json.loads(Path(section+"-"+tag+".json").read_bytes())
        obj=json.loads(Path(f"tool-{section}-{tag}.json").read_bytes())
        out[tag]={}
        assert obj["budgets"]==BUDGETS
        for name,d in obj["banks"].items():
            field="blind" if name=="M2" else "seen"
            stages=["1"] if name=="M0" else ["2","3","4"]
            one=dict(n=obj["n"],budgets=BUDGETS)
            for algo,v in d.items():
                one[algo]={k:v[k] for k in ("counts","calls","errors")}
            for s in stages:
                points=readers[s]["rows"]
                full=d["full"]["items"]
                assert [r["start"] for r in points]==[r["start"] for r in full]
                combinations=[0]*4
                for a,b in zip(points,full):
                    combinations[int(a[field]["success"])*2+int(b["success"])]+=1
                one["version"+s]=dict(person_tool_00_01_10_11=combinations,
                                    person_calls=sum(r[field]["calls"] for r in points))
            out[tag][name]=one
    Path(f"baseline-{section}.json").write_text(json.dumps(out,indent=1,allow_nan=False)+"\n",encoding="ascii")
    for k,b in out.items():
        r=b["M2"]
        print(k,r["full"],r["deleted"],r["version3"],r["version4"])

def controls():
    # Do not open history beyond training or access any X rooms.
    data=np.loadtxt("train.csv",delimiter=",",skiprows=1)
    old=public_bank(0)
    extra=lambda v: v[:,0].mean()
    trial=[]
    for i in starts(data,0,7200)[:6]:
        b=data[i:i+15,:6]
        opts={}
        for kind,bank in (("visible",old),("duplicate",lambda a:np.r_[old(a),extra(a)])):
            opts[kind]={}
            for name,w in METHODS.items():
                t=test(w,b,bank,extra,2.)
                assert "error" not in t and t["calls"]<=4373
                assert t["success"]==(kind=="visible" and name=="full"),(i,t)
                opts[kind][name]=[t["success"],t["calls"]]
        trial.append(opts)
    print(trial)
    return trial

if __name__=="__main__":
    if sys.argv[1]=="controls":controls()
    elif sys.argv[1]=="report":report(*sys.argv[2:])
    else:run(*sys.argv[1:])
