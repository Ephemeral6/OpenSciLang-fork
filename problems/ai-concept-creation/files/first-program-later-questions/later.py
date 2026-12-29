"""Use the frozen first procedural responses on questions not yet set at their submission.
This is a secondary test prompted by the first drafts. See later.zh.md.
Read the reviewed code, both banks and the exact cuts before execution."""
from pathlib import Path
import sys,json,hashlib
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from assay import test
from expansion import TAGS,methods,code,public_bank,blind_bank,instrument,build,starts,PANELS

def js(p):return json.loads(Path(p).read_bytes())
def short(tag):
    name=f"{tag}_m1.py"
    src=code(name)
    rule=js("cuts.json")[tag]
    assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==rule["sha256"]
    # Keep the exact analytic prefix. Stop before numerical linearization.
    cut=rule["before"]
    assert src.count(cut)==1
    assert rule["stop"] in ("    return b.copy()","    return x.copy()","    return base.copy()")
    new=src.replace(cut,rule["stop"]+"\n"+cut)
    ns={}
    exec(compile(new,name+"_trim","exec",dont_inherit=True),ns)
    return ns["witness"]

def run(section,solver):
    assert section in ("D2","U2") and solver in TAGS
    key="bridge" if section=="D2" else "final"
    x=build(key)[:PANELS[section][1]]
    idx=starts(x,*PANELS[section])
    full=methods(solver+"_m1.py")["witness"]
    trim=short(solver)
    bank=public_bank(1)
    def other(b):return np.delete(bank(b),14+TAGS.index(solver))
    out={}
    for tag in (solver,)+tuple(k for k in TAGS if k!=solver):
        target=1 if tag==solver else 2
        m,_,sd=instrument(tag,target,x)
        observe=other if target==1 else blind_bank(tag,x)
        records=[]
        for i in idx:
            r={"i":i}
            for name,fn in (("full",full),("trim",trim)):
                r[name]=test(fn,x[i:i+15,:6],observe,m,sd)
            records.append(r)
        counts={k:sum(int(v[k]["success"]) for v in records) for k in ("full","trim")}
        out[tag]=dict(target=target,n=len(idx),records=records,counts=counts)
        print(section,solver,tag,target,counts,flush=True)
    Path(f"later-{section}-{solver}.json").write_text(json.dumps(out,allow_nan=False,separators=(",",":")),encoding="ascii")

def analyse(section):
    periods=("D2",) if section=="D2" else ("D2","U2")
    result={"periods":{}}
    ok=True
    for period in periods:
        tool=js(f"baseline-{period}.json")
        grid={}
        for z in TAGS:
            runs=js(f"later-{period}-{z}.json")
            row={}
            for t in TAGS:
                d=runs[t]
                n=d["n"]
                assert d["target"]==(1 if z==t else 2)
                assert n==len(d["records"])
                ok=ok and n>=8
                e=dict(n=n,target=d["target"])
                for version in ("full","trim"):
                    stats=[r[version] for r in d["records"]]
                    count=sum(int(a["success"]) for a in stats)
                    assert count==d["counts"][version]
                    e[version]=count
                    e[version+"_errors"]=sum("error" in a for a in stats)
                    e[version+"_queries"]=sum(a["calls"] for a in stats)
                if z!=t:
                    h=tool[t]["M2"]
                    assert n==h["n"]
                    e["generic"]=h["full"]["counts"][-1]
                e["only_full"]=sum(int(a["full"]["success"] and not a["trim"]["success"]) for a in d["records"])
                e["only_trim"]=sum(int(a["trim"]["success"] and not a["full"]["success"]) for a in d["records"])
                row[t]=e
            grid[z]=row
        result["periods"][period]=grid
        for z in TAGS:
            print(period,z,[f'{grid[z][t]["full"]}/{grid[z][t]["trim"]}' for t in TAGS])
    if len(periods)==2 and ok:
        both=result["periods"]
        summary={}
        for z in TAGS:
            def high(t,k):return all(4*both[p][z][t][k]>=3*both[p][z][t]["n"] for p in periods)
            def low(t):return all(4*both[p][z][t]["trim"]<=both[p][z][t]["n"] for p in periods)
            good=[t for t in TAGS if t!=z and high(t,"full")]
            summary[z]=dict(peer=good,stable=len(good)>=4,trim_low=[t for t in good if low(t)],
                            self_w1=high(z,"full"),self_w1_trim_low=low(z),
                            also_generic=[t for t in good if high(t,"generic")])
        result["joint"]=summary
        print(summary)
    Path(f"later-{section}.json").write_text(json.dumps(result,allow_nan=False,indent=1)+"\n",encoding="ascii")

if __name__=="__main__":
    if sys.argv[1]=="report":analyse(sys.argv[2])
    else:run(*sys.argv[1:])
