"""Run after all locks. Read all participant code in packet.json before executing.
Independent reaggregation from curves, manual normalization and assignment swaps."""
import json,math,random,datetime,re
from pathlib import Path
import numpy as np
import experiment as E

def allocation():
    m=E.read("random.json")
    rg=random.Random(m["seed"])
    mentors=("R1","R2","R3","R4","R2","R3","R4","R1")
    groups=[]
    for j,teacher in enumerate(mentors):
        order=list("FGT")
        rg.shuffle(order)
        wave=j//2+1
        ids={}
        for a,arm in enumerate(order):
            name=f"L{wave}{3*(j%2)+a+1}"
            assert m["groups"][name]==dict(wave=wave,block=j+1,mentor=teacher,arm=arm)
            ids[arm]=name
        groups.append((teacher,ids))
    return groups

def chronology():
    logs=E.read("exchanges.json")
    notes=E.read("notes.json")
    def parse(s):return datetime.datetime.strptime(s,"%Y-%m-%d %H:%M:%S UTC")
    results={}
    arms=E.read("random.json")["groups"]
    for tag,events in logs.items():
        assert [e["phase"] for e in events]==[1,2,3]
        d=[]
        for j,e in enumerate(events):
            assert not e["error"] and e["setting"]=="high"
            s=parse(e["start"]);stop=parse(e["stop"])
            limit=re.findall(r"北京时间 ([0-9]{4}-[0-9][0-9]-[0-9][0-9] [0-9][0-9]:[0-9][0-9]:[0-9][0-9])",e["question"])
            assert len(limit)==1
            late=stop>parse(limit[0]+" UTC")-datetime.timedelta(hours=8)
            d.append([int((stop-s).total_seconds()),late])
            if j>0:
                delivered=json.loads(next(s for s in e["question"].splitlines() if s.startswith('{"n":')))
                got=E.feedback(tag,j)
                def same(a,b):
                    if type(a)==dict:
                        assert set(a)==set(b)
                        for k in a:same(a[k],b[k])
                    else:assert math.isclose(a,b,rel_tol=1e-8,abs_tol=1e-9)
                same(got,delivered)
        results[tag]=d
        if tag in arms:
            card=notes[arms[tag]["mentor"]]["lesson.txt"]
            prompt=events[0]["question"]
            assert ("【建议开始】" in prompt)==(arms[tag]["arm"]!="F")
            assert (card[max(card,key=int)].strip() in prompt)==(arms[tag]["arm"]=="T")
    assert len(logs)==30
    return results

def mean(vals):
    return math.fsum(vals)/len(vals)

def check_assignments(tab,groups,tutor_stage,control_stage,arm):
    c=[[tab[str(control_stage)][s][v[arm]]["peer"] for s in ("A","B")] for t,v in groups]
    t=[[tab[str(tutor_stage)][s][v["T"]]["peer"] for s in ("A","B")] for _,v in groups]
    def compare(mask):
        terms=[]
        for j,(v,w) in enumerate(zip(c,t)):
            if (mask>>j)&1:v,w=w,v
            terms.extend(.5*(a-b)/(a+b) if a+b else 0. for a,b in zip(v,w))
        return math.fsum(terms)
    values=[compare(mask) for mask in range(256)]
    return dict(tail=sum(v>=values[0]-1e-12 for v in values),
        win=[sum(a>b for a,b in zip(x,y)) for x,y in zip(zip(*c),zip(*t))],
        cmean=[mean(v) for v in zip(*c)],tmean=[mean(v) for v in zip(*t)])

def run():
    from statistics import pvariance
    allocations=allocation()
    out=E.read("outcomes.json")
    saved=E.read("forecasts.json")
    origins=E.read("replay.json")
    tags=list(E.ORIGINS)+list(E.read("random.json")["groups"])
    tools={k:E.get_code(k+"_question.py")["measure"] for k in E.ORIGINS}
    y0=E.panel("train")[:,4:]
    scale={k:pvariance([float(m(y.copy())) for y in y0]) for k,m in tools.items()}
    assert min(scale.values())>1.e-12
    calls=checks=0
    discrepancy=0.
    def verify(a,b):
        nonlocal checks,discrepancy
        t=np.max(np.abs(np.asarray(a)-np.asarray(b)))
        discrepancy=max(discrepancy,float(t));checks+=1
        np.testing.assert_allclose(a,b,rtol=1.e-8,atol=2.e-9)
    def oldscore(y,p,skip):
        per_question={}
        for k,m in tools.items():
            per_question[k]=mean([(float(m(a.copy()))-float(m(b.copy())))**2 for a,b in zip(y,p)])/scale[k]
        return mean([v for k,v in per_question.items() if k!=skip]),per_question
    for stage in [3,2,1]:
        dat=np.concatenate([E.panel(k) for k in ("train","v1","v2")[:stage]])
        for tag in tags[::-1]:
            build=E.get_code(f"{tag}_model{stage}.py")["build"]
            main,drop=build(dat[:,:4].copy(),dat[:,4:].copy())
            own=tag in tools
            skip=tag if own else E.read("random.json")["groups"][tag]["mentor"]
            for site in ("C","B","A"):
                test=E.panel(site)
                y=test[:,4:]
                if own:
                    group=origins["stages"][str(stage)][site]
                    reported=group["summary"][tag]
                else:reported=out["data"][str(stage)][site][tag]
                for name,f in [("ablation",drop),("main",main)]:
                    p=np.vstack([f(row[:4].copy()) for row in test[::-1]])[::-1]
                    calls+=len(p)
                    ref=group["records"][tag][name]["curve"] if own else saved[f"{tag}_{stage}_{site}_{name}"]
                    verify(p,ref)
                    v,by_question=oldscore(y,p,skip)
                    if name=="main":
                        verify(v,reported["loss" if own else "peer"])
                        mse=mean([float(d@d/8) for d in y-p])
                        verify(mse,reported["mse"])
                        verify(mse,reported["shape"]+reported["level"] if own else reported["shape_mse"]+reported["average_level"])
                        if not own:
                            for k,l in by_question.items():verify(l,reported["per_question"][k])
                    else:verify(v,reported["other"]["ablation"] if own else reported["ablation"])
    tails={}
    for stage in (1,2,3):
        for arm in ("F","G"):
            ref=out["tests"][str(stage)]["peer"][arm]
            calc=check_assignments(out["data"],allocations,stage,stage,arm)
            for k in calc:verify(calc[k],ref[k])
            tails[str(stage)+arm]=calc["tail"]
    for arm in ("F","G"):
        calc=check_assignments(out["data"],allocations,1,3,arm)
        for k in calc:verify(calc[k],out["early_vs_late"][arm][k])
    report=dict(calls=calls,checks=checks,max_abs=discrepancy,tails=tails,timing=chronology())
    Path("independent.json").write_text(json.dumps(report,allow_nan=False,indent=1)+"\n",encoding="ascii")
    print({k:v for k,v in report.items() if k!="timing"})

if __name__=="__main__":run()
