"""Scoring of independent questions and responses, run after all programs lock.
Only the previously reviewed code on the allowlist can be called. Read each
program before running any of them. This is not an isolation mechanism.
"""
from pathlib import Path
from statistics import mean
import numpy as np
import argparse,itertools,json
import experiment as E

SITES=("A","B","C")
STAGES=(1,2,3)


def reference_choice():
    val=np.vstack([E.panel(v) for v in ("v1","v2")])
    choices=E.baselines(E.panel("train"),val[:,:4])
    scores={k:E.describe(val[:,4:],v) for k,v in choices.items()}
    return {"choice":min(scores,key=lambda k:scores[k]["mse"]),
            "shape_choice":min(scores,key=lambda k:scores[k]["shape_mse"]),"validation":scores}


def calibration(tags):
    y=E.training(1)[:,4:]
    answers={}
    z={}
    valid=[]
    for tag in tags:
        q=E.measure(tag,y)
        sd=float(q.std())
        answers[tag]=dict(answers=q.tolist(),mean=float(q.mean()),sd=sd)
        if sd>1.e-6:
            valid.append(tag)
            z[tag]=(q-q.mean())/sd
    clusters=[]
    for tag in valid:
        others=[c for c in clusters if min(np.max(abs(z[tag]-z[c[0]])),np.max(abs(z[tag]+z[c[0]])))<=1.e-8]
        if others:others[0].append(tag)
        else:clusters.append([tag])
    corr=np.corrcoef(np.stack([z[t] for t in valid])) if len(valid)>1 else np.array([[1.]])
    return dict(tags=list(tags),valid=valid,questions=answers,clusters=clusters,correlation=corr.tolist())


def record(Y,P,cal):
    assert Y.shape==P.shape
    res=E.describe(Y,P)
    res["curve"]=P.tolist()
    entries={}
    for t in cal["valid"]:
        q=E.measure(t,Y)
        p=E.measure(t,P)
        err=((q-p)/cal["questions"][t]["sd"])**2
        entries[t]=dict(measured=q.tolist(),forecast=p.tolist(),mse=float(err.mean()),terms=err.tolist())
    res["q"]=entries
    return res


def taskset(cal,skip=None,dedup=False):
    groups=cal["clusters"] if dedup else [[k] for k in cal["valid"]]
    return [[k for k in g if k!=skip] for g in groups if any(k!=skip for k in g)]


def losses(rec,cal,skip=None,dedup=False):
    tasks=taskset(cal,skip,dedup)
    if not tasks:raise ValueError("No valid independent questions")
    return np.mean([np.mean([rec["q"][k]["terms"] for k in g],axis=0) for g in tasks],axis=0)


def total(rec,cal,skip=None,dedup=False):
    return float(np.mean(losses(rec,cal,skip,dedup)))


def score_model(tag,stage,train,x,y,cal):
    a,b=E.predict(tag,stage,train,x)
    # Hold the first predictor's level, remove any condition-dependent change of shape.
    common=train[:,4:].mean(0)
    only=common-common.mean()+a.mean(1,keepdims=True)
    return dict(main=record(y,a,cal),ablation=record(y,b,cal),level=record(y,only,cal))


def base_models(stage,ref,cal):
    tr=E.training(stage)
    sites={}
    for site in SITES:
        test=E.panel(site)
        x,y=test[:,:4],test[:,4:]
        baseline=E.baselines(tr,x)
        selected=dict(selected=ref["choice"],fixed=E.FIXED,shape=ref["shape_choice"])
        sites[site]={k:record(y,baseline[v],cal) for k,v in selected.items()}
    return sites


def gain(p,b):
    return 1-p/b if b else None


def row(rec,baselines,all_records,cal,tag,dedup=False):
    def loss(r):return total(r,cal,tag,dedup)
    p=loss(rec["main"])
    comparison={"ablation":loss(rec["ablation"]),"level":loss(rec["level"])}
    comparison.update({k:loss(r) for k,r in baselines.items()})
    comparison.update({name:loss(all_records[name]["main"]) for name in ("R5","R6") if name!=tag and name in all_records})
    g={k:gain(p,b) for k,b in comparison.items()}
    possible=tag in E.ORIGINS[:4] and all(k in comparison for k in ("R5","R6")) and len(cal["valid"])>=3
    passed=None
    if possible:
        passed=all(g[k] is not None and g[k]>=.1 for k in ("selected","R5","R6")) and p<comparison["ablation"]
    return dict(loss=p,relative=g,other=comparison,meets=passed,
         q_self=rec["main"]["q"].get(tag,{}).get("mse"),mse=rec["main"]["mse"],
         shape=rec["main"]["shape_mse"],level=rec["main"]["average_level"])


def score_authors(tags=E.ORIGINS):
    ref=reference_choice()
    cal=calibration(tags)
    stages={}
    for stage in STAGES:
        training=E.training(stage)
        reference=base_models(stage,ref,cal)
        site_result={}
        for site in SITES:
            test=E.panel(site)
            records={t:score_model(t,stage,training,test[:,:4],test[:,4:],cal) for t in tags}
            def compare(dedup):
                return {t:row(v,reference[site],records,cal,t,dedup) for t,v in records.items()}
            site_result[site]=dict(baselines=reference[site],records=records,summary=compare(False),
                                    clusters=compare(True))
        stages[str(stage)]=site_result
    passes={tag:all(stages["3"][s]["summary"][tag]["meets"] for s in ("A","B"))
            for tag in tags if tag in E.ORIGINS[:4]}
    if len(cal["valid"])<3 or not set(("R5","R6"))<=set(tags):passes=None
    return dict(reference=ref,calibration=cal,stages=stages,passes=passes)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,default=Path("replay.json"))
    cfg=p.parse_args()
    result=score_authors()
    print(result["reference"]["choice"],result["calibration"]["clusters"],result["passes"])
    with cfg.out.open("x",encoding="utf8") as f:json.dump(result,f,allow_nan=False,separators=(",",":"))
