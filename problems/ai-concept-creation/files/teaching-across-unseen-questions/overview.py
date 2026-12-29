"""Compact, direction-preserving view of the author and learner tests."""
from pathlib import Path
import numpy as np
from statistics import mean
import json,sys
import experiment as E

def duration(time):
    out={}
    for prefix in ("R","L"):
        a=np.array([t for k,t in time.items() if k[0]==prefix])
        r=a[:,:,0].astype(int)
        out[prefix]=dict(n=len(a),shortest=r.min(0).tolist(),longest=r.max(0).tolist(),
             total=r.sum(0).tolist(),late=int(a[:,:,1].sum()))
    return out
def participants(tags):
    arms=E.read("random.json")["groups"]
    logs=E.read("exchanges.json")
    notes=E.read("notes.json")
    out=[]
    for k in tags:
        e=arms[k]
        txt=logs[k][0]["question"]
        block=txt.split("【建议开始】")
        content=block[1].split("【建议结束】")[0].strip() if len(block)==2 else ""
        label=notes[k]["note.md"]["1"]
        out.append(dict(tag=k,arm=e["arm"],block=e["block"],length=len(content),
            mentions=any(w in label.lower() for w in ("airfoil","uci","翼型","自噪声"))))
    for b in range(1,9):
        sizes={r["arm"]:r["length"] for r in out if r["block"]==b}
        assert sizes["F"]==0 and sizes["T"]>0 and sizes["G"]>0
    return out
def arm_summary(d):
    out={}
    for m,v in d.items():
        arm={}
        for k,r in v.items():
            arm[k]=dict(control=r["cmean"],treated=r["tmean"],advantage=r["gains"],
                       wins=r["win"],tail=r["tail"],passes=r["clears"])
            if m=="peer":
                c,t=np.array(r["control"]),np.array(r["tutored"])
                delete=np.array([1.-np.delete(t,i,axis=0).mean(0)/np.delete(c,i,axis=0).mean(0) for i in range(8)])
                arm[k].update(min_without_one=delete.min(0).tolist(),max_without_one=delete.max(0).tolist())
        out[m]=arm
    return out
def main():
    auth=E.read("replay.json")
    learners=E.read("outcomes.json")
    indep=E.read("independent.json")
    a=E.read("random.json")["groups"]
    body=dict(timing=duration(indep["timing"]),materials=participants(a),teaching=learners["common_benefit"],
              author_passes=auth["passes"],calibration=auth["calibration"]["clusters"],
              base=auth["reference"]["choice"],shape_base=auth["reference"]["shape_choice"])
    body["tests"]={s:arm_summary(tests) for s,tests in learners["tests"].items()}
    body["early"]=arm_summary({"peer":learners["early_vs_late"]})["peer"]
    body["additional"]={}
    body["authors"]={}
    for site in ("A","B","C"):
        group=learners["data"]["3"][site]
        pp={}
        for name in ("F","G","T"):
            ids=[t for t in a if a[t]["arm"]==name]
            pp[name]={k:mean([group[t][k] for t in ids]) for k in ("mse","shape_mse","average_level","peer","cluster","mentor","all","ablation","level")}
        body["additional"][site]=pp
        authors=auth["stages"]["3"][site]
        body["authors"][site]={k:[r["loss"],r["other"]["ablation"],r["other"]["selected"],r["other"].get("R5"),
                                  r["other"].get("R6"),r["meets"],authors["clusters"][k]["loss"]] for k,r in authors["summary"].items()}
    path=Path("overview.json")
    b=(json.dumps(body,ensure_ascii=False,allow_nan=False,indent=1)+"\n").encode("utf8")
    if not path.exists():
        with path.open("xb") as f:f.write(b)
    assert path.read_bytes()==b
    print(body["timing"],body["teaching"],body["author_passes"])
    print(body["tests"]["3"]["peer"])
if __name__=="__main__":main()
