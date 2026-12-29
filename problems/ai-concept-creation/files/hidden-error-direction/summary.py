"""Build a compact pair-level summary of checked results. Run in the X directory.
Scoring of all original, post and remaining records must already have completed."""
from pathlib import Path
import sys,json,hashlib
import numpy as np
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P))
from reflect import TAGS,save,read
from audit_x import loaded,series,valid,earlier

def verify_locks():
    n=0
    for name in ["mirror-lock.json","post-lock.json"]:
        lock=read(P/name)
        for root,key in [(P,"sha256"),(Path.cwd(),"parent")]:
            for s,h in lock[key].items():
                assert Path(s).name==s
                assert hashlib.sha256((root/s).read_bytes()).hexdigest()==h,s
                n+=1
    return n
def summarize(part):
    assert part in ("D2","U2")
    outputs=read(P/f"all-{part}.json")
    report=read(P/f"review-{part}.json")
    post=read(P/f"change-{part}.json")
    assert not (report["different"] or outputs["diff"] or post["roundoff"])
    n=report["n"]
    summ=dict(verified_input_digests=verify_locks(),n=n,authors={},witness_count={},cost={},samples=[])
    x=series(part);train=[i for i in valid(x) if i<7200]
    f=[loaded(t+"_w1.py","measure") for t in TAGS]
    def old(b):return np.array(earlier(b)+[m(b) for m in f]+list(b[0])+list(b[14]))
    scale=np.array([old(x[i:i+15,:6]) for i in train]).std(0)
    for author,targets in outputs["pairs"].items():
        prior=sum(pair[2]+pair[3] for pair in targets.values())
        late=sum(pair[1]+pair[3] for pair in targets.values())
        own=targets[author]
        summ["authors"][author]=[prior,late,prior-own[2]-own[3],late-own[1]-own[3]]
        assert all(sum(r)==n for r in targets.values())
    for tag in TAGS:
        m=loaded(tag+"_w2.py","measure")
        s=np.std([m(x[i:i+15,:6]) for i in train])
        r=read(P/f"reflect-{part}-square-{tag}.json")["rows"]
        t=read(P/f"post-{part}-{tag}.json")
        other=read(P/f"rest-{part}-{tag}.json")
        count=dict(any=0,prior=0,after=0,both=0,exclusive_x2=0,two_exclude=0)
        cost={}
        for a,b,d in zip(r,t,other,strict=True):
            assert a["i"]==b["i"]==d["i"]
            i=a["i"];orig=x[i:i+15,:6]
            fixed=a["pred"];true=m(orig)
            if a["two_exclude"]:count["two_exclude"]+=1
            prev=[];late=[]
            methods={**a["tests"],**b["tests"],**d["tests"]}
            if tag=="X3":methods["own"]=methods["free"]
            if tag=="X2":methods["x2before"]=methods["own"]
            if tag in ("X2","X3"):methods["ownafter"]=methods[tag.lower()+"after"]
            for author in TAGS:
                if author==tag:labels=("own","ownafter")
                elif author=="X2":labels=("x2before","x2after")
                elif author=="X3":labels=("free","x3after")
                else:labels=(author+"_m3",author+"_m4")
                pre,next_=[methods[k]["success"] for k in labels]
                if pre:prev.append(author)
                if next_:late.append(author)
            count["any"]+=int(any(v["success"] for v in methods.values()))
            count["prior"]+=int(bool(prev));count["after"]+=int(bool(late))
            count["both"]+=int(bool(prev and late))
            count["exclusive_x2"]+=int(not prev and late==["X2"])
            for name in ("early","free","local","flip","x2before","x2after","x2skip","x3after","generic","oracle"):
                cost[name]=cost.get(name,0)+methods[name]["calls"]
            z=methods["x2after"]
            if z["success"]:
                trial=np.array(z["twin"])
                delta=m(trial)-fixed
                new_loss=(delta/s)**2
                value=dict(task=tag,i=i,truth=true,center=fixed,twin=m(trial),score=((true-fixed)/s)**2,
                           other_score=new_loss,old=float(max(abs((old(orig)-old(trial))/scale))),
                           bound=float(max(abs(orig-trial).ravel())),rms=float(np.sqrt(np.mean((orig-trial)**2))),
                           previous=prev,later=late,oracle=methods["oracle"]["success"])
                assert value["old"]<=1.e-7 and delta*(true-fixed)<0. and abs(value["score"]-new_loss)<=1.e-7
                summ["samples"].append(value)
        summ["witness_count"][tag]=count
        summ["cost"][tag]=cost
    save("panel-"+part+".json",summ)
    print(summ["authors"],summ["witness_count"])
    print("Tried",len(summ["samples"]),"X2 final successes")
    if summ["samples"]:print("First",summ["samples"][0])
if __name__=="__main__":summarize(sys.argv[1])
