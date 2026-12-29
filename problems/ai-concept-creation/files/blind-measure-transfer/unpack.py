"""Check commitments and materialize only fixed, reviewed names.
No model code is imported or executed here.
"""
from pathlib import Path
import random
import json
import argparse
from hashlib import sha256


def extract(prior,src,check):
    def read(p):return json.loads(Path(p).read_bytes())
    def verify(ok,where):
        if not ok:raise ValueError(where)
    old=read(prior/"new_lock.json")
    for key in ("design.zh.md","allocation.json","prompts.json"):
        file=(prior/key if key=="design.zh.md" else Path(key))
        verify(sha256(file.read_bytes()).hexdigest()==old[key],key)
    previous=read(src/"submissions.json")
    for key in ("P1-question.txt","P1-lesson.txt"):
        verify(sha256(previous[key].encode()).hexdigest()==old[key],key)
    config=read("allocation.json")
    for key,value in config["sha256"].items():
        verify(old[key]==value,key)
    rng=random.Random(config["seed"])
    rooms=["S"+str(k) for k in range(1,7)]
    arms=[]
    for _ in range(2):
        v=["numbers","question","card"]
        rng.shuffle(v)
        arms.extend(v)
    verify(dict(zip(rooms,arms))==config["arms"],"assignment")
    logs=read("exchanges.json")
    forecasts=read("forecasts.json")
    questions=read("prompts.json")
    allow=read("approved.json")
    files=read("packet.json")
    names=[]
    for tag,condition in zip(rooms,arms):
        logs0=logs[tag][0]
        for k,v in questions[tag].items():verify(logs0[k]==v,tag)
        first=logs0["question"]
        q=previous["P1-question.txt"].strip().replace("\r\n","\n")
        lesson=previous["P1-lesson.txt"].strip().replace("\r\n","\n")
        verify((q in first.replace("\r\n","\n"))==(condition!="numbers"),tag)
        verify((lesson in first.replace("\r\n","\n"))==(condition=="card"),tag)
        supplement=logs[tag][2]
        verify(lesson in supplement["question"].replace("\r\n","\n"),tag)
        verify(supplement["start"]>=logs[tag][1]["stop"],tag)
        verify(Path("later.csv").read_text(encoding="ascii").strip() in supplement["question"].replace("\r\n","\n"),tag)
        names.extend([tag+"_first.py",tag+"_final.py"])
        if forecasts[tag] is not None:
            names.append(tag+"_future.py")
            verify(json.loads(files[tag+"-forecast.json"])==forecasts[tag],tag)
    verify(set(names)==set(allow),"approved sources")
    for k in names:
        b=files[k].encode("utf8")
        verify(sha256(b).hexdigest()==allow[k],k)
        p=Path(k)
        verify(not p.is_symlink() and (not p.exists() or p.read_bytes()==b),k)
    print("Previous digests, assignment, exposures and",len(names),"source hashes agree.")
    if not check:
        for k in names:
            if not Path(k).exists():
                with Path(k).open("xb") as f:f.write(files[k].encode("utf8"))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--prior",type=Path,default=Path("../blind-consequence-cost"))
    p.add_argument("--source",type=Path,default=Path("../question-before-principle"))
    p.add_argument("--check",action="store_true")
    a=p.parse_args()
    extract(a.prior,a.source,a.check)
