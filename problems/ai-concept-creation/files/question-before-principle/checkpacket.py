"""Verify the messages, key checks on published scores and post-card examples."""
from pathlib import Path
from itertools import combinations
from datetime import datetime
import argparse
import json
import math
import numpy as np
from audit import load,rows,program


def compare(a,b,where="root"):
    if isinstance(a,dict):
        assert set(a)==set(b),where
        for k,v in a.items():
            compare(v,b[k],where+"/"+k)
    elif isinstance(a,list):
        assert len(a)==len(b),where
        for j,(v,u) in enumerate(zip(a,b)):
            compare(v,u,where+"/"+str(j))
    elif isinstance(a,float):
        assert math.isclose(a,b,abs_tol=1.e-8,rel_tol=1.e-8),(where,a,b)
    else:
        assert a==b,(where,a,b)


def messages(packet,stages,trials):
    question=packet["P1-question.txt"].strip()
    card=packet["P1-lesson.txt"].strip()
    arms=load("allocation.json")["arms"]
    for name,m in stages.items():
        msg=m[1]["question"]
        pos=msg.index("{")
        dev=json.JSONDecoder().raw_decode(msg[pos:])[0]
        truth=trials[name+"_v1"]["summary"]["Dev"]
        assert set(dev)=={"n","plus","minus","delta_sd","residual_delta_sd","baseline","mse","gain"}
        compare(dev,{k:truth[k] for k in dev})
        if name in arms:
            assert question in m[0]["question"]
            assert (card in m[0]["question"])==(arms[name]=="principle")
            if arms[name]=="free":
                assert card not in m[1]["question"] and card in m[2]["question"]
                assert m[2]["start"]>=m[1]["stop"]
        for turn in m:
            assert turn["start"]<=turn["stop"] and turn["reply"]
        print(name,[(datetime.fromisoformat(r["stop"][:-4])-
                     datetime.fromisoformat(r["start"][:-4])).seconds for r in m])


def after(x):
    high=np.quantile(x[:,0],.75)
    low=np.quantile(x[:,4],.1)
    events=np.flatnonzero((x[:-1,0]>=-10)&(x[1:,0]<-10))+1
    assert len(events)==8 and np.all(x[events+1,0]<x[events,0])
    data={}
    for t in range(11,len(x)-6):
        if max(x[t,:2])>=-10:
            continue
        h=x[t-11:t+1]
        z=(h-high)*42/(high-low)+10
        top=max(z[:,0].max(),z[-1,2:].max()-2)
        rng=.45+.55*np.clip((top-z[:,2:].min())/42,.25,2)
        z=(z-10-.70*(top-10))/rng+10
        weights=np.array([.25,.5,.25])
        exp=float(np.clip((-z[:,1:4]-5)/15,0,1).sum(0)@weights)
        gains=h[-1,2:]-h[:,2:].min(0)
        f=x[t+1:t+7,0]
        value=float(sum(v-min(f[:i+1]) for i,v in enumerate(f))/6)
        data[t]=(int((events<=t).sum()),exp,gains,value)
    pairs=[]
    for i,j in combinations(data,2):
        a,u,g,v=data[i]
        b,w,h,r=data[j]
        if a!=b and np.abs(x[i,:2]-x[j,:2]).max()<=1 and abs(u-w)<=.5:
            pairs.append((i,j,a,b,bool((g.sum()-h.sum())*(v-r)>0)))
    for t in (83,216):
        print("H4 example",t,data[t])
    print("H4 paired",len(pairs),sum(p[-1] for p in pairs))
    remaining=[p for p in pairs if 5 not in p[2:4]]
    print("H4 omitting episode 5",len(remaining),sum(p[-1] for p in remaining))
    assert np.all(data[83][2]>data[216][2]) and data[83][3]<data[216][3]
    assert len(pairs)==13 and sum(p[-1] for p in pairs)==8
    assert len(remaining)==9 and sum(p[-1] for p in remaining)==4


def check(root,file):
    r=load("results.json")
    if file:
        compare(r,load(file))
    packet=load("submissions.json")
    messages(packet,load("exchanges.json"),r["trials"])
    kit=rows(root,0)
    after(kit[:240])
    for stage in ("v1","final"):
        for s in ("A","B"):
            z=r["transfer"][stage][s]
            other=load("sensitivity.json")["teaching"][stage][s]["all"]
            compare([z["taught"],z["free"],z["over_free"],z["pair_gains"]],
                    [other["taught"],other["free"],other["gain"],other["pairs"]])
    forecast=np.loadtxt("next_input.csv",delimiter=",")
    for k in load("exchanges.json"):
        predict=program(k+"_final.py",kit[:240])[2]
        compare(r["future"][k],float(predict(np.vstack([forecast,forecast[-1]]))))
    print("Messages, transfer results, H4 examples and eight prospective predictions checked.")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=Path("../../../qbo-disruptions/files"))
    p.add_argument("--file",type=Path)
    a=p.parse_args()
    check(a.root,a.file)
