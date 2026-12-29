"""After-score diagnostics: forecast selection and exposure to rounded labels.
No prospective score is changed, and no retraining or model calls take place.
"""
from pathlib import Path
import json
import argparse
import numpy as np
import trial as T


def choices(scores):
    v=scores["trials"]
    res={}
    for tag in T.TAGS:
        s0=v[tag+"_first"]["sites"]
        s1=v[tag+"_final"]["sites"]
        choice="p" if s0["Dev"]["mse"]<=s0["Dev"]["ablation"] else "a"
        res[tag]={"chosen":choice}
        for site in ("Dev","A","B","C"):
            a,b=s0[site]["trace"],s1[site]["trace"]
            yy=np.array([z["y"] for z in a])
            ps=np.array([[z[x] for z in r] for r in (a,b) for x in ("p","a")])
            assert [z["i"] for z in a]==[z["i"] for z in b]
            p=ps[int(choice=="a")]
            def loss(vals):return float(np.mean((vals-yy)**2))
            vals={k:loss(z) for k,z in zip(("first","first_a","final","final_a"),ps)}
            vals.update(chosen=loss(p),identical=bool(np.allclose(p,ps[2],atol=1e-9,rtol=0)),
                        equal_blend=loss((ps[0]+ps[1])/2))
            res[tag][site]=vals
    summary={}
    for site in ("Dev","A","B","C"):
        q=[e[site] for e in res.values()]
        avg={k:float(np.mean([s[k] for s in q])) for k in
             ("first","first_a","final","final_a","chosen","equal_blend")}
        avg["selector_gain"]=1-avg["chosen"]/avg["final"]
        avg["wins"]=sum(s["chosen"]<s["final"]-1e-9 for s in q)
        avg["ties"]=sum(s["identical"] for s in q)
        avg["by_group"]={a:float(np.mean([res[id][site]["chosen"] for id in T.TAGS
                                      if scores["arms"][id]==a])) for a in set(scores["arms"].values())}
        summary[site]=avg
    return {"individual":res,"summary":summary}


def cues(root):
    train=T.data(root,0)[:240]
    labels=T.supplied(train)
    f=np.stack([x for t,h,x in T.windows(train,0,240)])
    a=f[:,:,0]
    def y(x):return np.mean(x-np.minimum.accumulate(x,axis=1),axis=1)
    functions={"running":y(a),"reversed":y(a[:,::-1]),"full":np.mean(a-a.min(1)[:,None],1),
          "first":np.maximum(a-a[:,:1],0).mean(1),"positive":np.maximum(np.diff(a),0).sum(1)/6}
    for i in range(1,5):functions["channel"+str(i+1)]=y(f[:,:,i])
    matches={k:int((np.abs(v-labels)<=1.e-11).sum()) for k,v in functions.items()}
    digits={}
    for d in (0,1,2,3,6,12):
        rounded=np.round(labels,d)
        # Accept any value in the half rounding cell, including ties.
        digits[str(d)]={k:int((np.abs(v-rounded)<=.5*10**(-d)+1.e-11).sum())
                        for k,v in functions.items()}
    return dict(max_grid_difference=float(abs(60*labels-np.rint(60*labels)).max()),
            full_matches=matches,compatible_counts=digits)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=T.ROOT)
    p.add_argument("--scores",type=Path,default=Path("scores.json"))
    p.add_argument("--out",type=Path)
    cfg=p.parse_args()
    result=choices(T.load(cfg.scores))
    result["grid"]=cues(cfg.root)
    print(result["summary"])
    print({k:r["chosen"] for k,r in result["individual"].items()})
    print(result["grid"]["full_matches"],result["grid"]["compatible_counts"]["0"])
    if cfg.out:
        with cfg.out.open("x",encoding="utf8") as f:
            json.dump(result,f,indent=1,allow_nan=False,sort_keys=True)
