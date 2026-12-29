"""Unsettled predictions. Input, if supplied, is a headerless six-by-five
file in m/s in Jan-Jun 2027 order, columns 50,45,40,35,30 hPa. Input is
never fetched or imputed. The user must verify the units and publication.
"""
from pathlib import Path
import argparse
import json
import numpy as np
import trial as T


def function(name):
    path=Path(name+"_future.py")
    b=path.read_bytes()
    assert T.sha(b)==T.load("approved.json")[path.name]
    scope={}
    exec(compile(b,path.name,"exec"),scope)
    return scope["outcome"]


def compare(y,p,b):
    err=abs(y-p)
    ref=abs(y-b)
    sign="win" if err<ref else ("tie" if err==ref else "loss")
    return dict(actual=y,absolute_error=err,reference_error=ref,result=sign)


def assess(root,actual=None):
    train=T.data(root,0)[:240]
    requests=T.load("forecasts.json")
    answers={}
    def over(fn):
        return np.array([T.scalar(fn,train[i:i+6]) for i in range(235)])
    common=over(T.target)
    base=float(np.median(common))
    for name,pred in requests.items():
        if pred is None:
            answers[name]=None
            continue
        fn=function(name)
        zs=over(fn)
        median=float(np.median(zs))
        aux=T.program(name+"_first.py",train,T.supplied(train))[3]
        old=over(aux)
        assert set(pred)=={"original","new","tolerance"}
        assert all(np.isfinite(float(x)) for x in pred.values()) and pred["tolerance"]>=0
        record=dict(forecasts=pred,prior_y=base,prior_new=median,
               n=len(zs),sd=float(zs.std()),same_as_original=bool(np.allclose(zs,common)),
               same_as_extra=bool(np.allclose(zs,old)))
        if actual is not None:
            y=T.target(actual)
            z=T.scalar(fn,actual)
            record["main_score"]=compare(y,pred["original"],base)
            record["new_score"]=compare(z,pred["new"],median)
            record["in_tolerance"]=bool(abs(z-pred["new"])<=pred["tolerance"])
        answers[name]=record
    return answers


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=T.ROOT)
    p.add_argument("--observations",type=Path)
    a=p.parse_args()
    obs=None
    if a.observations:
        obs=np.loadtxt(a.observations,delimiter=",")
        if obs.shape!=(6,5) or not np.isfinite(obs).all() or np.abs(obs).max()>150:
            p.error("Unresolved. Check for incomplete rows, missing values or incorrect units.")
    obj=assess(a.root,obs)
    print(json.dumps(obj,ensure_ascii=False,indent=1,allow_nan=False))
