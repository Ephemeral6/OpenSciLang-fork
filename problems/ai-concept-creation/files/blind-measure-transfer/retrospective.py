"""Retrospective illustration prompted by the additional forward forecast.
Primary and prospective tests are separate. No forecast is revised here.
"""
import argparse
import json
from pathlib import Path
from statistics import median
import numpy as np
import trial as T


def z(x):
    return min(median(row[:3]) for row in x)


def rows(x,begin,end,delay=0):
    for j in range(max(13,begin),end-5-delay):
        block=x[j-13:j+6+delay]
        if not np.isfinite(block).all():continue
        h=x[j-13:j-1]
        f=x[j+delay:j+6+delay]
        flag=h[-5,0]<0 and min(h[-4:,0])>=0
        yield j,h,f,bool(flag)


def compare(x,training,delay=0):
    traincases=list(rows(training,0,len(training),delay))
    profiles=np.stack([h[-1] for _,h,f,e in traincases])
    target=np.array([z(f) for _,h,f,e in traincases])
    denom=10*(.3*profiles.std())**2
    unconditional=median(z(training[i:i+6]) for i in range(235))
    events=[]
    for j,h,f,flag in rows(x,288,432,delay):
        if not flag:continue
        d2=np.sum((profiles-h[-1])**2,axis=1)
        w=np.exp((min(d2)-d2)/denom)
        actual=float(z(f))
        assert actual==np.median(f[:,:3],axis=1).min()
        pred={"proposal":9.1,"unconditional":float(unconditional),
              "persistence":float(median(h[-1,:3])),"analog":float(w@target/w.sum())}
        events.append(dict(t=j+delay,observed=actual,earlier_y=T.target(f),
                 forecasts=pred,errors={k:abs(v-actual) for k,v in pred.items()}))
    out={"events":events,"n":len(events)}
    if events:
        out["mae"]={k:float(np.mean([e["errors"][k] for e in events])) for k in events[0]["errors"]}
        out["within"]={str(k):sum(e["errors"]["proposal"]<=k for e in events) for k in (2,3)}
    return out


def main(root):
    x=T.data(root,0)
    b=T.data(root,1)
    train=x[:240]
    points=[(t,float(z(f)),T.target(f)) for t,h,f,flag in rows(train,0,240) if flag]
    assert [t for t,m,y in points]==[40,65,93,115,151,176,202,226]
    assert abs(median(m for t,m,y in points)-9.1)<1.e-10
    assert median(z(train[i:i+6]) for i in range(235))==-9
    example={str(i):dict(y=T.target(train[i:i+6]),new=float(z(train[i:i+6]))) for i in (15,115)}
    return dict(training=points,example=example,
            results={s:{str(d):compare(series,train,d) for d in (0,2)}
                     for s,series in (("A",x),("B",b))})


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--root",type=Path,default=T.ROOT)
    ap.add_argument("--out",type=Path)
    opts=ap.parse_args()
    out=main(opts.root)
    print(out["example"])
    for s,v in out["results"].items():
        for d,r in v.items():
            print(s,d,r["n"],[(q['t'],round(q['observed'],3)) for q in r["events"]],
                r.get("mae"),r.get("within"))
    if opts.out:
        with opts.out.open("x",encoding="utf8") as f:json.dump(out,f,indent=1,allow_nan=False)
