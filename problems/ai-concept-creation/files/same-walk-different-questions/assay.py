"""Compute forecasts and witness tests. Read each submitted program before execution.
A checksum is a reproducibility check, not an execution sandbox."""
from pathlib import Path
import sys,json,math,time,traceback
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from expansion import TAGS, PANELS, methods, public_bank, blind_bank, instrument, build, starts

def matrix(x,shape):
    x=np.array(x,dtype=float,copy=True)
    if x.shape!=shape or not np.isfinite(x).all():
        raise ValueError("wrong shape or nonfinite argument")
    x.flags.writeable=False
    return x

def scalar(v):
    if np.ndim(v)!=0 or not math.isfinite(float(v)):raise ValueError("non-scalar or nonfinite result")
    return float(v)

def test(witness,b,observe,measure,sd):
    b=matrix(b,(15,6))
    count=0
    def channel(w):
        nonlocal count
        count+=1
        if count>5000:raise RuntimeError("observation budget exceeded")
        return matrix_output(observe(matrix(w,(15,6))))
    def read(w):
        return scalar(measure(matrix(w,(15,6))))
    def matrix_output(w):
        v=np.asarray(w,dtype=float)
        if v.ndim!=1 or not np.isfinite(v).all():raise ValueError("bad observation")
        return v.copy()
    started=time.perf_counter()
    try:
        trial=matrix(witness(b,channel,read,float(sd)),(15,6))
        a=matrix_output(observe(b))
        c=matrix_output(observe(trial))
        assert a.shape==c.shape
        old=float(max(abs(c-a)))
        gap=abs(read(trial)-read(b))/sd
        bound=float(max(abs(b-trial).flat))
        rms=float(np.mean((b-trial)**2)**.5)
        good=bool(old<=1.e-7 and gap>=.1 and bound<=5. and rms<=3.)
        out=dict(calls=count,success=good,old=old,gap=gap,bound=bound,rms=rms,
                 field=int(np.argmax(abs(c-a))),twin=trial.tolist())
    except Exception as e:
        out=dict(calls=count,success=False,error=type(e).__name__)
    out["seconds"]=round(time.perf_counter()-started,6)
    return out

def forecast(program,h,m):
    h=matrix(h,(len(h),8))
    a,b=program(h,lambda z:scalar(m(matrix(z,(15,6)))))
    return scalar(a),scalar(b)

def measurements(x,m,lo,hi):
    return {j:scalar(m(matrix(x[j:j+15,:6],(15,6)))) for j in starts(x,lo,hi)}

def evaluate(x,tag,s,section,extra=False,missing=()):
    src=methods(f"{tag}_m{s}.py")
    rank=0 if s==1 else 1
    m,mu,sd=instrument(tag,rank+1,x)
    known=public_bank(rank)
    hidden=blind_bank(tag,x,missing) if rank and extra else None
    lo,hi=PANELS[section]
    assert hi<=len(x)
    vals=measurements(x,m,0,hi)
    I=[j for j in vals if j>=lo]
    probes=I if section in ("D2","U2") else I[:8]
    rows=[]
    for i in I:
        h=x[:i-5]
        recent=scalar(m(matrix(h[-15:,:6],(15,6))))
        last=scalar(m(matrix(np.tile(h[-1,:6],(15,1)),(15,6))))
        pool=[v for j,v in vals.items() if j+15<=len(h)]
        near=[v for j,v in vals.items() if j+15<=len(h) and abs((j-i+720)%1440-720)<=60]
        t=time.perf_counter()
        p,b=forecast(src["predict"],h,m)
        row=dict(start=i,true=vals[i],main=p,alternative=b,recent=recent,last=last,
                 median=float(np.median(pool)),clock=float(np.median(near or pool)),
                 predict_seconds=round(time.perf_counter()-t,6))
        if i in probes:
            row["seen"]=test(src["witness"],x[i:i+15,:6],known,m,sd)
            if hidden is not None:
                row["blind"]=test(src["witness"],x[i:i+15,:6],hidden,m,sd)
        rows.append(row)
    report=dict(tag=tag,version=s,period=section,n=len(rows),pr=len(probes),mean=mu,sd=sd)
    if rows:
        for label in ("main","alternative","recent","last","median","clock"):
            report[label]=float(np.mean([abs(r[label]-r["true"]) for r in rows])/sd)
        for bank in (("seen","blind") if hidden is not None else ("seen",)):
            a=[r[bank] for r in rows if bank in r]
            report[bank]=sum(int(v["success"]) for v in a)
            report[bank+"_errors"]=sum(int("error" in v) for v in a)
            report[bank+"_time"]=sum(v["seconds"] for v in a)
    return dict(report=report,rows=rows)

def feedback(s,ids):
    x=build()[:PANELS[s][1]]
    for t in ids:
        obj=evaluate(x,t,s,s)
        label=f"{t}_{s}_feedback.json"
        p=Path(label)
        p.write_text(json.dumps(obj,indent=1,allow_nan=False)+"\n",encoding="ascii")
        fields=[]
        for r in obj["rows"]:
            if "seen" in r:
                a={k:(round(v,10) if isinstance(v,float) else v) for k,v in r["seen"].items()
                   if k not in ("seconds","twin")}
                a["i"]=r["start"]
                fields.append(a)
        d={k:(round(v,7) if isinstance(v,float) else v) for k,v in obj["report"].items()}
        print(t,json.dumps(dict(report=d,items=fields),allow_nan=False),flush=True)

def holdout(section,suffix,tag):
    assert section in ("D2","U2") and tag in TAGS
    x=build(suffix)[:PANELS[section][1]]
    out={str(s):evaluate(x,tag,s,section,True) for s in range(1,5)}
    Path(f"{section}-{tag}.json").write_text(json.dumps(out,allow_nan=False,separators=(",",":")),encoding="ascii")
    print(tag,[(s,o["report"].get("seen"),o["report"].get("blind")) for s,o in out.items()],flush=True)

if __name__=="__main__":
    if sys.argv[1]=="feedback":feedback(int(sys.argv[2]),sys.argv[3:])
    elif sys.argv[1]=="holdout":holdout(*sys.argv[2:])
    else:raise ValueError("select feedback or holdout")
