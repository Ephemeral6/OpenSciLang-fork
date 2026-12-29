"""Independent check of dev statistics using raw records, scalar correlations and bit equality.
Review submitted functions before use. Run after unpack.py and alignment.py dev."""
from pathlib import Path
from datetime import datetime,timezone,timedelta
from statistics import correlation,fmean
import csv, math, sys, json, hashlib, struct
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from trial import load

def source(name,id):
    data=json.loads(Path(name+"-dev.json").read_bytes())
    out={}
    for r in data:
        if r["satellite"]!=id or r["arcjet_flag"] is not False:continue
        x=[r[k] for k in ("He","Hp","Hn")]
        if not all(v is not None and abs(v)<1000 for v in x):continue
        t=datetime.fromisoformat(r["time_tag"].replace("Z","+00:00"))
        assert t not in out
        out[t]=x
    return out

def pearson(x,y):
    a,b=list(x),list(y)
    if any(math.sqrt(math.fsum((v-fmean(t))**2 for v in t))<1e-10 for t in [a,b]):
        return 0.
    return correlation(a,b)

def gain(b):
    a,c=[list(map(float,b[:,k])) for k in (1,4)]
    x,y=[[q-p for p,q in zip(v,v[1:])] for v in [a,c]]
    return pearson(x,y),pearson(x[1:],y[:-1]),pearson(x[:-1],y[1:])

def run():
    hashes=json.loads(Path("origin.json").read_bytes())["sha256"]
    for name,expected in hashes.items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==expected
    p,q=source("primary",19),source("secondary",18)
    start=datetime(2026,12,22,16,tzinfo=timezone.utc)
    with open("order-dev.csv",encoding="ascii",newline="") as stream:
        obs={int(row["start"]):row for row in csv.DictReader(stream)}
    measures=[load("Z"+str(i)+"_"+k,"measure") for i in range(1,7) for k in ("q","r")]
    def table(b):
        return struct.pack(">12d",*[float(m(b)) for m in measures])
    same=[]
    pairs=[]
    J=[]
    discrepancy=0.
    seen=[]
    for i in range(0,8640,15):
        times=[start+timedelta(minutes=i+k) for k in range(15)]
        if any(t not in p or t not in q for t in times):continue
        seen.append(i)
        raw=np.array([p[t]+q[t] for t in times],float)
        alt=np.array([p[t]+q[u] for t,u in zip(times,times[::-1])],float)
        samebits=table(raw)==table(alt)
        c,l,r=gain(raw)
        v=gain(alt)[0]
        j=.5*(c-v)
        J.append(j)
        assert abs(j-.5*(pearson(np.diff(raw[:,1]),np.diff(raw[:,4]))+pearson(np.diff(raw[:,1]),np.diff(raw[:,4])[::-1])))<1e-12
        if samebits:
            same.append(i)
            pairs.append(j)
        for key,ref in zip(("C0","CR","J","lag1","lag2"),(c,v,j,l,r)):
            discrepancy=max(discrepancy,abs(float(obs[i][key])-ref))
    assert seen==sorted(obs) and discrepancy<1.e-12
    def stats(a):
        return dict(n=len(a),mean=fmean(a),mean_abs=fmean(map(abs,a)),
                    ms=fmean(v*v for v in a),rms=math.sqrt(fmean(v*v for v in a)),positive=sum(v>0 for v in a))
    out=dict(max_error=discrepancy,full=stats(J),bit_equal=stats(pairs) if pairs else None,minutes=same,
             first=dict(i=same[0],j=pairs[0]) if pairs else None)
    print({k:v for k,v in out.items() if k!="minutes"})
    Path("check-dev.json").write_text(json.dumps(out,allow_nan=False,indent=1)+"\n",encoding="ascii")

if __name__=="__main__":run()
