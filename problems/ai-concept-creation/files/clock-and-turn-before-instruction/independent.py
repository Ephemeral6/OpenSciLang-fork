"""Alternative verification using scalar arithmetic and a separate data reader."""
from pathlib import Path
from math import fsum,isfinite
from struct import pack,unpack
import csv,hashlib,json,sys
from datetime import datetime,timezone,timedelta

def read(p):
    return json.loads(Path(p).read_bytes())

def output(name,value):
    p=Path(name)
    b=(json.dumps(value,indent=1,allow_nan=False)+"\n").encode("ascii")
    if not p.exists():
        with p.open("xb") as f:f.write(b)
    assert p.read_bytes()==b

def round32(v):
    return unpack("f",pack("f",float(v)))[0]

def remove(a,mode):
    if mode==0:
        diff=[b-c for b,c in zip(a[1:],a)]
        return [d-fsum(diff)/14. for d in diff]
    k=range(-7,8)
    q=[3*t*t-56 for t in k]
    level=fsum(a)/15.
    rate=fsum(t*z for t,z in zip(k,a))/280
    bend=fsum(c*z for c,z in zip(q,a))/fsum(c*c for c in q) if mode==2 else 0.
    return [v-level-t*rate-c*bend for v,t,c in zip(a,k,q)]

def turn(b,mode):
    e,h=[remove([v[j] for v in b],mode) for j in (0,2)]
    return fsum(v*(h[i+1] if i+1<len(h) else 0.)-v*(h[i-1] if i else 0.) for i,v in enumerate(e))

def samples(folder,tag):
    train=tag=="train"
    name="train.csv" if train else "epn-"+tag+".csv"
    path=Path(name) if train else Path(folder,name)
    with path.open(encoding="ascii",newline="") as fp:
        r=list(csv.reader(fp))[1:]
    if not train:r=r[480:12000]
    records=[]
    for i in range(0,len(r),15):
        seq=[[],[]]
        for row in r[i:i+15]:
            for j in range(2):
                if train:
                    a=list(map(float,row[3*j:3*j+3]))
                    ok=float(row[6+j])==1.
                else:
                    c=5*j+1
                    a=list(map(round32,row[c:c+3]))
                    ok=(float(row[c+3])==0 and all(isfinite(u) and abs(u)<=1024 for u in a) and any(a))
                if ok:seq[j].append(a)
        if min(map(len,seq))<15:continue
        d=(i//1440,(i//15+(64 if train else 32))%96)
        for j in range(2):
            seqj=seq[j]
            scores=[]
            for mode in range(3):
                f=turn(seqj,mode)
                assert abs(f+turn(seqj[::-1],mode))<1.e-8
                scores.append((f>1.e-12)-(f< -1.e-12))
            records.append((*d,j,scores))
    return records

def check(folder):
    panels=read("result.json")["panels"]
    count=0
    for p,h in read("sources.json").items():
        file=Path(folder,p) if p.startswith("epn") else Path(p)
        assert hashlib.sha256(file.read_bytes()).hexdigest()==h
    for v in read("early-candidates.json")["files"].values():
        assert hashlib.sha256(v["text"].encode("utf8")).hexdigest()==v["sha256"]
    for tag,cells in panels.items():
        rows=samples(folder,tag)
        assert len(rows)==2*cells["n"]
        for j,s in enumerate(("19","18")):
            tests=[(m,4,88,-1,cells[k][s]) for m,k in enumerate(("increments","main","quadratic"))]
            tests.append((1,4,96,-1,cells["wide"][s]))
            tests.extend((1,4,88,k,e[s]) for k,e in enumerate(cells["leave_day"]))
            if j:tests.extend((1,k,88,-1,e) for k,e in enumerate(cells["shifts"]))
            for m,offset,limit,skip,v in tests:
                for l,u,sign,g in [(40,64,1,v[0]),(72,limit,-1,v[1])]:
                    z=[sign*a[m] for day,t,who,a in rows if day!=skip and j==who and l<=(t-4*offset*j)%96<u]
                    assert (len(z),z.count(1),z.count(-1),z.count(0))==(g["n"],g["positive"],g["negative"],g["ties"])
                    assert abs(g["accuracy"]-(z.count(1)+z.count(0)/2)/len(z))<1.e-12
                    count+=1
    # With a linear trend removed, the same sequence must give the same sign.
    z=[(float(i%4==0),0.,float(i%4==1)) for i in range(15)]
    f=turn(z,1)
    assert f>0 and turn(z[::-1],1)<0 and abs(turn([(i,0,3*i) for i in range(15)],1))<=1.e-12
    assert abs(f-turn([(x+7+2*i,0.,y-6*i) for i,(x,_,y) in enumerate(z)],1))<1.e-12
    print("Counts, slides and rates:",count)
    output("validation.json",dict(count=count,main=True,controls=True,windows=True))

def later(folder):
    a=read("live-phase.json")
    index=[]
    for k,sat in [("primary",19),("secondary",18)]:
        panel=read(Path(folder,k+"-late.json"))
        series={}
        for r in panel:
            if r.get("arcjet_flag") is not False or r.get("satellite")!=sat:continue
            try:z=[float(r[u]) for u in ("He","Hp","Hn")]
            except (KeyError,TypeError,ValueError):continue
            if all(abs(v)<1000 for v in z):series[r["time_tag"]]=z
        index.append(series)
    rows=[]
    first=datetime(2026,12,30,0,15,tzinfo=timezone.utc)
    for j,v in enumerate(a["records"]):
        time=first+timedelta(minutes=15*j)
        assert datetime.fromisoformat(v["start"])==time
        assert v["enough_lead"]==(time-datetime.fromisoformat(a["public"].replace("Z","+00:00"))>=timedelta(minutes=5))
        dates=[(time+timedelta(minutes=i)).strftime("%Y-%m-%dT%H:%M:00Z") for i in range(15)]
        omitted=[i for i,date in enumerate(dates) if not all(date in source for source in index)]
        assert v["missing"]==omitted
        if v["enough_lead"] and not omitted:
            val=turn([index[1][p] for p in dates],1)
            assert abs(val-v["S"])<1.e-8
            assert v["points"]==(1. if val< -1.e-12 else 0. if val>1.e-12 else .5)
            rows.append(val)
        else:assert "points" not in v
    assert len(a["records"])==6 and len(rows)==a["scored"]
    output("checked-live.json",dict(signals=rows))
    print(rows)
if __name__=="__main__":
    if sys.argv[1]=="future":later(sys.argv[2])
    else:check(sys.argv[1])
