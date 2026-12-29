"""Monthly subsets of IGRA 2.2. Keep raw reader intermediates local."""
from collections import Counter
from datetime import datetime
from hashlib import sha256
from math import radians,sin,cos,asin,sqrt
from pathlib import Path
import csv
import gzip
import json
import re
import sys
from zipfile import ZipFile

SG="SNM00048698"
MONTHS=("201911","201912","202001")


def inventory(path):
    locs={}
    for r in path.read_text(encoding="utf8").splitlines():
        if len(r)<81 or r[2]!="M":
            continue
        lat,lon=float(r[12:20]),float(r[21:30])
        if abs(lat)>10 or not -180<=lon<=180 or int(r[72:76])>2020 or int(r[77:81])<2019:
            continue
        u,v=map(radians,(lat,1.3679))
        d=2*6371*asin(sqrt(sin((u-v)/2)**2+cos(u)*cos(v)*sin(radians(lon-103.9824)/2)**2))
        if d>2000:
            continue
        code=r[:11]
        assert re.fullmatch(r"[A-Z]{2}M\d{8}",code) and code not in locs
        locs[code]=dict(station=code,km=round(d,3),inner=int(d<=1000),
                        equatorial=int(abs(lat)<=5),label=r[41:71].strip())
    assert SG in locs
    return dict(sorted(locs.items(),key=lambda x:x[1]["km"]))


def delay(dt,s):
    hour,minute=divmod(s,100)
    if not (0<=hour<=23 and 0<=minute<=59):
        return None
    return ((hour-dt.hour)*60+minute+720)%1440-720


def extract(file,code):
    checksum=sha256()
    records={m:{} for m in MONTHS}
    counts={m:Counter() for m in MONTHS}
    flags={m:Counter() for m in MONTHS}
    src={m:set() for m in MONTHS}
    with ZipFile(file) as z, z.open(code+"-data.txt") as f:
        for h in f:
            if not h.startswith(b"#"):
                continue
            assert h[1:12].decode()==code
            m=(h[13:17]+h[18:20]).decode()
            if m not in MONTHS:
                continue
            data=[next(f) for _ in range(int(h[32:36]))]
            checksum.update(h+b"".join(data))
            c=counts[m]
            c["reports"]+=1
            if int(h[24:26]) not in (0,12):
                continue
            c["scheduled"]+=1
            dt=datetime.strptime(h[13:26].decode(),"%Y %m %d %H")
            key=dt.strftime("%d%H")
            assert key not in records[m],(code,m,key)
            lag=delay(dt,int(h[27:31]))
            c["timed"]+=lag is not None
            src[m].add(h[37:45].decode().strip() or "blank")
            obs=[]
            for r in data:
                if r[:1] not in (b"1",b"2"):
                    continue
                p=int(r[9:15])
                if not 3000<=p<=5000:
                    continue
                flags[m][r[15:16].decode()]+=1
                d,s=int(r[40:45]),int(r[46:51])
                if d<0 or d>360 or s<0 or s>=99999:
                    c["discarded" if -8888 in (d,s) else "missing"]+=1
                    continue
                obs.append([p,d,s])
            c["valid"]+=len(obs)
            c["any_valid"]+=bool(obs)
            pres={p for p,_,_ in obs}
            c["repeated"]+=len(obs)-len(pres)
            c["endpoints"]+=int(3000 in pres and 5000 in pres)
            records[m][key]=[lag,obs]
    diagnostics=[]
    for m in MONTHS:
        assert set(flags[m]).issubset({" ","A","B"}),(code,m,flags[m])
        c=counts[m]
        stats={k:c[k] for k in ("reports","scheduled","timed","any_valid","valid","endpoints",
                               "missing","discarded","repeated")}
        diagnostics.append(dict(station=code,month=m,**stats,blank=flags[m][" "],
                                flag_a=flags[m]["A"],flag_b=flags[m]["B"],
                                sources=" ".join(sorted(src[m]))))
    return records,diagnostics,checksum.hexdigest()


def output(folder,stem,rows):
    folder.mkdir(exist_ok=True,parents=True)
    with (folder/(stem+".csv")).open("w",encoding="utf8",newline="") as f:
        writer=csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        writer.writeheader()
        for r in rows:
            assert r.keys()==rows[0].keys()
            writer.writerow({k:format(v,".12g") if isinstance(v,float) else v for k,v in r.items()})


def gather(listfile,data,cache,out,reference=None):
    locs=inventory(listfile)
    assert len(locs)==67, "station list has changed"
    print("station-list SHA-256",sha256(listfile.read_bytes()).hexdigest())
    qc=[]
    table=[]
    cache.mkdir(parents=True,exist_ok=True)
    for code,info in locs.items():
        f=(reference if reference is not None and code==SG else data)/(code+"-data.txt.zip")
        rec,checks,digest=extract(f,code)
        table.append(dict(**info,window_sha256=digest))
        qc.extend(checks)
        with gzip.open(cache/(code+".json.gz"),"wt",encoding="utf8") as g:
            json.dump(rec,g,separators=(",",":"))
        print(len(table),code,sum(a["endpoints"] for a in checks),flush=True)
    output(out,"sites",table)
    output(out,"quality",qc)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    gather(*map(Path,sys.argv[1:]))
