"""Match NCEI ECMWF global upper-air BUFR with IGRA 2.2 for Singapore, Nov 2019."""
from collections import Counter,defaultdict
from datetime import datetime,timedelta
from hashlib import sha256
from math import fsum,isfinite,radians,sin
from pathlib import Path
from statistics import fmean
from zipfile import ZipFile
import sys
import csv
import tarfile
import eccodes as ec

ARCHIVE="d167939bb67ac768de7445b44bc6a43fb5763eff51da9b249ae9b484965a9480"
MONTH="3e956f6f7d67d62976f453c3f0fd2a6c40febf08a437c4ffe99543bcda0bd68e"
FIRST=datetime(2019,11,1)
SLOTS=[FIRST+timedelta(hours=12*i) for i in range(60)]


def save(out,name,records):
    out.mkdir(parents=True,exist_ok=True)
    assert records
    with (out/(name+".csv")).open("w",newline="",encoding="utf8") as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]),lineterminator="\n")
        w.writeheader()
        for row in records:
            w.writerow({k:format(v,".12g") if isinstance(v,float) else v for k,v in row.items()})


def read(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def digest(path):
    h=sha256()
    with path.open("rb") as f:
        for part in iter(lambda:f.read(1048576),b""):
            h.update(part)
    return h.hexdigest()


def component(direction,speed):
    if not (isfinite(direction) and isfinite(speed) and
            0<=direction<=360 and 0<=speed<1.e5):
        return None
    return 0. if direction in (0,180,360) else -speed*sin(radians(direction))


def collapse(items,policy="mean"):
    d=defaultdict(list)
    for pressure,w in items:
        d[pressure].append(w)
    if policy=="first":
        return {p:v[0] for p,v in d.items()}
    if policy=="last":
        return {p:v[-1] for p,v in d.items()}
    assert policy=="mean"
    return {p:fmean(v) for p,v in d.items()}


def igra(path):
    prof={}
    digest=sha256()
    with ZipFile(path) as z,z.open("SNM00048698-data.txt") as f:
        for h in f:
            assert h[:12]==b"#SNM00048698"
            month=h[13:20]
            if month>b"2019 11":
                break
            records=[next(f) for _ in range(int(h[32:36]))]
            if month!=b"2019 11":
                continue
            digest.update(h+b"".join(records))
            hour=int(h[24:26])
            if hour not in (0,12):
                continue
            slot=datetime(2019,11,int(h[21:23]),hour)
            assert slot not in prof
            stamp=int(h[27:31])
            if stamp//100<24 and stamp%100<60:
                t=slot.replace(hour=stamp//100,minute=stamp%100)
                release=min((t+timedelta(days=i) for i in (-1,0,1)),key=lambda x:abs(x-slot))
            else:
                release=None
            items=[]
            qc=Counter()
            for row in records:
                if row[:1] not in (b"1",b"2"):
                    continue
                p=int(row[9:15])
                if not 3000<=p<=5000:
                    continue
                flag=row[15:16].decode()
                assert flag in (" ","A","B")
                qc[flag]+=1
                direct,speed=int(row[40:45]),int(row[46:51])
                w=component(direct,speed/10)
                if w is None:
                    qc["removed" if -8888 in (direct,speed) else "missing"]+=1
                    continue
                items.append((p,w))
            source=h[37:45].decode().strip()
            prof[slot]=dict(release=release,items=items,qc=qc,source=source)
    assert digest.hexdigest()==MONTH
    assert set(prof)==set(SLOTS)
    return prof


def raw_messages(path):
    # This archive consists of concatenated single-subset Edition 3 messages.
    # Never extract any tar member to the filesystem.
    assert digest(path)==ARCHIVE
    num=0
    with tarfile.open(path,"r|gz",bufsize=2**20) as tar:
        for part in tar:
            if not part.isfile():
                continue
            num+=1
            data=tar.extractfile(part).read()
            pos=0
            while pos<len(data):
                start=data.find(b"BUFR",pos)
                if start<0:
                    assert not data[pos:].strip(b"\0\r\n ")
                    break
                size=int.from_bytes(data[start+4:start+7],"big")
                assert size>48 and data[start+size-4:start+size]==b"7777"
                yield part.name,start,data[start:start+size]
                pos=start+size
    assert num==120


def selected(msg):
    assert msg[7]==3 and msg[15]&128
    offset=8+int.from_bytes(msg[8:11],"big")
    length=int.from_bytes(msg[offset:offset+3],"big")
    extra=msg[offset:offset+length]
    di=offset+length
    assert int.from_bytes(msg[di+4:di+6],"big")==1 and not msg[di+6]&64
    first=int.from_bytes(msg[di+7:di+9],"big")
    assert first in (0xc934,0xc180)
    data=di+int.from_bytes(msg[di:di+3],"big")+4
    bits=int.from_bytes(msg[data:data+3],"big")>>7
    basic=first==0xc934 and bits//1024==48 and bits%1024==698
    tagged=extra[19:24]==b"48698"
    if basic or tagged:
        assert basic and tagged
    return basic


def decode(msg):
    h=ec.codes_new_from_message(msg)
    try:
        ec.codes_set(h,"unpack",1)
        def get(k):
            return ec.codes_get(h,k)
        def field(k):
            return ec.codes_get_array(h,k)
        assert get("blockNumber")==48 and get("stationNumber")==698
        assert get("timeSignificance")==18 and get("numberOfSubsets")==1
        assert field("unexpandedDescriptors")[0]==309052
        assert [get("#1#"+k+"->units") for k in
                ("pressure","windSpeed","windDirection","timePeriod")]==["Pa","m/s","deg","s"]
        info=dict(edition=get("edition"),table=get("masterTablesVersionNumber"),
                  template=309052,sonde=get("radiosondeType"),
                  lat=get("#1#latitude"),lon=get("#1#longitude"),
                  catalogue_lat=get("latitude"),catalogue_lon=get("longitude"))
        release=datetime(*[int(get(k)) for k in ("year","month","day","hour","minute","second")])
        slot=min(SLOTS,key=lambda t:abs(t-release))
        assert abs((slot-release).total_seconds())<=10800
        m=int(get("extendedDelayedDescriptorReplicationFactor"))
        extra=int(get("delayedDescriptorReplicationFactor"))
        p,d,s,t,sig,dx,dy=[field(k) for k in
                           ("pressure","windDirection","windSpeed","timePeriod",
                            "extendedVerticalSoundingSignificance","latitudeDisplacement","longitudeDisplacement")]
        assert len(d)==len(s)==m and len(p)==len(t)==len(dx)==len(dy)==len(sig)==m+extra
        assert m>300
        items=[]
        qc=Counter()
        times=[]
        for j in range(m):
            if not 2000<=p[j]<=6000:
                continue
            assert float(p[j]).is_integer()
            pres=int(p[j])
            w=component(float(d[j]),float(s[j]))
            if w is None:
                qc["bad"]+=1
                continue
            qc["drift"]+=int(abs(dx[j])<180 and abs(dy[j])<90)
            qc["flagged"]+=int(sig[j]!=0)
            times.append(int(t[j]))
            items.append((pres,w))
        info.update(levels=m,extra=extra,usable=len(items),bad=qc["bad"],
                    drift=qc["drift"],nonzero_significance=qc["flagged"],
                    pressure_repeats=len(items)-len(collapse(items)),
                    backsteps=sum(i[0]<j[0] for i,j in zip(items,items[1:])),
                    elapsed_reversals=sum(i>j for i,j in zip(times,times[1:])))
        return dict(slot=slot,release=release,items=items,meta=info)
    finally:
        ec.codes_release(h)


def combine(archive,zipfile):
    records=defaultdict(list)
    total=0
    for name,offset,msg in raw_messages(archive):
        total+=1
        if selected(msg):
            x=decode(msg)
            x["meta"].update(member=name,offset=offset,sha256=sha256(msg).hexdigest())
            records[x["slot"]].append(x)
    assert total==78970 and set(records)==set(SLOTS)
    low=igra(zipfile)
    rows=[]
    joint={}
    for slot in SLOTS:
        cand=records[slot]
        best=min(cand,key=lambda z:(-len(z["items"]),z["meta"]["sha256"]))
        igra_item=low[slot]
        rel=igra_item["release"]
        qc=igra_item["qc"]
        diff=(best["release"]-rel).total_seconds() if rel else None
        row=dict(date=slot.date().isoformat(),hour=slot.hour,candidates=len(cand),
                 bufr_utc=best["release"].isoformat(),igra_utc=rel.isoformat() if rel else "",
                 offset_s=diff,igra_source=igra_item["source"],
                 blank=qc[" "],tier1=qc["A"],tier2=qc["B"],
                 removed=qc["removed"],missing=qc["missing"],
                 igra_winds=len(igra_item["items"]),**best["meta"])
        rows.append(row)
        if diff is not None and abs(diff)<=300:
            joint[slot]=best["items"],igra_item["items"]
    return rows,joint
