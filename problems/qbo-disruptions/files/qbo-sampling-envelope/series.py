"""Extract matched public archive observations to a *local* intermediate.
Run from an OpenSciLang checkout at or after publication of qbo-bufr-thinning.
"""
from collections import Counter, defaultdict
from calendar import monthrange
from datetime import datetime, timedelta
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
import gzip
import json
import sys
import tarfile

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"qbo-bufr-thinning"))
import eccodes as ec
import stations
from verify import compare as bits_and_eccodes, take

MONTHS = ("201911","201912","202001")
LOW = {
    "201911":"3e956f6f7d67d62976f453c3f0fd2a6c40febf08a437c4ffe99543bcda0bd68e",
    "201912":"f8ea9a3eec097caeb2b04cf41fee5418569e3376cb60f08852fd9085a0839aee",
    "202001":"de9b42486983b94ca52dc6af6b0e8c4a115e2dd07f0d4b2f8192b55a9429a391",
}
HIGH = {
    "201911":stations.ARCHIVE,
    "201912":"091be29f934d81f63f2204f2abda3886dde4f42e46a93fb4f5184243d7dd9c86",
    "202001":"71848b4856a446e379d64c03dd96cd1c0907f850b0dcaca628ff58ee02a172f4",
}


def slots(month):
    year,mon=int(month[:4]),int(month[4:])
    return [datetime(year,mon,d,h) for d in range(1,monthrange(year,mon)[1]+1)
            for h in (0,12)]


def igra(path):
    answer={}
    chk={m:sha256() for m in MONTHS}
    extra=Counter()
    with ZipFile(path) as z, z.open("SNM00048698-data.txt") as fp:
        for header in fp:
            assert header[:12]==b"#SNM00048698"
            ym = (header[13:17]+header[18:20]).decode()
            if ym > MONTHS[-1]:
                break
            rows=[next(fp) for _ in range(int(header[32:36]))]
            if ym not in MONTHS:
                continue
            chk[ym].update(header+b"".join(rows))
            if int(header[24:26]) not in (0,12):
                extra[ym]+=1
                continue
            dt=datetime.strptime(header[13:26].decode(),"%Y %m %d %H")
            assert dt not in answer
            rh,rm=divmod(int(header[27:31]),100)
            assert 0<=rh<24 and 0<=rm<60
            t=dt.replace(hour=rh,minute=rm)
            release=min((t+timedelta(days=d) for d in (0,-1,1)),key=lambda x:abs(x-dt))
            flags=Counter()
            readings=[]
            for row in rows:
                if row[0:1] not in (b"1",b"2"):
                    continue
                p=int(row[9:15])
                if not 3000<=p<=5000:
                    continue
                f=row[15:16].decode()
                assert f in (" ","A","B")
                flags[f]+=1
                d,v=int(row[40:45]),int(row[46:51])
                if not (0<=d<=360 and 0<=v<99999):
                    flags["removed" if -8888 in (d,v) else "missing"]+=1
                else:
                    readings.append([p,d,v])
            info=dict(source=header[37:45].decode().strip(),reported_utc=release.isoformat(),
                      blank=flags[" "],checked1=flags["A"],checked2=flags["B"],
                      removed=flags["removed"],missing=flags["missing"],
                      low_winds=len(readings),low_pressures=len({p for p,d,v in readings}))
            answer[dt]=(release,readings,info)
    assert all(chk[m].hexdigest()==LOW[m] for m in MONTHS)
    assert sorted(answer)==[s for m in MONTHS for s in slots(m)]
    print("IGRA slots",len(answer),"other hours",dict(extra),flush=True)
    return answer


def messages(path,totals):
    with tarfile.open(path,mode="r|gz",bufsize=2**20) as source:
        for member in source:
            if not member.isfile():
                continue
            totals["members"]+=1
            data=source.extractfile(member).read()
            pos=0
            while pos<len(data):
                i=data.find(b"BUFR",pos)
                if i<0:
                    assert not data[pos:].strip(b"\r\n \0")
                    break
                assert not data[pos:i].strip(b"\r\n \0")
                n=int.from_bytes(data[i+4:i+7],"big")
                msg=data[i:i+n]
                assert n>48 and len(msg)==n and msg[-4:]==b"7777"
                totals["messages"]+=1
                yield member.name,i,msg
                pos=i+n




def classify(msg):
    # January adds PILOT reports. Check two station identifiers before classifying.
    assert msg[7]==3 and msg[15]&128
    def length(i):
        return int.from_bytes(msg[i:i+3],"big")
    a=8+length(8)
    b=a+length(a)
    data=b+length(b)+4
    assert msg[b+4:b+6]==b"\0\1" and not msg[b+6]&64
    x=int.from_bytes(msg[b+7:b+9],"big")
    first=(x>>14)*100000+((x>>8)&63)*1000+x%256
    assert first in (301128,309050,309051,309052,309057)
    # Prefix 301128 contains 23 instrument fields. Prefix 301150 in
    # template 309057 holds a WIGOS identifier. Both precede the WMO ID.
    skip={301128:420,309057:164}.get(first,0)
    if first==301128:
        if msg[b+9:b+11]==bytes.fromhex("0707"):
            # Height, antenna height and 2 orientation corrections under 201133.
            assert msg[b+7:b+23].hex()=="c180070702668185194119428100c934"
            skip+=17+8+2*(11+5)
        else:
            assert msg[b+9:b+11]==bytes.fromhex("c934")
    packed=take(msg,8*data+skip,17)
    label=msg[a+19:a+24]
    if label.isdigit():
        assert int(label[:2])*1024+int(label[2:])==packed, (first,label,packed,skip)
    tag=label==b"48698"
    assert tag==(packed==48*1024+698)
    if tag:
        assert first in (309050,309052)
    return first,tag,label.isdigit(),skip


def pilot(msg):
    h=ec.codes_new_from_message(msg)
    try:
        ec.codes_set(h,"unpack",1)
        def get(k):
            return int(ec.codes_get(h,k))
        assert (get("blockNumber"),get("stationNumber"),get("timeSignificance"))==(48,698,18)
        assert ec.codes_get_array(h,"unexpandedDescriptors")[0]==309050
        release=datetime(*[get(k) for k in ("year","month","day","hour","minute","second")])
        v=ec.codes_get_array(h,"windSpeed")
        n=len(v)
        d=ec.codes_get_array(h,"windDirection")[:n]
        p=ec.codes_get_array(h,"pressure")[:n]
        t=ec.codes_get_array(h,"timePeriod")[:n]
        assert len(p)==len(d)==len(t)==n
        points=[(int(a),int(b),int(c),round(10*e)) for a,b,c,e in zip(t,p,d,v)
                if 0<b<120000 and 0<=c<=360 and 0<=e<1e4]
        return release,n,points,sum(2000<=x<=6000 for x in p)
    finally:
        ec.codes_release(h)


def match_pilots(pilots,native):
    result=[]
    for member,(dt,n,pts,mid) in sorted(pilots.items()):
        t=datetime.strptime(member[8:18],"%Y%m%d%H")
        if t.hour in (0,12):
            launch,full,raw=native[member]
            assert dt==launch
        else:
            full,raw=0,[]
        a,b=Counter(pts),Counter(raw)
        around=lambda u:Counter(x for x in u if 2000<=x[1]<=6000)
        aa,bb=around(pts),around(raw)
        result.append(dict(utc=t.isoformat(),pilot_count=n,full_count=full,paired=int(full>0),
                           pilot_mid_pressures=int(mid),pilot_valid=len(pts),full_valid=len(raw),
                           common=sum((a&b).values()),pilot_mid=sum(aa.values()),full_mid=sum(bb.values()),
                           common_mid=sum((aa&bb).values())))
    return result


def month_records(month,path,low,cache):
    actual=stations.digest(path)
    print("BUFR",month,actual,flush=True)
    assert actual==HIGH[month]
    times=slots(month)
    totals=Counter()
    candidates=defaultdict(list)
    pilots,native={},{}
    formats=Counter()
    for member,offset,msg in messages(path,totals):
        template,tagged,numeric,prefix=classify(msg)
        totals['numeric_labels']+=int(numeric)
        totals['prefix477']+=int(prefix==477)
        formats[template]+=1
        if tagged and template==309050:
            assert member not in pilots
            pilots[member]=pilot(msg)
            continue
        decoded=bits_and_eccodes(msg)
        assert tagged==(decoded is not None)
        if not tagged:
            continue
        dt,rows=decoded
        raw=[(t-8192,p*10,d,v) for t,flag,p,h,d,v in rows.tolist()
             if 0<p<12000 and 0<=d<=360 and v<4095]
        assert member not in native
        native[member]=dt,len(rows),raw
        totals["profiles"]+=1
        totals["levels"]+=len(rows)
        slot=min(times,key=lambda s:abs(s-dt))
        assert abs(slot-dt)<=timedelta(hours=3)
        assert datetime.strptime(member[8:18],"%Y%m%d%H")==slot
        assert len(rows)>300
        timeseries=[]
        pressure=[]
        winds=[]
        bad=0
        for raw in rows.tolist():
            t,flag,p,h,d,v=raw
            if not 200<=p<=600:
                continue
            if d>360 or v==4095:
                bad+=1
                continue
            pressure.append(10*p)
            timeseries.append(t-8192)
            winds.append([10*p,d,v])
        info=dict(member=member,offset=offset,sha256=sha256(msg).hexdigest(),
                  launch_utc=dt.isoformat(),table=msg[18],levels=len(rows),
                  high_winds=len(winds),high_pressures=len(set(pressure)),
                  high_missing=bad,backsteps=sum(b>a for a,b in zip(pressure,pressure[1:])),
                  time_reversals=sum(b<a for a,b in zip(timeseries,timeseries[1:])))
        candidates[slot].append((dt,winds,info))
    assert totals["members"]==2*len(times)
    assert all(len(candidates[t])==1 for t in times)
    print(month,dict(totals),Counter(len(candidates[s]) for s in times),flush=True)
    result=[]
    for slot in times:
        entries=candidates[slot]
        release,small,metadata=low[slot]
        if not entries:
            result.append([slot.isoformat(),None,small,dict(**metadata,candidates=0,matched=0)])
            continue
        dt,high,info=min(entries,key=lambda e:(-len(e[1]),e[2]["sha256"]))
        diff=int((dt-release).total_seconds())
        matched=abs(diff)<=300
        result.append([slot.isoformat(),high if matched else None,small,
                       dict(**metadata,**info,candidates=len(entries),seconds=diff,matched=int(matched))])
    for tag in (301128,309050,309051,309052,309057):
        totals["template"+str(tag)]=formats[tag]
    check=match_pilots(pilots,native)
    for row in check:
        if row["paired"]:
            assert row["full_count"]-row["pilot_count"]==2
            assert row["pilot_valid"]==row["common"]
            assert row["pilot_mid"]==row["common_mid"]==row["full_mid"]
        else:
            assert row["pilot_mid_pressures"]==0
    print('numeric labels and PILOT messages',totals['numeric_labels'],len(check),flush=True)
    pack=dict(pilots=check,month=month,archive=actual,igra=LOW[month],stats=dict(totals),records=result)
    cache.mkdir(parents=True,exist_ok=True)
    # Do not publish the raw intermediate file.
    with gzip.open(cache/(month+".json.gz"),"wt",encoding="utf8") as f:
        json.dump(pack,f,separators=(",",":"))


def main(folder,cache,months):
    if not __debug__:
        raise RuntimeError("Use normal assertion checks")
    raw=igra(folder/"SNM00048698-data.txt.zip")
    for m in months or MONTHS:
        assert m in MONTHS
        month_records(m,folder/f"Upperair-BUFR_ECMWF_d{m}_c20171005.tar.gz",raw,cache)


if __name__=="__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:])
