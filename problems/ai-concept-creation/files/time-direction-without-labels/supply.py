"""Source inventory and offline extraction for the four prespecified groups."""
from pathlib import Path
import datetime as dt
import json, hashlib, sys
import numpy as np

MONTHS=("202512","202603","202606","202609")
SATS=("19","18")
HOST="https://archive.data.noaa.gov/satellite-spaceweather/"
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,obj):
    data=json.dumps(obj,ensure_ascii=False,allow_nan=False,indent=1)+"\n"
    with Path(name).open("w",encoding="utf-8",newline="\n") as f:f.write(data)

def items():
    for ym in MONTHS:
        for day in range(20,29):
            for s in SATS:
                date=ym+str(day)
                name=f"dn_magn-l2-avg1m_g{s}_d{date}_v2-0-4.nc"
                key=f"GOES-R/GOES-{s}/MAG/magn-l2-avg1m/{ym[:4]}/{ym[4:]}/"+name
                yield dict(ym=ym,day=day,date=date,s=s,name=name,url=HOST+key)

def prepare():
    import re
    entries=list(items())
    for entry in entries:
        p=Path("raw","list"+entry["s"]+entry["ym"]+".xml")
        xml=p.read_text(encoding="utf8")
        hits=re.findall("<Contents>.*?</Contents>",xml,re.S)
        matching=[s for s in hits if "<Key>"+entry["url"][len(HOST):]+"</Key>" in s]
        assert len(matching)==1,entry
        entry["size"]=int(re.search("<Size>([0-9]+)</Size>",matching[0])[1])
        entry["modified"]=re.search("<LastModified>([^<]+)</LastModified>",matching[0])[1]
    print("Inventory entries, total bytes",len(entries),sum(t["size"] for t in entries))
    save("schedule.json",entries)

def one(p,e):
    import h5py
    base=dt.datetime.strptime(e["date"],"%Y%m%d")
    offset=(base-dt.datetime(2000,1,1,12)).total_seconds()
    with h5py.File(p,"r") as f:
        assert f.attrs["platform"]==("g"+e["s"]).encode()
        assert f.attrs["id"]==e["name"].encode()
        assert b"redistributed and used without restriction" in f.attrs["license"]
        assert f["time"].attrs["units"]==b"seconds since 2000-01-01 12:00:00"
        assert f["b_quality"].attrs["flag_meanings"]==b"good degraded bad"
        assert f["b_quality"].attrs["flag_values"][0]==0
        assert f["b_epn"].attrs["units"]==b"nT"
        assert f["b_epn"].attrs["long_name"]==b"magnetic_field_earth_poleward_normal"
        assert f["DQF"].attrs["flag_masks"][0]==33554431
        assert f["DQF"].attrs["flag_values"][0]==0
        assert f["DQF"].attrs["flag_meanings"].split()[0]==b"good_quality_qf"
        assert f["b_epn"].attrs["valid_min"][0]==-1024 and f["b_epn"].attrs["valid_max"][0]==1024
        stamp=f["time"][:]
        idx=np.rint((stamp-offset)/60).astype(np.int64)
        assert np.array_equal(stamp,offset+idx*60)
        assert len(idx)==len(set(idx.tolist())) and idx.min()>=0 and idx.max()<=1439
        assert f["b_epn"].shape==(len(idx),3)
        return idx,np.column_stack([f["b_epn"][:],f["b_quality"][:],f["DQF"][:]])
def extract():
    import h5py
    entries=json.loads(Path("schedule.json").read_bytes())
    assert len(entries)==72
    result=dict(h5py=h5py.__version__,files=[])
    data={ym:np.full((9*1440,2,5),np.nan) for ym in MONTHS}
    for e,t in zip(entries,items(),strict=True):
        assert all(e[k]==v for k,v in t.items())
        p=Path("raw",e["name"])
        meta={"file":e["name"]}
        if p.exists():
            meta.update(size=p.stat().st_size,digest=digest(p))
            assert p.stat().st_size==e["size"],p
            i,c=one(p,e)
            pos=i+1440*(e["day"]-20)
            data[e["ym"]][pos,SATS.index(e["s"])]=c
            meta.update(rows=len(i),good=int((c[:,3]==0).sum()),strict=int(((c[:,4].astype(np.int64)&33554431)==0).sum()))
        else:meta["missing"]=True
        result["files"].append(meta)
    result["extracts"]={}
    # Nine significant digits suffice to recover a finite float32. Verify after parsing.
    header="m,E19,P19,N19,Q19,F19,E18,P18,N18,Q18,F18"
    for ym,v in data.items():
        fn=Path("epn-"+ym+".csv")
        with fn.open("w",encoding="ascii",newline="\n") as f:
            f.write(header+"\n")
            for i,row in enumerate(v.reshape(len(v),10)):
                f.write(str(i)+","+",".join(format(u,".9g") if j%5<3 else format(u,".0f") for j,u in enumerate(row))+"\n")
        read=read_csv(ym)
        assert np.array_equal(read,v,equal_nan=True)
        result["extracts"][ym]=dict(digest=digest(fn),size=fn.stat().st_size)
    print(result["extracts"])
    save("extraction.json",result)
def read_csv(ym):
    a=np.loadtxt("epn-"+ym+".csv",skiprows=1,delimiter=",")
    assert a.shape==(9*1440,11) and np.array_equal(a[:,0],np.arange(9*1440))
    b=a[:,1:].reshape(-1,2,5)
    b[:,:,:3]=b[:,:,:3].astype(np.float32).astype(np.float64)
    return b
def archive(ym,strict=False):
    b=read_csv(ym)
    v=b[:,:,:3]
    good=(b[:,:,3]==0)&np.isfinite(v).all(-1)&(abs(v).max(-1)<=1024)&(np.linalg.norm(v,axis=2)>0)
    if strict:good&=(np.nan_to_num(b[:,:,4],nan=1.).astype(np.int64)&33554431)==0
    return np.column_stack((v.reshape(-1,6),good))
if __name__=="__main__":
    if sys.argv[1:]==["inventory"]:prepare()
    elif sys.argv[1:]==["extract"]:extract()
    else:raise ValueError("inventory or extract")
