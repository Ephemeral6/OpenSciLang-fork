"""Source inventory and offline extraction for the four prespecified groups."""
from pathlib import Path
import datetime as dt
import json, hashlib, sys
import numpy as np

MONTHS=("202601","202604","202607","202610")
SATS=("19","18")
HOST="https://archive.data.noaa.gov/satellite-spaceweather/"
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,obj):
    data=json.dumps(obj,ensure_ascii=False,allow_nan=False,indent=1)+"\n"
    with Path(name).open("w",encoding="utf-8",newline="\n") as f:f.write(data)

def items():
    for ym in MONTHS:
        for day in range(10,19):
            for s in SATS:
                date=ym+str(day)
                name=f"dn_magn-l2-avg1m_g{s}_d{date}_v2-0-4.nc"
                key=f"GOES-R/GOES-{s}/MAG/magn-l2-avg1m/{ym[:4]}/{ym[4:]}/"+name
                yield dict(ym=ym,day=day,date=date,s=s,name=name,url=HOST+key)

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
    records=list(items())
    assert len(records)==72
    save("sources.json",records)
