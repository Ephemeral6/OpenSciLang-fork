"""Compatibility reader for the two observed CF flag masks. See quality.zh.md."""
import sys,json,datetime as dt
from pathlib import Path
import numpy as np
import h5py
sys.path.insert(0,str(Path(__file__).resolve().parent))
from supply import save,digest,MONTHS,SATS,items,read_csv
def extract():
    schedule=json.loads(Path("schedule.json").read_bytes())
    assert len(schedule)==72
    data={ym:np.full((12960,2,5),np.nan) for ym in MONTHS}
    meta=dict(h5py=h5py.__version__,files=[],extracts={})
    for item,ref in zip(schedule,items(),strict=True):
        assert all(item[k]==v for k,v in ref.items())
        p=Path("raw",item["name"])
        assert p.stat().st_size==item["size"]
        with h5py.File(p,"r") as f:
            assert f.attrs["id"].decode()==p.name and f.attrs["platform"].decode()=="g"+item["s"]
            assert b"redistributed and used without restriction" in f.attrs["license"]
            assert f["time"].attrs["units"]==b"seconds since 2000-01-01 12:00:00"
            stamp=dt.datetime.strptime(item["date"],"%Y%m%d")
            delta=(stamp-dt.datetime(2000,1,1,12)).total_seconds()
            assert np.array_equal(f["time"][:],delta+np.arange(1440)*60)
            assert np.array_equal(f["b_quality"].attrs["flag_values"],[0,1,2])
            assert f["b_quality"].attrs["flag_meanings"]==b"good degraded bad"
            assert f["b_epn"].shape==(1440,3) and f["b_epn"].attrs["units"]==b"nT"
            assert f["b_epn"].attrs["long_name"]==b"magnetic_field_earth_poleward_normal"
            assert f["b_epn"].attrs["valid_min"][0]==-1024 and f["b_epn"].attrs["valid_max"][0]==1024
            flags=f["DQF"].attrs
            mask=int(flags["flag_masks"][0])
            assert mask==(33554431 if item["ym"]=="202512" else 25165823)
            assert flags["flag_values"][0]==0
            meanings=flags["flag_meanings"].split()
            assert meanings[0]==b"good_quality_qf"
            shadow=meanings.index(b"potentially_degraded_due_to_IB_MAG_in_shadow_qf")
            assert flags["flag_masks"][shadow]==flags["flag_values"][shadow]==8388608
            q=f["b_quality"][:];d=f["DQF"][:]
            b=f["b_epn"][:]
            assert q.shape==d.shape==(1440,)
            start=(item["day"]-20)*1440
            data[item["ym"]][start:start+1440,SATS.index(item["s"])]=np.column_stack((b,q,d))
            meta["files"].append(dict(file=p.name,size=item["size"],digest=digest(p),mask=mask,rows=len(q),
                good=int(np.sum(q==0)),strict=int(np.sum((d&33554431)==0)),native=int(np.sum((d&mask)==0)),
                license=f.attrs["license"].decode().strip()))
    for ym,v in data.items():
        fn=Path("epn-"+ym+".csv")
        with fn.open("w",encoding="ascii",newline="\n") as f:
            f.write("m,E19,P19,N19,Q19,F19,E18,P18,N18,Q18,F18\n")
            for i,row in enumerate(v.reshape(len(v),10)):
                f.write(str(i)+","+",".join(format(u,".9g") if j%5<3 else format(u,".0f") for j,u in enumerate(row))+"\n")
        assert np.array_equal(read_csv(ym),v,equal_nan=True)
        meta["extracts"][ym]=dict(digest=digest(fn),size=fn.stat().st_size)
    save("extraction.json",meta)
    print(meta["extracts"])
if __name__=="__main__":extract()
