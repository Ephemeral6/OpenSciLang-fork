"""Apply the good_quality_qf mask actually declared by every source file."""
from pathlib import Path
import json,sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from supply import MONTHS,SATS,archive,read_csv,save
import direction as D
import expectations as E
def tagged(ym):
    x=archive(ym)
    a=read_csv(ym)
    meta=json.loads(Path("extraction.json").read_bytes())
    found=0
    for file in meta["files"]:
        name=file["file"]
        if "_d"+ym not in name:continue
        sat=SATS.index(name.split("_g")[1][:2])
        day=int(name.split("_d")[1][6:8])
        start=(day-20)*1440
        span=slice(start,start+1440)
        q=(a[span,sat,4].astype(np.int64)&file["mask"])==0
        assert q.sum()==file["native"]
        x[span,6+sat]*=q
        found+=1
    assert found==18
    return x
def run():
    model=json.loads(Path("frozen.json").read_bytes())
    fs=D.methods()
    peak=E.fit_peak()
    out={}
    for ym in MONTHS:
        x=tagged(ym)
        idx=D.eligible(x,480,480+8*1440)
        days=(idx-480)//1440+20
        label=ym+"-native"
        score=D.report(x,idx,idx%1440,days,fs,model,label,range(20,28))
        obs=E.report(E.make(x,idx,idx%1440,days,fs,peak),label)
        out[ym]=dict(direction=score,empirical=obs)
        print(ym,len(idx),score["overall"]["new"])
    save("native.json",out)
if __name__=="__main__":run()
