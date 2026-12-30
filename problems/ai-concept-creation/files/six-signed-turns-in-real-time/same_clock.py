"""Descriptive comparison at the same UTC starts on earlier days. No new forecast rule."""
from pathlib import Path
import sys,json,datetime as dt
import numpy as np
def calculate(path,ym,dom):
    data=np.loadtxt(path/("epn-"+ym+".csv"),delimiter=",",skiprows=1)
    assert data.shape==(12960,11) and np.array_equal(data[:,0],np.arange(12960))
    b=data[:,1:].reshape(-1,2,5)
    a=b[:,:,:3].astype("f").astype("d")
    quality=(b[:,:,3]==0)&np.isfinite(a).all(2)&(abs(a).max(2)<=1024)&(np.linalg.norm(a,axis=2)>0)
    days=[]
    X=np.c_[np.ones(15),np.arange(-7,8)]
    for i in range(1,9):
        date=dt.datetime.strptime(ym+str(dom+i),"%Y%m%d").date()
        results=[]
        for t in range(i*1440+15,i*1440+105,15):
            if not quality[t:t+15].all():
                results.append(None)
                continue
            v=a[t:t+15,1][:,[0,2]]
            r=v-X@np.linalg.lstsq(X,v,rcond=None)[0]
            w=float(r[:-1,0]@r[1:,1]-r[:-1,1]@r[1:,0])
            assert abs(w)>1.e-12
            results.append(w)
        days.append(dict(date=date.isoformat(),values=results,neg=sum(v<0 for v in results if v is not None),
                  n=sum(v is not None for v in results)))
    return days
def main(root):
    panels=[("time-direction-without-labels",("202512","202603","202606","202609"),20),
            ("an-untaught-question-after-instruction",("202601","202604","202607","202610"),10)]
    allout={}
    for k,months,start in panels:
        days=[r for m in months for r in calculate(root/k,m,start)]
        whole=[v["neg"] for v in days if v["n"]==6]
        d=dict(complete=len(whole),negatives=sum(whole),at_least_four=sum(i>=4 for i in whole),
             frequency=[whole.count(j) for j in range(7)],all_negative=sum(v["neg"] for v in days),
             n=sum(v["n"] for v in days))
        print(k,d)
        allout[k]=dict(summary=d,days=days)
    Path("matched-days.json").write_bytes((json.dumps(allout,indent=1)+chr(10)).encode("ascii"))
if __name__=="__main__":main(Path(sys.argv[1]))
