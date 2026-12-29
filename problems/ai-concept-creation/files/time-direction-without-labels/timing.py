"""Exploratory after observing the seasonal summaries. Check where the sign rule fails.
Offsets are a deterministic sensitivity analysis. They are not randomized treatments."""
from pathlib import Path
import json, numpy as np
dates=("202512","202603","202606","202609")
def load(key):return json.loads(Path(key+".json").read_bytes())
def run():
    peaks=np.array(load("independent")["peaks"])
    out={}
    for date in dates:
        tab=np.genfromtxt("metrics-"+date+".csv",delimiter=",",names=True)
        phase=(tab["utc_min"]+7-960)%1440
        signal=tab["turn"]
        day=tab["day"].astype(int)
        baseline=tab["W"]
        def evaluate(w):
            any_=w!=0
            values=w[any_]*signal[any_]
            return dict(n=len(values),average=float(values.mean()),correct=int((values<0).sum()))
        grid={}
        for minutes in range(0,1440,15):
            active=((phase[:,None]-peaks[None,:]-minutes)%1440>=1080).astype(int)
            w=active[:,0]-active[:,1]
            if minutes==0:assert np.array_equal(baseline,w)
            grid[minutes]=evaluate(w)
        good=baseline!=0
        omission=[]
        for j in range(20,28):
            mask=(day==j)&good
            o=evaluate(np.where(day==j,0,baseline))
            z=(baseline*signal)[mask]
            h=z[int(np.argmax(abs(z)))]
            omission.append(dict(date=j,retained=o,day_n=len(z),day_mean=float(z.mean()),
                                 day_hits=int((z<0).sum()),largest=float(h),
                                 drop_largest=float((z.sum()-h)/(len(z)-1))))
        top=min(grid,key=lambda j:grid[j]["average"])
        rank=sum(v["average"]<=grid[0]["average"]+1.e-12 for v in grid.values())
        interval=[min(d["retained"]["average"] for d in omission),max(d["retained"]["average"] for d in omission)]
        out[date]=dict(no_worse=rank,minimum=top,shifts=grid,days=omission,omit_range=interval)
        print(date,grid[0],rank,top,grid[top],interval)
        for q in omission:
            if q["day_mean"]>=0:print("Exception",q)
    Path("timing.json").write_text(json.dumps(out,allow_nan=False,indent=1)+"\n",encoding="ascii")
if __name__=="__main__":run()
