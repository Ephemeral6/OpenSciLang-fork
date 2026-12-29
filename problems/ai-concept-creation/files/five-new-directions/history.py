"""Check timing, submitted feedback and the difference between the 43 and 49 row replays."""
from pathlib import Path
import json,sys,datetime as dt,re
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import experiment as E
from probe import save
def main():
    h=E.read("exchanges.json")["L21"]
    assert len(h)==2 and all("【建议开始】" not in p["question"] and not p["error"] for p in h)
    durations=[]
    for j,t in enumerate(h,1):
        a,b=[dt.datetime.fromisoformat(t[r][:19]) for r in ("start","stop")]
        deadline=dt.datetime.fromisoformat(re.findall(r"2026-12-30 [0-9]{2}:[0-9]{2}:[0-9]{2}",t["question"])[-1])-dt.timedelta(hours=8)
        durations.append([int((b-a).total_seconds()),int((deadline-a).total_seconds())])
    feedback=json.loads(next(v for v in h[1]["question"].splitlines() if v.startswith('{"n":')))
    d=E.training(1)
    a=E.panel("v1")
    p,q=E.predict("L21",1,d,a[:,:4])
    for name,u in zip(("predict","ablate"),(p,q)):
        assert np.isclose(E.mse(u,a[:,4:]),feedback[name]["mse"],rtol=0,atol=1.e-14)
    z=E.panel("v2")
    out=dict(delivery_budget=durations,first_feedback=feedback)
    for j in (1,2):
        x=E.training(j)
        out[str(len(x))]={}
        for s in (1,2):
            f=E.predict("L21",s,x,z[:,:4])
            out[str(len(x))][str(s)]=[E.describe(g,z[:,4:]) for g in f]
    print(durations)
    print([out[k]["2"][0]["mse"] for k in ("43","49")])
    save("times.json",out)
if __name__=="__main__":main()
