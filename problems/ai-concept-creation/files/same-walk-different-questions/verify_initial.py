"""Extra first-round checks after reading the notes. Only training and feedback 1.
In addition to the first 8 development witnesses seen by the authors, check all blocks.
The short versions stop before the numerical search for additional constraints."""
from pathlib import Path
from datetime import datetime
import json,sys,csv
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from assay import test,evaluate
from expansion import TAGS,build,starts,methods,instrument,public_bank
from later import short

def read(f):return json.loads(Path(f).read_bytes())
def hours(s):return datetime.strptime(s,"%Y-%m-%d %H:%M:%S UTC")

def main():
    x=build()[:7920]
    messages=read("exchanges.json")
    scores=read("received.json")
    assert len({z[0]["question"] for z in messages.values()})==1
    bank=public_bank(0)
    summary={}
    with Path("initial-windows.csv").open("w",newline="",encoding="ascii") as out:
        wr=csv.writer(out)
        wr.writerow(["author","set","start","true","full","short","calls","short_calls","max_old","gap",
                     "peak","rms","forecast","alt","recent","last","median","clock"])
        for tag in TAGS:
            event,=messages[tag]
            assert event["setting"]=="high" and not event["error"]
            secs=int((hours(event["stop"])-hours(event["start"])).total_seconds())
            raw=evaluate(x,tag,1,1)
            delivered=scores[tag]
            for k,v in delivered.items():
                if k!="seen_time":assert v==raw["report"][k]
            metrics={k:v for k,v in delivered.items() if k not in ("tag","period","version","seen_time")}
            forecasts={row["start"]:row for row in raw["rows"]}
            m,_,sd=instrument(tag,1,x)
            predict=methods(tag+"_m1.py")["witness"]
            trim=short(tag)
            res=dict(seconds=secs,metrics=metrics)
            for label,l,r in (("initial",0,7200),("feedback",7200,7920)):
                full,stopped=[],[]
                for i in starts(x,l,r):
                    b=x[i:i+15,:6]
                    a=test(predict,b,bank,m,sd)
                    d=test(trim,b,bank,m,sd)
                    assert "error" not in a and "error" not in d
                    full.append(a)
                    stopped.append(d)
                    if d["success"]:
                        assert a["success"] and a["twin"]==d["twin"]
                    score=forecasts.get(i,{})
                    extras=[score.get(k) for k in ("main","alternative","recent","last","median","clock")]
                    wr.writerow([tag,label,i,m(b),int(a["success"]),int(d["success"]),
                        a["calls"],d["calls"],a["old"],a["gap"],a["bound"],a["rms"],*extras])
                res[label]=dict(n=len(full),success=sum(a["success"] for a in full),
                    stopped=sum(a["success"] for a in stopped),calls=sum(a["calls"] for a in full),
                    worst_old=max(a["old"] for a in full),smallest_gap=min(a["gap"] for a in full),
                    peak=max(a["bound"] for a in full),rms=max(a["rms"] for a in full))
            print(tag,res,flush=True)
            summary[tag]=res
    Path("initial-results.json").write_text(json.dumps(summary,indent=1,allow_nan=False)+"\n",encoding="ascii")
if __name__=="__main__":main()
