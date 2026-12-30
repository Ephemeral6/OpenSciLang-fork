"""Identity and overlap checks for the six prespecified fifteen-minute blocks."""
from pathlib import Path
import json,hashlib,sys
from datetime import datetime,timedelta,timezone
def fetch(f):return json.loads(Path(f).read_bytes())
def stamp(t):return datetime.fromisoformat(t.replace("Z","+00:00"))
def compare(early):
    receipt=fetch("late-receipt.json")
    before=fetch(early/"live-receipt.json")
    start=datetime(2026,12,30,0,15,tzinfo=timezone.utc)
    end=start+timedelta(minutes=90)
    assert stamp(receipt["begin"][:19]+"Z")>=end
    out={}
    for name,sat in (("primary",19),("secondary",18)):
        def read(p,rec):
            b=p.read_bytes()
            assert hashlib.sha256(b).hexdigest()==rec["files"][name]["digest"]
            rows=json.loads(b)
            d={stamp(r["time_tag"]):r for r in rows}
            assert len(d)==len(rows)
            return d
        new=read(Path(name+"-late.json"),receipt)
        old=read(early/(name+"-live.json"),before)
        overlap=[start+timedelta(minutes=i) for i in range(45)]
        pairs=[t for t in overlap if t in new and t in old]
        out[name]=dict(sat=sat,matched=len(pairs),changed=[q.isoformat() for q in pairs if old[q]!=new[q]],
                 first=min(new).isoformat(),last=max(new).isoformat(),rows=len(new))
    z=fetch("live-phase.json")
    rows=z["records"]
    assert len(rows)==6 and z["public"]=="2026-12-30T00:04:45Z"
    assert z["scored"]==len(fetch("checked-live.json")["signals"])
    out.update(lead=int((start-stamp(z["public"])).total_seconds()),
        scores=[[sum("points" in v for v in g),sum(v.get("points",0.) for v in g)] for g in (rows[:3],rows[3:])])
    assert sum(t for _,t in out["scores"])==z["total"]
    Path("overlap.json").write_bytes((json.dumps(out,indent=1)+chr(10)).encode("ascii"))
    print(out)
if __name__=="__main__":compare(Path(sys.argv[1]))
