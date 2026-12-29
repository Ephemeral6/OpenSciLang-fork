"""Record dates of receipt and check the unaltered plan text and input notes."""
from pathlib import Path
import json,hashlib,datetime as dt,re
def get(name):return json.loads(Path(name).read_bytes())
def main():
    n=get("reports.json")
    for fn in ("direction-plan.json","edge-plan.json","review-plan-lock.json"):
        for k,sha in get(fn)["sha256"].items():
            if k in n:b=n[k].encode("utf8")
            else:b=Path(("review-" if fn=="review-plan-lock.json" else "")+k).read_bytes()
            assert hashlib.sha256(b).hexdigest()==sha
    dates={}
    def time(s):return dt.datetime.fromisoformat(s[:19])
    for key,events in get("exchanges.json").items():
        dates[key]=[]
        for q in events:
            start=time(q["start"]);stop=time(q["stop"])
            cutoff=time(re.findall("2026-12-30 [0-9]{2}:[0-9]{2}:[0-9]{2}",q["question"])[-1])-dt.timedelta(hours=8)
            assert not q["error"] and stop<=cutoff
            dates[key].append([int((stop-start).total_seconds()),int((cutoff-start).total_seconds())])
    print(dates)
    b=(json.dumps(dates,indent=1)+"\n").encode("ascii")
    p=Path("receipts.json")
    if not p.exists():
        with p.open("xb") as f:f.write(b)
    assert p.read_bytes()==b
if __name__=="__main__":main()
