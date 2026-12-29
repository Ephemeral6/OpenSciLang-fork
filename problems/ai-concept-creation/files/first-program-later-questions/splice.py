"""Prepare the study's two time-stamped segments from archived NOAA/SWPC extracts.
The first capture is kept intact for earlier minutes even if later data differ."""
from datetime import datetime,timezone,timedelta
from pathlib import Path
import hashlib,json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from build import EPOCH,CUTS,LIVE,END,stamp,PAIRS,starts,build

def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def take(p,lo,hi):
    data=json.loads(Path(p).read_bytes())
    assert data and isinstance(data,list)
    rows={}
    for source in data:
        key=source["time_tag"]
        if not (stamp(lo)<=key<stamp(hi)):continue
        assert key not in rows
        rows[key]=source
    return rows

def combine(stage):
    assert stage in ("bridge","final")
    lo=CUTS[-1]
    hi=LIVE if stage=="bridge" else END
    if datetime.now(timezone.utc)<EPOCH+timedelta(minutes=hi):
        raise ValueError("the specified observation interval has not ended")
    summary={}
    for name,sat in PAIRS:
        src=name+("-bridge-source.json" if stage=="bridge" else "-live.json")
        hist=take(src,lo,LIVE)
        rows=hist.copy()
        meta=dict(source_digest=digest(src),revisions=None,changed_membership=None)
        if stage=="final":
            original=take(name+"-bridge.json",lo,LIVE)
            common=set(original)&set(hist)
            meta["revisions"]=sum(original[t]!=hist[t] for t in common)
            meta["changed_membership"]=len(set(original)^set(hist))
            rows=original.copy()
            rows.update(take(src,LIVE,END))
        last=max(rows) if rows else None
        if not last or last<stamp(hi-5):
            raise ValueError("check stale feed or report missing rows")
        path=Path(f"{name}-{stage}.json")
        blob=(json.dumps([rows[t] for t in sorted(rows)],allow_nan=False,separators=(",",":"))+"\n").encode("ascii")
        if not path.exists():
            with path.open("xb") as f:f.write(blob)
        assert path.read_bytes()==blob
        meta.update(first=min(rows),last=last,n=len(rows),missing=hi-lo-len(rows),digest=digest(path))
        summary[name]=meta
    x=build(stage)
    span=(10140,10320) if stage=="bridge" else (10440,10620)
    info=dict(sources=summary,eligible=starts(x,*span),start=span[0],end=span[1])
    Path("capture-"+stage+".json").write_text(json.dumps(info,allow_nan=False,indent=1)+"\n",encoding="ascii")
    print(info)

if __name__=="__main__":combine(*sys.argv[1:])
