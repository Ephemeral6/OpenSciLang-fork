"""Build minute series from two NOAA/SWPC snapshots. Research processing, not official products."""
from datetime import datetime, timedelta, timezone
from pathlib import Path
import hashlib, json
import numpy as np

EPOCH = datetime(2026, 12, 22, 16, tzinfo=timezone.utc)
CUTS = (0, 7200, 7920, 8640, 10065)
LIVE = 7*1440 + 4*60
END = LIVE + 300
COLUMNS = "He19,Hp19,Hn19,He18,Hp18,Hn18,good19,good18"
PAIRS = (("primary", 19), ("secondary", 18))
DEV_SHA = ("9a3ae0b7d026073491a195e0c9b4d0e00d5aec9335dc87d49f1f0e4aed9e1b92",
           "4822dddfc613a5594b63a7f04e813d238622306bcdd665c5c247b538421bd173")

def stamp(i):
    return (EPOCH+timedelta(minutes=int(i))).strftime("%Y-%m-%dT%H:%M:00Z")

def readpair(suffix):
    out = []
    for k,(name,sat) in enumerate(PAIRS):
        raw = Path(f"{name}-{suffix}.json").read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        if suffix == "dev":
            assert digest == DEV_SHA[k]
        rows = json.loads(raw)
        d = {}
        for row in rows:
            t = row["time_tag"]
            assert t not in d
            d[t] = row
        out.append(d)
    return out

def build(suffix=None):
    d = readpair("dev")
    f = readpair(suffix) if suffix else None
    n = END if suffix else CUTS[-1]
    x = np.zeros((n,8))
    for i in range(n):
        if i:
            x[i,:6] = x[i-1,:6]
        source = d if i < CUTS[-1] else f
        for k,(_,sat) in enumerate(PAIRS):
            row = source[k].get(stamp(i))
            if row and row.get("satellite")==sat and row.get("arcjet_flag") is False:
                v = np.asarray([row.get(c) for c in ("He","Hp","Hn")], dtype=float)
                if np.all(np.isfinite(v)) and np.all(abs(v)<1000):
                    x[i,3*k:3*k+3] = v
                    x[i,6+k] = 1
        assert i or x[0,6:].all()
    return x

def starts(x, lo, hi):
    assert 0 <= lo <= hi <= len(x) and lo%15==0 and hi%15==0
    return [i for i in range(lo, hi, 15) if x[i:i+15,6:].all()]

def panels():
    x=build()
    for label,lo,hi in zip(("train","v1","v2","test"),CUTS,CUTS[1:]):
        a=x[lo:hi]
        print(label,lo,hi,stamp(lo),stamp(hi-1),len(starts(x,lo,hi)),a[:,6:].sum(0))
        if label != "test":
            path=Path(label+".csv")
            if not path.exists():
                np.savetxt(path,a,delimiter=",",header=COLUMNS,comments="",fmt="%.17g")
            assert np.array_equal(a,np.loadtxt(path,delimiter=",",skiprows=1))
    print("Future", LIVE, END, stamp(LIVE),stamp(END-1))

if __name__=="__main__":
    panels()
