"""Read host-side start/receipt times from the unchanged prior attachment."""
from pathlib import Path
import sys,json,hashlib
from datetime import datetime

def compute(p):
    data=p.read_bytes()
    records=json.loads(data)
    def elapsed(obj):
        a,b=[datetime.strptime(obj[name],"%Y-%m-%d %H:%M:%S UTC") for name in ("start","stop")]
        return int((b-a).total_seconds())
    results={t:elapsed(records[t]["assignment"]) for t in sorted(records)}
    assert len(results)==6
    return dict(sha256=hashlib.sha256(data).hexdigest(),seconds=results,
                minimum=min(results.values()),maximum=max(results.values()))

if __name__=="__main__":
    default=Path(__file__).resolve().parent.parent/"collective-answer-loss"/"proposals.json"
    print(json.dumps(compute(Path(sys.argv[1]) if len(sys.argv)>1 else default),indent=1))
