"""Verify chronology, lesson dispatch and *delivered* developmental scores from an archive.
Inputs are participant programs: inspect them first. Uses no post-development observations."""
from pathlib import Path
import sys,json,hashlib,re,datetime
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from trial import metrics,build,STAGES,mentor

def parse(s):
    return datetime.datetime.strptime(s,"%Y-%m-%d %H:%M:%S UTC").replace(tzinfo=datetime.timezone.utc)

def deadline(message):
    local=re.findall(r"北京时间 (\d{4}-\d\d-\d\d \d\d:\d\d:\d\d)",message)
    assert len(local)==1
    return parse(local[0]+" UTC")-datetime.timedelta(hours=8)

def chronology(logs):
    durations={}
    late=[]
    for tag,events in logs.items():
        assert [e["phase"] for e in events]==[1,2,3]
        ts=[]
        for ev in events:
            assert not ev["error"] and ev["setting"]=="high"
            sent,receipt=parse(ev["start"]),parse(ev["stop"])
            assert sent<=receipt
            if receipt>deadline(ev["question"]):late.append([tag,ev["phase"]])
            ts.append(int((receipt-sent).total_seconds()))
        assert all(parse(a["stop"])<=parse(b["start"]) for a,b in zip(events,events[1:]))
        durations[tag]=ts
    return dict(seconds=durations,late_receipt=late)

def js(p):
    return json.loads(Path(p).read_bytes())

def compare(a,b):
    if isinstance(a,dict):
        assert set(a)==set(b)
        return max(compare(a[k],b[k]) for k in a)
    assert abs(a-b)<1.01e-7,(a,b)
    return abs(a-b)

def feedback(logs):
    x=build()
    gap=0.
    values=0
    for t,replies in logs.items():
        print("dev",t,flush=True)
        for stage in (1,2):
            expected=json.loads(next(l for l in replies[stage]["question"].splitlines() if l.startswith('{"q":')))
            actual=metrics(t,stage,x[:STAGES[stage][1]])
            assert set(actual)==({"q","r"} if t[0]=="Z" else {"q"})
            values+=sum(len(d) for d in expected.values())
            gap=max(gap,compare(actual,expected))
    return dict(reported_fields=values,max_abs_difference=gap)

def assignments(logs,notes):
    out=[]
    for batch in ("K1","K7"):
        plan=js(f"draw-{batch}.json")
        when=datetime.datetime.fromisoformat(plan["utc"])
        for a in plan["draw"]:
            teacher=notes[a["Z"]]["lesson.txt"]
            card=teacher[max(teacher,key=int)].strip()
            item={"author":a["Z"],"T":a["T"],"G":a["G"]}
            for name,tag in [(k,a[k]) for k in ("T","G")]:
                assert mentor(tag)==a["Z"]
                e=logs[tag]
                assert parse(e[1]["stop"])<=when<parse(e[2]["start"])+datetime.timedelta(seconds=1)
                assert all("【建议开始】" not in q["question"] and card not in q["question"] for q in e[:2])
                text=e[2]["question"].split("【建议开始】")[1].split("【建议结束】")[0].strip()
                assert (text==card)==(name=="T")
                item[name+"_chars"]=len(text)
            out.append(item)
    assert len({a[k] for a in out for k in ("T","G")})==12
    return out

def main():
    logs=js("exchanges.json")
    notes=js("notes.json")
    assert set(logs)==set(notes) and len(logs)==18
    out=chronology(logs)
    out["assignment"]=assignments(logs,notes)
    out["feedback"]=feedback(logs)
    print(out)
    Path("host-check.json").write_text(json.dumps(out,indent=1,allow_nan=False)+"\n",encoding="ascii")

if __name__=="__main__":main()
