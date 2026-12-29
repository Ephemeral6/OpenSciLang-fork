"""Recalculate fixed-menu trial scores from the stored replies. No model calls."""
from collections import Counter
from datetime import datetime,timezone
from fractions import Fraction as F
from itertools import product
import hashlib
import json
from math import comb
from pathlib import Path
import re
from statistics import mean

from menu import read,score
from stimuli import initial,update

ARMS = ("N","V","Q","VQ")


def time(s):
    return datetime.strptime(s,"%Y-%m-%d %H:%M:%S UTC").replace(tzinfo=timezone.utc)


def sheet_score(sheet, reply):
    raw=reply.strip()
    m=re.fullmatch(r"```(?:json)?\s*(.*?)\s*```",raw,re.S)
    if m:
        raw=m[1]
    try:
        o=json.loads(raw)
        if (type(o)!=dict or set(o)!={"pick","cells"} or type(o["cells"])!=int
                or type(o["pick"])!=list or len(o["pick"])!=4):
            raise ValueError("format")
        choices=o["pick"]
        calls=o["cells"]
    except ValueError:
        choices,calls=[None]*4,None
    counts=Counter()
    total=F()
    details=[]
    for item,pick in zip(sheet,choices,strict=True):
        num,status=score(item,pick)
        den=item["before"]
        counts[status]+=1
        total+=F(num,den)
        details.append([num,den,status])
    return total/4,{"mean":float(total/4),"calls":calls,"counts":dict(counts),"rows":details}


def permutation(values):
    observed=sum(values)
    totals=[sum(y*x for y,x in zip(signs,values)) for signs in product((-1,1), repeat=len(values))]
    hit=sum(t>=observed for t in totals)
    return dict(gap=float(mean(values)),at_least=hit,den=len(totals),p=hit/len(totals),
                ahead=sum(x>0 for x in values),equal=sum(x==0 for x in values),
                effects=list(map(float,values)))


def main():
    sessions=read(Path("sessions.json"))
    decks=read(Path("menus.json"))
    assert len(sessions)==72 and len(decks)==8
    values,actual={},{}
    check=[]
    ref={a:[] for a in ("oracle","screened","raw","uniform")}
    per_row=[]
    bad=Counter()
    elapsed=[[],[]]
    menu_sizes=[]
    illegal=0
    for j in range(1,9):
        scatter=sessions[f"M{j}-draw"]
        arms=scatter["arms"]
        assert sorted(arms)==sorted(ARMS)
        stamp=datetime.fromisoformat(scatter["time"])
        sheet=decks[f"R{j}"]
        assert len(set(len(update(sheet,arm)) for arm in ARMS))==1
        check.append(len(update(sheet,"N")))
        for w in sheet:
            n=len(w["menu"])
            menu_sizes.append(n)
            illegal+=sum(k["error"] is not None for k in w["menu"])
            for who,choice in w["select"].items():
                num,status=score(w,choice)
                bad[who]+=status=="invalid"
                ref[who].append(F(num,w["before"]))
            ref["uniform"].append(F(w["uniform_total"],comb(n,2)*w["before"]))
        for i,arm in enumerate(arms,1):
            target=f"M{j}s{i}"
            actual[target]={"arm":arm,"attempts":[]}
            for step in (1,2):
                row=sessions[f"{target}_{step}"]
                start,stop=map(time,(row["start"],row["observed"]))
                assert start<=stop
                elapsed[step-1].append((stop-start).total_seconds())
                if step==1:
                    signature=hashlib.sha256((json.dumps(row,ensure_ascii=False,indent=2)+"\n").encode()).hexdigest()
                    assert signature==scatter["locked"][i-1] and stop<=stamp
                    expected=initial(sheet)
                else:
                    assert start>=stamp
                    expected=update(sheet,arm)
                assert row["prompt"].replace("\r\n","\n")==expected
                val,rating=sheet_score(sheet,row["answer"])
                values[j,arm,step]=val
                actual[target]["attempts"].append(rating)
    stats={}
    for arm in ARMS:
        group=[v["attempts"] for v in actual.values() if v["arm"]==arm]
        assert len(group)==8
        stats[arm]=[]
        for phase in (0,1):
            r=[pair[phase] for pair in group]
            counts=sum((Counter(row["counts"]) for row in r),Counter())
            stats[arm].append(dict(mean=float(mean(values[i,arm,phase+1] for i in range(1,9))),
                        statuses=counts,calls=[v["calls"] for v in r],
                        nonzero=sum(x[0]>0 for v in r for x in v["rows"])))
    contrasts={}
    for a,b in (("VQ","Q"),("VQ","V"),("V","N"),("Q","N"),("VQ","N")):
        first=[values[j,a,1]-values[j,b,1] for j in range(1,9)]
        last=[values[j,a,2]-values[j,b,2] for j in range(1,9)]
        record=permutation(last)
        record["before"]=float(mean(first))
        record["change_gap"]=float(mean(last)-mean(first))
        if (a,b) not in (("VQ","Q"),("VQ","V")):
            for k in ("p","at_least","den"):
                del record[k]
        contrasts[a+"-"+b]=record
    result={"menu_size":[min(menu_sizes),max(menu_sizes),sum(menu_sizes)],
        "illegal":illegal,"references":{k:float(mean(v)) for k,v in ref.items()},
        "invalid_controls":bad,"stats":stats,"comparisons":contrasts,
        "post_lengths":check,"collection_seconds":[[min(v),max(v)] for v in elapsed],
        "trials":actual}
    print(json.dumps(result,allow_nan=False))


if __name__=="__main__":
    main()
