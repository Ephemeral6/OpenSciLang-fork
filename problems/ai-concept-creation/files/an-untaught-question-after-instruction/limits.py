"""Post hoc worst case with the fitted phase of each observed day held fixed."""
from pathlib import Path
import json,csv
from fractions import Fraction
from collections import Counter

a=json.loads(Path("outcome.json").read_bytes())["monthly"]
meta=json.loads(Path("extraction.json").read_bytes())
best=ceiling=extra=0
all_rows=[]
examples={}
for ym,panel in a.items():
    rows=list(csv.DictReader(Path("rows-"+ym+".csv").open(encoding="ascii")))
    for j,s in enumerate(["19","18"]):
        w=[v for v in rows if v["sat"]==s and int(v["after"])]
        n=len(w)
        x=sum(int(v["negative"]) for v in w)
        y=sum(int(v["equal_negative"]) for v in w)
        for day,pair in enumerate(panel["peaks"]):
            assert sum((m+7-pair[j])%1440<120 for m in range(0,1440,15))==8
        assert n<=64 and x==panel["sat"][s]["post"]["negative"]
        missing=64-n
        best+=x+missing
        ceiling+=int(x+missing>32)
        extra+=x+missing-y
        all_rows.append([ym,s,n,x,y,missing,x+missing,x+missing-y])
        if s=="19":
            examples[ym]=dict(flip=next(q for q in w if int(q["flip"])),
                    counterexample=next(q for q in w if not int(q["negative"])))
out=dict(rows=all_rows,examples=examples,best_negative=best,majority=ceiling,best_advantage=extra,
    maximum_rate=str(Fraction(best,512)),maximum_gap=str(Fraction(extra,512)),
    masks=Counter(str(v["mask"]) for v in meta["files"]),bytes=sum(v["size"] for v in meta["files"]))
Path("limits.json").write_bytes((json.dumps(out,indent=1)+chr(10)).encode("ascii"))
print({k:v for k,v in out.items() if k!="examples"})
print(out["examples"]["202601"])
