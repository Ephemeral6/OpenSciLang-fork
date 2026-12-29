"""Computations from the public aggregate counts, no response data required."""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import csv
import sys
from decomposition import projection

CASES=("primary","start2","start3","start4","screen")


def read(file):
    with file.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def save(root,file,rows):
    assert rows
    with (root/file).open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k:float(x) if isinstance(x,F) else x for k,x in r.items()})


def unpack(root,case):
    records=read(root/(case+".csv"))
    groups=defaultdict(list)
    for t in records:
        assert t["case"]==case
        groups[int(t["id"])].append(t)
    for key,group in groups.items():
        item=group[0]
        assert [int(t["j"]) for t in group]==list(range(6))
        assert all([t[f] for f in item if not f.startswith("g") and f!="j"]==
                   [item[f] for f in item if not f.startswith("g") and f!="j"] for t in group)
        def value(r,i,j):
            return int(r["g"+str(min(i,j))+str(max(i,j))])
        grams=[[[value(t,i,j) for j in range(4)] for i in range(4)] for t in group]
        vals=[int(item[c]) for c in ("n","edge","ring","both")]
        result,parts=projection(vals[0],5,*vals[1:],grams)
        key=dict(case=case,id=key,language=item["language"],area=item["area"],n=vals[0])
        yield key,result,parts


def summarize(case,section,sample):
    assert sample
    keys=list(sample[0])
    n=len(sample)
    avg={k:sum(t[k] for t in sample)/n for k in keys}
    assert avg["cov"]==avg["projected"]+avg["residual"]
    assert avg["train"]-avg["test"]==avg["difference"]
    return dict(case=case,group=section,languages=n,
                train_larger=sum(t["difference"]>0 for t in sample),
                test_larger=sum(t["difference"]<0 for t in sample),
                equal=sum(t["difference"]==0 for t in sample),
                train_positive=sum(t["train"]>0 for t in sample),
                test_positive=sum(t["test"]>0 for t in sample),
                residual_positive=sum(t["residual"]>0 for t in sample),
                residual_over_half=sum(2*t["residual"]>t["cov"] for t in sample),
                **avg)


def run(root,cases=CASES):
    records=[]
    detail=[]
    results=[]
    for case in cases:
        data=list(unpack(root,case))
        assert len(data)==(68 if case=="screen" else 79)
        records.extend(dict(**key,**r) for key,r,_ in data)
        detail.extend(dict(**key,**level) for key,_,p in data for level in p)
        for g in ("all","AF","AP","NC","SA","N14+","N15+","N20+","N11+"):
            sample=[r for key,r,p in data if g=="all" or key["area"]==g
                    or (g.startswith("N") and g.endswith("+") and key["n"]>=int(g[1:-1]))]
            values=summarize(case,g,sample)
            results.append(values)
            if g=="all" or case=="primary":
                print(case,g,len(sample),values["train_larger"],values["test_larger"],
                      *(round(float(values[f])*100,5) for f in
                        ["cov","train","test","projected","singleton","residual"]))
    save(root,"results.csv",records)
    save(root,"parts.csv",detail)
    save(root,"summary.csv",results)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run(Path(sys.argv[1]),sys.argv[2:] or CASES)
