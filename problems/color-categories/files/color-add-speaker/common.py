"""Compare two test sizes on exactly the same language x size steps."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import sys

from describe import source,read,probability,save,band


def compare(data,reference,out):
    five,two=source(data,5),source(data,2)
    scores={(int(t["id"]),int(t["m"])):t for t in read(reference/"color-training-sizes/curves.csv")}
    results=[]
    for (i,m),r in five.items():
        if m<=2:
            continue
        item=dict(id=i,language=r["language"],area=r["area"],n=r["n"],before=m-1,after=m,
                  sign_before=scores[i,m-1]["signs"],sign_after=scores[i,m]["signs"])
        for t,run in ((2,two),(5,five)):
            base=run[i,m-1]
            curr=run[i,m]
            d=probability(curr)-probability(base)
            unc=band(curr)+band(base)
            assert d==F(curr["new"]-curr["lost"],curr["trials"])
            item.update({"delta"+str(t):d,"decline"+str(t):int(d<0),"visible"+str(t):int(d< -unc)})
        results.append(item)
    save(out,"matched",results)
    for part in [results,[r for r in results if r["sign_before"]==r["sign_after"]=="++"]]:
        print(len(part),Counter((r["decline5"],r["decline2"]) for r in part))
        print("languages with any decline",*[len({r["id"] for r in part if r["decline"+t]}) for t in ("5","2")])
        for t in ("5","2"):
            assert all(v["decline"+t]==v["visible"+t] for v in part)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    compare(*map(Path,sys.argv[1:4]))
