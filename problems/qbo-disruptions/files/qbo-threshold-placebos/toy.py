"""Literal partitions of required positive votes, independent of corner enumeration."""
from itertools import combinations,product
from random import Random
from pathlib import Path
import sys
import batch
from boxes import write


def partitions(rows):
    if not rows:
        yield ()
        return
    first,*tail=rows
    for group in partitions(tail):
        yield ((first,),)+group
        for i,x in enumerate(group):
            yield group[:i]+((first,)+x,)+group[i+1:]


def literal(data):
    p,q,*rest=data
    best=[0,0,0,0]
    trials=0
    for a,b in product(*(combinations(g,len(g)//2+1) for g in (p,q))):
        for partition in partitions(a+b):
            trials+=1
            anchors=[tuple(map(min,zip(*part))) for part in partition]
            def fired(y):
                return min(max(u-v for u,v in zip(z,y)) for z in anchors)
            cap=min(sorted(map(fired,g))[len(g)//2] for g in rest)
            best[0]=max(best[0],cap)
            for k in range(len(anchors),4):
                best[k]=max(best[k],cap)
    return best,trials


def examples():
    o=(0,)*4
    a,b,c,d=[tuple(4*int(i==j) for i in range(4)) for j in range(4)]
    yield "all_equal",[[o]*3]*3,[0,0,0,0]
    yield "one",[[a]*3,[a]*3,[o]*3],[4,4,4,4]
    yield "two",[[a]*3,[b]*3,[o]*3],[4,0,4,4]
    yield "three",[[a,b,c],[d]*3,[o]*3],[4,0,0,4]
    yield "four",[[a,b,o],[c,d,o],[o]*3],[4,0,0,0]
    yield "tie_control",[[a]*3,[a]*3,[a,a,o,o]],[4,4,4,4]
    yield "tie_target",[[a,a,o,o],[a]*3,[o]*3],[0,0,0,0]
    rng=Random(72144)
    for i in range(200):
        data=[]
        for j in range(3+i%3):
            n=2+rng.randrange(3)
            offset=i%4-2 if j<2 else 0
            data.append([tuple(rng.randint(-3,3)+offset for _ in range(4)) for _ in range(n)])
        yield f"random_{i:03d}",data,None


def test(exe,out):
    checks=[]
    for tag,samples,truth in examples():
        g={i:dict(enumerate(v)) for i,v in enumerate(samples)}
        rows=batch.batch(exe,g,[(0,1)])
        actual=[int(r["gap"]) for r in rows]
        correct,trials=literal(samples)
        assert actual==correct and (truth is None or truth==correct),(tag,correct,actual)
        checks.append(dict(case=tag,partitions=trials,g1=actual[1],g2=actual[2],
                           g3=actual[3],unlimited=actual[0]))
    write(out,"toy",checks)
    print(len(checks),"cases",sum(c["partitions"] for c in checks),"partitions",
          sum(t["unlimited"]>0 for t in checks),"positive")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    test(*map(Path,sys.argv[1:3]))
