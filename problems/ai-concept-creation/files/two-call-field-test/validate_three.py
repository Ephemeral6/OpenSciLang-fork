"""Independent program enumeration and checks. Does not import three.py."""
import json
from itertools import combinations,permutations
from pathlib import Path
import random
import sys


def codes(names):
    # A pending-argument count checks all placements, including malformed ones.
    for o in permutations(names):
        for v in permutations("wxyz"):
            for slots in combinations(range(1,7),2):
                count=1
                items=[]
                op=iter(o)
                leaves=iter(v)
                for pos in range(7):
                    if count==0:
                        break
                    is_operator=(pos==0 or pos in slots)
                    count+=1 if is_operator else -1
                    items.append(next(op) if is_operator else next(leaves))
                if len(items)==7 and count==0:
                    yield "".join(items)


def run(s,bank,q):
    stack=[]
    for c in reversed(s):
        if c in "wxyz":
            stack.append(q["wxyz".index(c)])
        else:
            x=stack.pop()
            y=stack.pop()
            stack.append(bank[c][x][y])
    assert len(stack)==1
    return stack[0]


def survivors(pool,bank,q,y):
    work=0
    sizes=[]
    for x,t in zip(q,y,strict=True):
        work+=len(pool)
        pool=[s for s in pool if run(s,bank,x)==t]
        sizes.append(len(pool))
    return pool,sizes,work


def development(file):
    old=json.loads(Path(file).read_bytes())
    r=random.Random(2213501)
    counts=[0]*6
    work=[]
    codeset=list(codes("ABC"))
    assert len(set(codeset))==len(codeset)==720
    inputs=[(i,j,k,l) for i in range(7) for j in range(7)
            for k in range(7) for l in range(7) if len({i,j,k,l})==4]
    assert len(inputs)==840
    for _ in range(4096):
        table={c:[r.sample(range(7),7) for j in range(7)] for c in "ABC"}
        truth=codeset[r.randrange(720)]
        x=r.sample(inputs,18)[:6]
        y=[run(truth,table,v) for v in x]
        kept,sizes,n=survivors(codeset,table,x,y)
        assert truth in kept
        for j,c in enumerate(sizes):
            counts[j]+=c==1
        work.append(n)
    assert old==dict(seed=2213501,tasks=4096,unique=counts,
                     comparisons=[min(work),max(work),sum(work)])
    print("Independent three-call development counts agree")


def check(file):
    tasks=json.loads(Path(file).read_bytes())["tasks"]
    for t in tasks:
        symbols=t["names"]
        bank=dict(zip(t["ops"],t["tables"],strict=True))
        def value(s):
            return [symbols.index(c) for c in s]
        def one(k):
            a,x,y=k
            i,j=value(x+y)
            return symbols[bank[a][i][j]]
        assert "".join(map(one,t["warm"]))==t["warm_key"]
        assert "".join(map(one,t["checks"]))==t["checks_key"]
        assert len(set(t["warm"]+t["checks"]))==18
        q=[value(s[:4]) for s in t["demo"]]
        y=[symbols.index(s[-1]) for s in t["demo"]]
        pool=list(codes(t["ops"]))
        kept,_,cost=survivors(pool,bank,q,y)
        assert kept==[t["truth"]] and cost==t["steps"]
        assert "".join(symbols[run(kept[0],bank,value(s))] for s in t["test"])==t["key"]
        assert len({tuple(v) for v in q+[value(s) for s in t["test"]]})==18
    print("Independent checks passed for all",len(tasks),"prospective tasks")


if __name__=="__main__":
    if len(sys.argv)==1:
        development("development.json")
    else:
        check(sys.argv[1])
