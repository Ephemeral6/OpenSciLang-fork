"""Unit and exhaustive tests on artificial labels only."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement,product
from math import factorial,prod
import random

from tables import Table, enumerate_small, margins
from optimize import problem, verify, upper, build


def brute(cells,t):
    keys=list(cells)
    words=sorted(set(x for v in cells.values() for x in v))
    choices=[list(combinations_with_replacement(words,len(cells[k]))) for k in keys]
    states,weights=Counter(),Counter()
    for setting in product(*choices):
        alt=dict(zip(keys,setting))
        if margins(alt)!=margins(cells):
            continue
        s=t.cost(alt)
        assert F(t.constant-s,t.norm)==t.direct(alt)
        k=prod(factorial(len(v))//prod(factorial(m) for m in Counter(v).values())
               for v in setting)
        states[s]+=1
        weights[s]+=k
    return states,weights


def run():
    rng=random.Random(445039)
    v={("P1","a"):("B","B"),("P1","b"):("G","G"),
       ("P2","a"):("G","G"),("P2","b"):("B","B")}
    t=Table(v)
    f,g,k=enumerate_small(t)
    assert k==4 and sum(f.values())==3 and sorted(f.values())==[1,2]
    assert sorted(g.values())==[2,16]
    assert t.direct(v)==1 and F(t.constant-max(f),t.norm)==F(-1,2)
    x={("P1","a"):("B","G"),("P1","b"):("B","G")}
    assert Table(x).direct(x)==F(-1,2)
    assert not Table(x).active
    count=0
    compared=0
    for j in range(30):
        labels="BG" if j%3 else "BGR"
        gen=lambda k:tuple(sorted(rng.choices(labels,k=k)))
        tab={("P1","a"):gen(2),("P1","b"):gen(2),
             ("P2","a"):gen(2),("P2","b"):gen(2)}
        if j%2:
            tab.update({("E1","a"):gen(1),("E1","b"):gen(1)})
        t=Table(tab)
        f,g,k=enumerate_small(t)
        x,y=brute(tab,t)
        assert f==x and sum(g.values())*y[t.observed]==sum(y.values())*g[t.observed]
        assert all(F(q,sum(g.values()))==F(y[z],sum(y.values())) for z,q in g.items())
        count+=1
        if t.active:
            rhs,items=problem(t)
            start=[s[3] for s in items]
            assert verify(t,rhs,items,start)==(t.observed,0)
            for sign in (1,-1):
                model=build(rhs,items,sign,20)
                model.run()
                best=upper(t,rhs,items,model.getSolution().row_dual,sign)
                assert best>=max(v*sign for v in f)
                bad=[int(rng.random()*7)-2 for _ in rhs]
                assert upper(t,rhs,items,bad,sign)>=max(v*sign for v in f)
                compared+=1
    print("verified",count,"toy tables and",compared,"pricing checks")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
