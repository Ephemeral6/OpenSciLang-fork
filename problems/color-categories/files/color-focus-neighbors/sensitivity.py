"""Descriptive controls and conditional simulations for the WCS focus study."""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from statistics import mean
import sys

import numpy as np

from focal import Trial, matrix, scores, survey, reports
from report import csvfile, dec


def shared(a,b,minimum):
    x,y = ({p.person:p for p in people} for people in (a,b))
    same = sorted(set(x)&set(y))
    if len(same)<minimum:
        return
    u,v = (matrix([items[k] for k in same]) for items in (x,y))
    q,r = scores(u)[2],scores(v)[2]
    difference = [[t-s for s,t in zip(row1,row2)] for row1,row2 in zip(u,v)]
    _,_,gap,var = scores(difference)
    assert gap == r-q
    return len(same), q,r,gap,var


def shift(items,mask,h):
    a,b=[],[]
    for p in items:
        shifted = {40*(j//40)+(j+h)%40 for j in p.targets[1]}-mask
        if shifted:
            a.append(p)
            b.append(Trial(p.use,(None,frozenset(shifted)),False))
    if len(a)<5:
        return
    return len(a),scores(matrix(a))[2],scores(matrix(b))[2]


def monte_carlo(groups, out, draws=200000):
    # Run languages in archive order. All rows in a draw share one permutation.
    rng = np.random.Generator(np.random.PCG64(73))
    simulated = np.zeros(draws)
    observed, variance = F(0),F(0)
    for items in groups:
        a = matrix(items)
        _,_,d,v = scores(a)
        observed += d
        variance += v
        m = len(a)
        b = np.array(a,dtype=float)
        centered = b-b.mean(axis=1,keepdims=True)
        for s in range(0,draws,2000):
            block=simulated[s:s+2000]
            idx = rng.permuted(np.broadcast_to(np.arange(m),(len(block),m)),axis=1)
            block += centered[np.arange(m),idx].sum(axis=1)/(m-1)
    obs = float(observed)/len(groups)
    simulated /= len(groups)
    sd = float(variance)**.5/len(groups)
    hits = int(np.count_nonzero(simulated>=obs-1e-12))
    assert abs(simulated.mean()) < 6*sd/draws**.5
    assert abs(simulated.std()/sd-1)<.02
    row=[draws,73,dec(obs),dec(sd),dec(simulated.mean()),dec(simulated.std()),hits,
         dec((hits+1)/(draws+1)),dec(observed),dec(variance)]
    print("permutations",row)
    csvfile(out,"simulation.csv",["draws","seed","observed","exact_sd","mean","sd",
            "at_least","upper_plus_one","sum_gap","sum_variance"],[row])


def main(path,out):
    _,mask,_,_ = reports(path)
    groups=[]
    matched,placebo=defaultdict(list),defaultdict(list)
    num_terms = 0
    for i,_,_,codes,_ in survey(path):
        order = sorted([t for t in codes if len(codes[t])>=10],key=lambda t:(-len(codes[t]),t))
        num_terms+=len(order)
        if not order:
            continue
        people = codes[order[0]]
        groups.append(people)
        if len(order)>1:
            for n in [10,5]:
                res = shared(people,codes[order[1]],n)
                if res:
                    matched[n].append(res)
        for h in [10,20,30]:
            res = shift(people,mask[i,order[0]],h)
            if res:
                placebo[h].append(res)
    print("eligible terms",num_terms)
    rows=[]
    for minimum, values in matched.items():
        n,q,r,g,v = zip(*values)
        rows.append([minimum,len(n),sum(n),dec(mean(q)),dec(mean(r)),dec(mean(g)),
                     sum(x>0 for x in g),sum(x==0 for x in g),sum(x<0 for x in g),
                     dec(float(sum(v))**.5/len(v))])
        print("shared",rows[-1])
    csvfile(out,"same_people.csv",["minimum","languages","members","first","second",
            "second_minus_first","positive","ties","negative","null_sd_difference"],rows)
    rows=[]
    for h, values in placebo.items():
        n,before,after=zip(*values)
        rows.append([h,len(n),sum(n),dec(mean(before)),dec(mean(after)),
                     dec(mean(before)-mean(after)),sum(x>y for x,y in zip(before,after))])
        print("shift",rows[-1])
    csvfile(out,"shift.csv",["rotation","languages","members","local","rotated",
            "local_minus_rotated","larger_local"],rows)
    monte_carlo(groups,out)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
