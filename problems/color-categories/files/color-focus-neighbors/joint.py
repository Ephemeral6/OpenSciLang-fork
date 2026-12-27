"""One relabeling per full naming profile, across all qualifying terms.

Keep the original statistic, including singleton contributions. Its conditional
mean under restricted permutations need not be zero. Only a block's diagonal
can move. Use the same row weights for each term as in the original statistic.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations,product
from pathlib import Path
from statistics import mean,pvariance
import sys

from focal import survey, matrix, scores, cantelli
from report import csvfile,dec


def moments(terms,people,active):
    # Each language has all qualifying terms, also when scoring a subset.
    who = set().union(*people.values())
    blocks=defaultdict(list)
    for i in sorted(who):
        signature=tuple(k for k in terms if i in people[k])
        blocks[signature].append(i)
    observed=mean(scores(terms[t])[2] for t in active)
    delta,var=F(0),F(0)
    for signature, members in blocks.items():
        n=len(members)
        if n<2:
            continue
        common=[t for t in signature if t in active]
        if not common:
            continue
        def entry(i,j):
            return sum(terms[t][people[t][i]][people[t][j]]/(len(terms[t])-1)
                       for t in common)/len(active)
        b=[[entry(i,j) for j in members] for i in members]
        _,_,d,v=scores(b)
        # Delta for this block is a centered trace, not the block's peer gap.
        delta+=(n-1)*d
        var+=(n-1)**2*v
    counts=(len(who),sum(len(v) for v in blocks.values() if len(v)>1),
            sum(len(v)*len(k) for k,v in blocks.items() if len(v)>1))
    return counts,observed,observed-delta,delta,var


def toys():
    # Two overlapping terms. 0,1 can swap jointly, 2 remains fixed,
    # and 3,4,5 can swap with each other. Recompute the full statistic.
    who={"a":[0,1,2],"b":[0,1,3,4,5]}
    people={t:{i:j for j,i in enumerate(rows)} for t,rows in who.items()}
    terms={t:[[F((2*i+i*j+j)%5,4) for j in w] for i in w] for t,w in who.items()}
    for active in (["a"],["b"],["a","b"]):
        counts,obs,baseline,d,v=moments(terms,people,active)
        vals=[]
        for p,q in product(permutations([0,1]),permutations([3,4,5])):
            mapping=p+(2,)+q
            gaps=[]
            for t in active:
                b=[[row[people[t][mapping[j]]] for j in who[t]] for row in terms[t]]
                gaps.append(scores(b)[2])
            vals.append(mean(gaps))
        assert counts==(6,5,7) and len(vals)==12
        assert mean(vals)==baseline and pvariance(vals)==v and vals[0]==obs and d==obs-baseline
    print("overlapping term checks passed")


def main(path,out):
    toys()
    rows=[]
    summaries=defaultdict(list)
    for lang,name,_,g,_ in survey(path):
        order=sorted([k for k,v in g.items() if len(v)>=10],key=lambda t:(-len(g[t]),t))
        if not order:
            continue
        indexes={t:{p.person:j for j,p in enumerate(g[t])} for t in order}
        terms={t:matrix(g[t]) for t in order}
        for tag,active in [("all",order),("first",order[:1]),("others",order[1:])]:
            if not active:
                continue
            counts,obs,base,gap,var=moments(terms,indexes,active)
            summaries[tag].append((obs,base,gap,var))
            if tag=="all":
                rows.append([lang,name,len(order),*counts,dec(obs),dec(base),dec(gap),dec(var),
                             str(gap),str(var)])
    print("totals",list(map(sum,zip(*(r[2:6] for r in rows)))))
    csvfile(out,"joint.csv",["language","name","terms","people","movable_people",
            "movable_memberships","observed","reference_mean","centered","variance",
            "centered_exact","variance_exact"],rows)
    output=[]
    for tag,records in summaries.items():
        obs,base,gap,v=zip(*records)
        sd=float(sum(v))**.5/len(v)
        output.append([tag,len(records),dec(mean(obs)),dec(mean(base)),dec(mean(gap)),
                       dec(sd),dec(cantelli(gap,v)),sum(x>0 for x in gap),sum(x==0 for x in gap),
                       sum(x<0 for x in gap),dec(sum(gap)),dec(sum(v))])
        print(output[-1])
    csvfile(out,"joint_summary.csv",["variant","languages","observed","reference_mean",
            "centered","reference_sd","cantelli","positive","ties","negative","sum_gap",
            "sum_variance"],output)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
