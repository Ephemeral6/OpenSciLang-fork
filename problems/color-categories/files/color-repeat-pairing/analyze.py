"""Summaries by language only. Never emit individual answers or identifiers."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path
import sys
from matching import controls, metrics, tails, disagreement
from source import load, save, valid_pair


def avg(seq):
    return sum(seq,F(0))/len(seq)


def general(users):
    """Users have two or more rows. Draw users uniformly, then their rows."""
    freqs=[Counter(row[0] for row in entries) for entries in users]
    counts=[sum(c.values()) for c in freqs]
    W=avg([F(disagreement(c.values()),comb(n,2)) for c,n in zip(freqs,counts)])
    B=avg([1-F(sum(freqs[a][k]*freqs[b][k] for k in freqs[a]),counts[a]*counts[b])
           for a,b in combinations(range(len(users)),2)])
    return W,B


def select(cells,totals,mode):
    groups={}
    for chip,data in cells.items():
        active={}
        for key,entries in data.items():
            if mode=="all_groups":
                use=len(entries)>=2
            elif mode=="no_time":
                use=len(entries)==2
            else:
                use=valid_pair(entries)
            if mode=="short" and totals[key]>20:
                use=False
            if mode=="twenty" and totals[key]!=20:
                use=False
            if use:
                active[key]=entries
        if len(active)>=(3 if mode=="larger" else 2):
            groups[chip]=active
    return groups


def remove_one(groups,values):
    """Remove an ID throughout a sample. Drop any resulting singleton cells."""
    diff=defaultdict(F)
    lost=Counter()
    base=sum(values.values(),F(0))
    for chip,users in groups.items():
        for key in users:
            diff[key]-=values[chip]
            if len(users)==2:
                lost[key]+=1
            else:
                rest=[v for k,v in users.items() if k!=key]
                _,a,b=metrics(rest)
                diff[key]+=b-a
    jack=[(base+v)/(len(groups)-lost[k]) for k,v in diff.items()]
    return min(jack),max(jack),max(lost.values(),default=0)


def run(source,out):
    out.mkdir(parents=True,exist_ok=True)
    controls()
    chips,allgroups,raw=load(source)
    samples,summary,exact,variants,blocks,counter=[],[],[],[],[],[]
    for name,cells in allgroups.items():
        n_user=Counter()
        labels=Counter()
        mult=Counter()
        repeated=Counter()
        pairs=0
        for chip,d in cells.items():
            for uid,entries in d.items():
                n_user[uid]+=len(entries)
                labels.update(row[0] for row in entries)
                mult[len(entries)]+=1
                if valid_pair(entries):
                    pairs+=1
                    repeated[uid]+=1
        groups=select(cells,n_user,"primary")
        samples.append(dict(sample=name,rows=raw[name],retained=sum(n_user.values()),
                            distinct_ids=len(n_user),chips=len(cells),terms=len(labels),
                            single=mult[1],double=mult[2],greater=sum(mult.values())-mult[1]-mult[2],
                            different_time=pairs,ids_with_pair=len(repeated),
                            ids_multi_pair=sum(t>1 for t in repeated.values()),
                            primary_chips=len(groups)))
        if len(groups)<20:
            continue
        stats=[]
        W,B={},{}
        people=Counter()
        for chip,g in groups.items():
            info,a,b=metrics(list(g.values()))
            assert (a,b)==general(list(g.values()))
            W[chip],B[chip]=a,b
            stats.append(info)
            people.update(g.keys())
        nm=sum(v[0] for v in stats)
        effects={c:B[c]-W[c] for c in groups}
        effect=avg(effects.values())
        weighted=sum(effects[c]*len(g) for c,g in groups.items())/nm
        lows,highs,lost=remove_one(groups,effects)
        bychip=[(effect*len(groups)-x)/(len(groups)-1) for x in effects.values()]
        summary.append(dict(sample=name,chips=len(groups),ids=len(people),pairs=nm,rows=nm*2,
                            within=float(avg(W.values())),between=float(avg(B.values())),
                            contrast=float(effect),rational=str(effect),pair_weight=float(weighted),
                            chip_min=float(min(effects.values())),chip_max=float(max(effects.values())),
                            positive=sum(d>0 for d in effects.values()),
                            negative=sum(d<0 for d in effects.values()),
                            zero=sum(d==0 for d in effects.values()),drop_id_min=float(lows),
                            drop_id_max=float(highs),max_lost_chips=lost,
                            drop_chip_min=float(min(bychip)),drop_chip_max=float(max(bychip))))
        p1,p2,observed,scale=tails(stats)
        exp=sum(F(k,2*n-1) for n,w,k,t in stats)
        exact.append(dict(sample=name,observed_switches=observed,expected_switches=float(exp),
                          lattice=scale,primary=float(p1),primary_exact=str(p1),
                          count=float(p2),count_exact=str(p2)))
        for n in sorted({len(g) for g in groups.values()}):
            subset=[c for c,g in groups.items() if len(g)==n]
            blocks.append(dict(sample=name,n=n,chips=len(subset),
                               within=float(avg([W[c] for c in subset])),
                               between=float(avg([B[c] for c in subset])),
                               contrast=float(avg([effects[c] for c in subset]))))
        for direction,op in [("largest",max),("smallest",min)]:
            value=op(effects.values())
            ties=sorted([c for c in effects if effects[c]==value],key=int)
            first=ties[0]
            counter.append(dict(sample=name,direction=direction,chip_number=int(first),
                                ties=len(ties),pairs=len(groups[first]),
                                within=float(W[first]),between=float(B[first]),gap=float(value)))
        for mode in ("no_time","all_groups","short","twenty","larger"):
            choice=select(cells,n_user,mode)
            q=[general(list(v.values())) for v in choice.values()]
            v=avg([b-a for a,b in q]) if len(q)>=20 else None
            variants.append(dict(sample=name,mode=mode,chips=len(q),
                                 ids=len(set(k for g in choice.values() for k in g)),
                                 contrast="" if v is None else float(v)))
        print(name,"n",nm,"gap",float(effect),"tails",float(p1),float(p2),
              "leave",float(lows),float(highs),flush=True)
    for k,rs in (("samples",samples),("primary",summary),("tails",exact),
                 ("variants",variants),("blocks",blocks),("extremes",counter)):
        save(out,k,rs)
    print("group mean",float(avg([F(q["rational"]) for q in summary])))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run(Path(sys.argv[1]),Path(sys.argv[2]))
