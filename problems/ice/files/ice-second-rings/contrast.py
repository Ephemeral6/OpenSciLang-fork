"""Within-class paths, interactions, reverse order, and newly available rings."""
from pathlib import Path
from collections import Counter
from statistics import median
import sys
import numpy as np
from second import TAGS,read,prior
from rings import write_csv,edges
from modes import frames


def ring(r):
    p=list(map(int,r["vertices"].split()))
    return set(zip(p,p[1:]+p[:1]))


def run(old,out):
    initial,mid,first=prior(old)
    previous={r['trial']:r for r in first}
    flags={r['trial']:r for r in read(old/'verified.csv')}
    source={key:set(edges(x)) for key,x in frames(out/"paths.xyz")}
    evidence={r['trial']:r for r in read(out/"eligibility.csv")}
    checks={r['trial']:r for r in read(out/"modes2.csv")}
    rows=[]
    for v in read(out/'second.csv'):
        t={**v,**evidence[v['trial']]}
        key,tag=t['trial'],t['tag']
        changed=ring(t)-source[tag]
        back={(b,a) for a,b in ring(mid[t['via']])}
        assert changed<=back
        assert bool(changed)==(not t["original"])
        t["new_edges"]=len(changed)
        t["valid"]=int(t["accepted"])
        t["eigen"]=float(checks[key]['lowest'])
        rows.append(t)
    assert len(rows)==586
    paths=[]
    changes=[]
    compare=[]
    for tag in TAGS:
        subset=[r for r in rows if r["tag"]==tag]
        ok=[r for r in subset if r["valid"]]
        baseline=min([0]+[float(r["delta"]) for r in first
                        if r['tag']==tag and flags[r['trial']]['category_retained']=="1"])
        for key in sorted({r['via'] for r in subset}):
            g=[r for r in ok if r['via']==key]
            best=min(g,key=lambda v:float(v['total']))
            paths.append(dict(via=key,path=best["path"],tag=tag,first=best["first_delta"],
                              tested=sum(t['via']==key for t in subset),same=len(g),
                              last_drops=sum(float(r['second_delta'])<-.001 for r in g),
                              best_of_two=best['trial'],net=best["total"],core=best["last_core"],
                              exact=best["target"],new_edges=best["new_edges"]))
        best=min(ok,key=lambda t:float(t["total"]))
        def allow(rule):
            val=min([baseline]+[float(r["total"]) for r in ok if rule(r)])
            return val if val<baseline-.001 else baseline
        greedy=allow(lambda r:r["path"]=="best")
        downhill=allow(lambda r:r["path"]!="up")
        all_moves=allow(lambda r:True)
        up=min(float(r["total"]) for r in ok if r["path"]=="up")
        compare.append(dict(tag=tag,initial=initial[tag],one=baseline,greedy=greedy,
                            any_down=downhill,with_up=all_moves,only_up=up,
                            best=best['trial'] if all_moves<baseline-.001 else "stop",
                            old_rings_only=allow(lambda t:bool(t["original"])),
                            exact_only=allow(lambda t:int(t["target"])),
                            absolute=initial[tag]+all_moves))
        for v in ok:
            if float(v["total"])<baseline-.001:
                overlap=ring(v)-source[tag]
                changes.append(dict(trial=v["trial"],via=v["via"],original=v["original"],
                                    first_ring=mid[v["via"]]["vertices"],second_ring=v["vertices"],
                                    new_edges=" ".join(f"{i}>{j}" for i,j in sorted(overlap)),
                                    shared=v["overlap"],net=v["total"],gain=baseline-float(v["total"]),
                                    core=v["last_core"],exact=v["target"],eigen=v["eigen"]))
    write_csv(out/"paths.csv",paths)
    write_csv(out/"best.csv",compare)
    write_csv(out/"improvements.csv",changes)
    matched=[r for r in rows if r["original"] and r["overlap"]=="0" and r["valid"]
             and r["target"]=="1" and flags[r["original"]]["category_retained"]=="1"
             and previous[r["original"]]["exact"]=="1"]
    flips={(r['via'],r['original']):r for r in matched}
    orders=[]
    for (a,b),r in sorted(flips.items()):
        if a<b and (b,a) in flips:
            u=flips[b,a]
            diff=float(r['energy'])-float(u['energy'])
            orders.append(dict(one=a,two=b,first=r["trial"],second=u["trial"],difference=diff,
                               same_graph=int(source[r['trial']]==source[u['trial']]),
                               same_core=int(r['last_core']==u['last_core'])))
    write_csv(out/"orders.csv",orders)
    stats=[]
    for name in ("all",*TAGS):
        s=[r for r in matched if r["tag"]==name or name=="all"]
        x=[float(r["interaction"]) for r in s]
        extreme=max(s,key=lambda t:abs(float(t["interaction"])))
        stats.append(dict(tag=name,n=len(s),minimum=min(x),maximum=max(x),
                          median_abs=median(map(abs,x)),over_point1=sum(abs(v)>.1 for v in x),
                          over_one=sum(abs(v)>1 for v in x),extreme=extreme["trial"],
                          changed_sign=sum(float(r["second_delta"])*float(previous[r['original']]['delta'])<0
                                and min(abs(float(r["second_delta"])),abs(float(previous[r['original']]['delta'])))>.001
                                for r in s)))
    write_csv(out/"interaction.csv",stats)
    reverse=[r for r in rows if r['reverse']=="1"]
    switches=[]
    for v in matched:
        single=float(previous[v['original']]['delta'])
        later=float(v["second_delta"])
        if single*later<0 and min(abs(single),abs(later))>.001:
            switches.append(dict(trial=v['trial'],other=v['original'],alone=single,after=later,
                                 difference=later-single,first=v["first_delta"],total=v["total"]))
    write_csv(out/"switches.csv",switches)
    from paired import rms
    from rings import load
    ref=load(old.parent/"20261226-174410-ephemeral6-4ec5"/"tip4p-n160-ice-seed8.xyz")
    own=next(x for key,x in frames(out/"paths.xyz") if key=="160i-46-16")
    match=set(edges(ref))==set(edges(own))
    print("seed 8 match",match,rms(own,ref))
    print("inverse",len(reverse),max(abs(float(t['total'])) for t in reverse),
          sum(int(t['graph_return']) for t in reverse))
    print("new",sum(bool(t["new_edges"]) for t in rows),"apart",len(matched),
          "orders",len(orders),"max change",max(abs(t["difference"]) for t in orders),
          "graph",sum(t["same_graph"] for t in orders),"core",sum(t["same_core"] for t in orders))
    print("more",len(changes),stats[0])
    print("gaps",[(p['tag'][:-1],p['absolute']-q['absolute']) for p,q in zip(compare[::2],compare[1::2])])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run(*map(Path,sys.argv[1:3]))
