"""Every short second ring after strictly downhill or least uphill starts."""
from pathlib import Path
import sys
import csv
from time import perf_counter,process_time
from collections import Counter
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'ice-direct-rings'))
from rings import edges,cycles,propose,write_csv
from energy import evaluate,relax
from modes import frames

TAGS=("90i","90d","140i","140d","160i","160d")


def read(file):
    with file.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def prior(folder):
    first=[r for r in read(folder/'trials.csv') if r['mode']=='direct' and r['tag'] in TAGS]
    retain={r['trial'] for r in read(folder/'verified.csv') if r['category_retained']=='1'}
    start={r['tag']:float(r['energy']) for r in read(folder/'inputs.csv')}
    chosen={}
    for tag in TAGS:
        available=sorted([r for r in first if r["tag"]==tag and r["trial"] in retain],
                         key=lambda r:(float(r["delta"]),int(r["index"])))
        ups=[r for r in available if float(r["delta"])>.001]
        downs=[r for r in available if float(r["delta"])<-.001]
        for i,r in enumerate(downs+[ups[0]]):
            assert int(r["exact"])==1
            which="up" if i==len(downs) else "best" if i==0 else "down"
            chosen[r['trial']]=dict(**r,path=which)
    assert Counter(r["path"] for r in chosen.values())=={"best":5,"down":3,"up":6}
    return start,chosen,first


def scan(folder):
    _,chosen,_=prior(folder)
    total=atoms=0
    for key,mols in frames(folder/"end.xyz"):
        if key not in chosen:
            continue
        g=edges(mols)
        assert all(len(v)==1 for v in g.values()) and not any((j,i) in g for i,j in g)
        assert len({(i,h[0]) for (i,j),h in g.items()})==len(g)
        rings=list(cycles(g))
        print(key,chosen[key]["path"],Counter(map(len,rings)))
        total+=len(rings)
        atoms+=3*len(mols)*len(rings)
    print(total,atoms,atoms*35)


def dump(f,key,x,precision=7):
    f.write(str(3*len(x))+"\nmodel=tip4p "+key+"\n")
    for sites in x:
        for label,p in zip("OHH",sites):
            f.write(label+" "+" ".join(f"{v:.{precision}f}" for v in p)+"\n")


def run(folder,out):
    tic,cpu=perf_counter(),process_time()
    out.mkdir(exist_ok=True,parents=True)
    start,chosen,first=prior(folder)
    previous={(r["tag"],r["vertices"]):r for r in first}
    all_rows=[]
    time_rows=[]
    with (out/"paths.xyz").open("w",encoding="ascii",newline="") as f:
        for tag,x in frames(folder/"starts.xyz"):
            if tag in TAGS:
                dump(f,tag,x,8)
        middle={key:x for key,x in frames(folder/"end.xyz") if key in chosen}
        assert set(middle)==set(chosen)
        for key,x in middle.items():
            dump(f,key,x,8)
        for key,x in middle.items():
            r=chosen[key]
            tag=r["tag"]
            E=float(r["energy"])
            assert abs(evaluate(x)[0]-E)<1.e-7
            first_ring=tuple(map(int,r["vertices"].split()))
            g=edges(x)
            rings=sorted(cycles(g),key=lambda p:(len(p),p))
            assert len({(i,h[0]) for (i,j),h in g.items()})==len(g)
            assert all(len(v)==1 for v in g.values()) and not any((j,i) in g for i,j in g)
            for index,ring in enumerate(rings):
                key2=key.split("-direct")[0]+f"-{index:02d}"
                trial,goal=propose(x,g,ring)
                end,metrics=relax(trial,False)
                elapsed=metrics.pop("seconds")
                bonds=set(edges(end))
                text=" ".join(map(str,ring))
                old=previous.get((tag,text))
                change=metrics["energy"]-E
                delta=metrics["energy"]-start[tag]
                interaction=change-float(old["delta"]) if old else ""
                all_rows.append(dict(trial=key2,tag=tag,via=key,path=r['path'],k=len(ring),
                                     vertices=text,overlap=len(set(first_ring)&set(ring)),
                                     reverse=int(set(zip(first_ring,first_ring[1:]+first_ring[:1]))==
                                                 set(zip(ring[1:]+ring[:1],ring))),
                                     original=old["trial"] if old else "",
                                     first_delta=r["delta"],second_delta=change,total=delta,
                                     interaction=interaction,target=int(bonds==goal),**metrics))
                time_rows.append(dict(trial=key2,seconds=elapsed))
                dump(f,key2,end)
            f.flush()
            write_csv(out/"second.csv",all_rows)
            write_csv(out/"seconds.csv",time_rows)
            print(key,len(rings),len(all_rows),round(perf_counter()-tic,2),
                  "s, unconverged",sum(not a["converged"] for a in all_rows),flush=True)
    print("time",perf_counter()-tic,"CPU",process_time()-cpu,"calls",sum(a["calls"] for a in all_rows))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    run(*map(Path,sys.argv[1:3]))
