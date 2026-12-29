"""Reconstruct all primary gains from older tables and enumerate a control."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
import csv
import sys
from joint import save,sign


def rows(root,k):
    with (root/(k+".csv")).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def interpolate(tab,m):
    # m*(m-1)*gain is a degree <= 2 polynomial. Use three nonconsecutive sizes.
    used=(2,4,8)
    q=F(0)
    for i in used:
        t=tab[i]*i*(i-1)
        for j in used:
            if j!=i:
                t*=F(m-j,i-j)
        q+=t
    return q/(m*(m-1))


def synthetic():
    # IID fair signs, two pair statistics evaluated against zero.
    out=[]
    for m in range(2,11):
        gains=[]
        for x in product((-1,1),repeat=m):
            pairs=list(combinations(x,2))
            f=sum(3*F(p+q,2) for p,q in pairs)/len(pairs)
            p=sum(F(1+2*i*j) for i,j in pairs)/len(pairs)
            gains.append(f*f-p*p)
        ref=sum(gains)/len(gains)
        assert ref==-1+F(9,m)-F(8,m*(m-1))
        out.append(dict(m=m,assignments=len(gains),mean_gain=str(ref)))
    assert [sign(F(t["mean_gain"])) for t in out]==list("-+++++---")
    return out


def run(edge,ring,out):
    save(out,"synthetic",synthetic())
    curves=rows(out,"curves")
    summaries=rows(out,"coefficients")
    stats=[]
    for source,code,field in [(edge,"id","edge"),(ring,"code","ring")]:
        tab=defaultdict(dict)
        for u in rows(source,"training"):
            tab[u[code]][int(u["training"])]=F(u["gain"])
        differences=[]
        for v in curves:
            check=interpolate(tab[v["id"]],int(v["m"]))
            differences.append(abs(float(check)-float(v[field])))
            assert sign(check)==sign(float(v[field]))
        assert max(differences)<1.e-12
        print(field,"reconstruction",max(differences))
        for name in ("primary","start2","start3","start4","screen"):
            tests=[r for r in summaries if r["case"]==name]
            outcomes=Counter()
            for t in tests:
                a,b,c=[float(t[field+"_"+letter]) for letter in "abc"]
                m=range(2,int(t["n"])-1)
                seq=[a+b/i+c/(i*(i-1)) for i in m]
                delta=[-(b*(i-1)+2*c)/(i*(i-1)*(i+1)) for i in list(m)[:-1]]
                assert max(abs(x-y-d) for x,y,d in zip(seq[1:],seq,delta))<1.e-14
                outcomes["monotone"]+=min(delta)>0
                outcomes["up"]+=sum(x<0<y for x,y in zip(seq,seq[1:]))
                outcomes["down"]+=sum(y<0<x for x,y in zip(seq,seq[1:]))
                outcomes["two"]+=int(t[field+"_changes"])==2
            stats.append(dict(metric=field,case=name,n=len(tests),**outcomes))
    save(out,"steps",stats)
    stable=[]
    for r in summaries:
        if r["case"]!="primary":
            continue
        subset=[t for t in summaries if t["case"]!="screen" and t["id"]==r["id"]]
        assert len(subset)==4
        state={t["all_sizes"] for t in subset}
        z=[v for v in curves if v["id"]==r["id"]]
        sizes=[int(t["m"]) for t in z if t["signs"]=="++"]
        stable.append(dict(id=r["id"],language=r["language"],area=r["area"],n=r["n"],
                           primary=r["all_sizes"],four_origins=next(iter(state)) if len(state)==1 and "varies" not in state else "mixed",
                           first_joint_positive=min(sizes) if sizes else "",
                           last_edge=z[-1]["edge"],last_ring=z[-1]["ring"]))
    save(out,"stability",stable)
    print("stable",Counter(t["four_origins"] for t in stable))
    print("always fail",[v["language"] for v in stable if v["four_origins"]=="--"])
    print("first joint",Counter(t["first_joint_positive"] for t in stable))
    print("one positive",[(v["language"],v["four_origins"]) for v in stable if v["primary"]=="+-"])


if __name__=="__main__":
    run(*[Path(t) for t in sys.argv[1:4]])
