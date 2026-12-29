"""Certify the minimum losses a second way, without scanning directions.

Every subset of at most three beneficiaries whose gradients surround zero
forces a loss somewhere inside it. The mean gradient can be included in
such a certificate but cannot be discarded. Enumerate the resulting hitting
set problem exactly, independently of angular ordering.
"""
import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"color-unseen-wcs"))
from inputs import prepare,save,AREAS,LEFT,RIGHT,responses,NAMES,screen


def read(folder,name):
    with (folder/(name+".csv")).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def cross(u,v):
    return u[0]*v[1]-v[0]*u[1]


def constraints(raw):
    points=list(raw)
    size=len(raw)
    points.append(tuple(map(sum,zip(*raw))))
    # Positive rescaling of a vector cannot change feasibility.
    v=[(a.numerator*b.denominator,b.numerator*a.denominator) for a,b in points]
    pairs={(i,j):cross(v[i],v[j]) for i,j in combinations(range(size+1),2)}
    terms=set()
    def record(index):
        mask=sum(1<<i for i in index if i!=size)
        assert mask!=0
        terms.add(mask)
    for i,w in enumerate(v):
        if w==(0,0):
            record([i])
    for (i,j),a in pairs.items():
        if not a and v[i][0]*v[j][0]+v[i][1]*v[j][1]<0:
            record([i,j])
    for i,j,k in combinations(range(size+1),3):
        a,b,c=pairs[i,j],pairs[j,k],-pairs[i,k]
        if min(a,b,c)>0 or max(a,b,c)<0:
            record([i,j,k])
    return tuple(sorted(terms,key=lambda x:(x.bit_count(),x)))


def cover(terms):
    seen=0
    @lru_cache(None)
    def solve(rows):
        nonlocal seen
        seen+=1
        if not rows:
            return 0
        a=rows[0]
        best=1<<30
        while a:
            bit=a & -a
            rest=tuple(t for t in rows if not t&bit)
            best=min(best,1+solve(rest))
            a^=bit
        return best
    return solve(terms),seen


def raw_fields(archive):
    # Independent count identity and a literal clockwise walk on each square.
    result={}
    for i,name,t in responses(archive):
        y=np.array([t[c] for c in NAMES])
        a=np.stack([(y==s).sum(axis=1) for s in np.unique(y)],axis=1)
        d=((a[LEFT]-a[RIGHT])**2).sum(axis=1)
        s=(y[LEFT]!=y[RIGHT]).sum(axis=1)
        n=y.shape[1]
        S=(d-2*s)/(2*n*(n-1))
        h=S[:320].reshape(8,40)
        v=S[320:].reshape(7,40)
        def walk(r,c):
            q,z=(c+1)%40,(c+2)%40
            return (-h[r,c]+h[r,q]-v[r,z]+v[r+1,z]-h[r+2,q]
                    +h[r+2,c]-v[r+1,c]+v[r,c])/8
        result[i]=np.array([[walk(r,c) for c in range(40)] for r in range(6)])
    return result


def audit(files,prior,out):
    items=read(out,"languages")
    weights=read(out,"strategy")
    duals=read(out,"certificates")
    previous={(r["domain"],int(r["code"])):r for r in read(prior,"language")}
    people,V=prepare(*files)
    fields=raw_fields(files[0])
    rows=[]
    for desc in read(out,"regions"):
        name=desc["domain"]
        g=desc["region"]
        def subset(table):
            return [r for r in table if r["domain"]==name and r["region"]==g]
        pop=screen(people) if name=="screen" else people
        mask={"all":slice(None),"dark":slice(5,6),"light":slice(1),
              "screen":slice(None),"middle":slice(1,5)}[name]
        labels=desc["donors"].split("/")
        selected=subset(items)
        vectors=[(F(x["v1"]),F(x["v2"])) for x in selected]
        terms=constraints(vectors)
        minimum,nodes=cover(terms)
        assert minimum==int(desc["min_worse"])
        H=[F(desc[k]) for k in ("h11","h12","h22")]
        assert H[0]>0 and H[0]*H[2]-H[1]**2==F(desc["det"])>0
        cert={r["code"]:F(r["coefficient"]) for r in subset(duals)}
        if minimum:
            assert sum(cert.values())==1 and min(cert.values())>0
            assert all(sum(F(t[k])*cert.get(t["code"],0) for t in selected)==0 for k in ("v1","v2"))
        else:
            assert not cert
        samples=[[p for p in pop if p.area==h] for h in labels]
        means=np.array([np.mean([fields[p.code][mask] for p in group],axis=0)
                        for group in samples])
        target=np.array([fields[int(t["code"])][mask] for t in selected])
        default=np.mean((means.mean(axis=0)-target)**2,axis=(1,2))
        dev=0.
        for row in subset(weights):
            rule=row["rule"]
            w=[F(row[k]) for k in ("first","second","third")]
            assert sum(w)==1 and min(w)>=0
            if rule=="languages":
                assert w==[F(len(x),sum(map(len,samples))) for x in samples]
            if name!="screen":
                key="full" if name=="all" else name
                for t in selected:
                    v=previous[key,int(t["code"])]
                    assert abs(float(t["base"])-float(v["direct"]))<2.e-15
                if rule=="precision":
                    var=np.array([sum(float(previous[key,p.code]["panel_noise"])
                                      for p in x)/len(x)**2 for x in samples])
                    test=1/var if min(var)>0 else np.ones(3)
                    np.testing.assert_allclose(test/test.sum(),list(map(float,w)),atol=1.e-13,rtol=0)
            x,y=w[0]-F(1,3),w[1]-F(1,3)
            q=H[0]*x*x+2*H[1]*x*y+H[2]*y*y
            true=[2*(a*x+b*y)-q for a,b in vectors]
            check=np.tensordot(np.array(list(map(float,w))),means,axes=(0,0))
            direct=default-np.mean((check-target)**2,axis=(1,2))
            dev=max(dev,max(abs(direct-np.array(list(map(float,true))))))
            assert sum(t<0 for t in true)==int(row["worse"])
            assert sum(t>0 for t in true)==int(row["better"])
            assert float(sum(true)/len(true))==float(row["gain"])
            if rule=="fewest":
                assert min(sum(true),q)>0 and int(row["worse"])==minimum
            if rule=="mean":
                # First order bound on every tangent to a simplex vertex.
                a,b=[sum(t)/len(t) for t in zip(*vectors)]
                l=a-H[0]*x-H[1]*y
                r=b-H[1]*x-H[2]*y
                assert max(l,r,0)<=l*w[0]+r*w[1]
        assert dev<1.e-14
        rows.append(dict(domain=name,area=g,constraints=len(terms),states=nodes,
                         min_worse=minimum,max_loss_difference=dev))
    print("verified",len(rows),"domains by area. max difference",
          max(r["max_loss_difference"] for r in rows))
    save(out,"audit",rows)


if __name__=="__main__":
    audit([Path(k) for k in sys.argv[1:4]],Path(sys.argv[4]),Path(sys.argv[5]))
