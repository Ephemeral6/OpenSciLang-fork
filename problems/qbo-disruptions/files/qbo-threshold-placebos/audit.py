"""Check endpoints without calling the optimizer. Requires qbo-month-placebos/verify.py."""
import sys
import csv
from pathlib import Path
from collections import defaultdict, Counter
from itertools import combinations
from bisect import bisect_left
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"qbo-month-placebos"))
import verify
SCALE=30_000_000_000

def load(root,name):
    raw=verify.inputs(root,name)
    def conv(a):
        assert int(a*SCALE)==a*SCALE
        return int(a*SCALE)
    return {m:[tuple(map(conv,x)) for _,x in rows] for m,rows in raw.items()}


def maximal(options):
    by_neg=defaultdict(list)
    for hits,neg in options:
        by_neg[neg].append(hits)
    return [(s,neg) for neg,positive in by_neg.items() for s in verify.maximal(positive)]


def corners(xs,ys,d):
    # Start with all positives. Every nonempty box mask can be
    # reached by repeatedly removing one exposed coordinate minimum.
    n=len(xs)
    full=(1<<n)-1
    todo=[full]
    seen={full}
    axis=[]
    for j in range(4):
        vals=sorted(set(x[j] for x in xs))
        shifts=[y[j]+d for y in ys]
        js=sorted(range(len(ys)),key=shifts.__getitem__)
        sweep=sorted(shifts)
        suffix=[0]*(len(ys)+1)
        for k in range(len(ys)-1,-1,-1):
            suffix[k]=suffix[k+1] | (1<<js[k])
        lower=[sum(1<<i for i,x in enumerate(xs) if x[j]==v) for v in vals]
        flags=[suffix[bisect_left(sweep,v)] for v in vals]
        axis.append((lower,flags))
    while todo:
        u=todo.pop()
        t=(1<<len(ys))-1
        for classes,flags in axis:
            for a,b in zip(classes,flags):
                if u&a:
                    t&=b
                    s=u&~a
                    if s and s not in seen:
                        seen.add(s)
                        todo.append(s)
                    break
        yield u,t


def prepare(xs,control,d):
    ys=[]
    caps=[]
    for rows in control:
        caps.append((((1<<len(rows))-1)<<len(ys),len(rows)//2))
        ys.extend(rows)
    def works(t):
        return all((t&a).bit_count()<=b for a,b in caps)
    options=maximal((u,t) for u,t in corners(xs,ys,d) if works(t))
    neg=0
    for _,v in options:
        neg|=v
    caps=[(a,b) for a,b in caps if (a&neg).bit_count()>b]
    relevant=sum(a for a,_ in caps)
    options=maximal((u,v&relevant) for u,v in options)
    return options,caps


def finite(xs,n,k,control,d):
    # Build the compatibility graph at a single proposed endpoint.
    # Any valid triple must form a triangle. A triangle still needs
    # the two positive majorities and a joint negative check.
    options,caps=prepare(xs,control,d)
    left=(1<<n)-1
    m=len(xs)-n
    def enough(z):
        return (z&left).bit_count()*2>n and (z&~left).bit_count()*2>m
    options.sort(key=lambda p:(-p[0].bit_count(),p[0],p[1]))
    T=len(options)
    tested=0
    for z,_ in options:
        assert not enough(z)
    if k==1:return T,tested
    def valid(tag):
        for a,b in caps:
            if (tag&a).bit_count()>b:
                return False
        return True
    if k==2:
        for (a,r),(b,s) in combinations(options,2):
            if enough(a|b):
                tested+=1
                assert not valid(r|s)
        return T,tested
    assert k==3
    # A vertex can be dropped if the union of its mask and all of
    # its possible neighbours cannot supply both majorities.
    adj=[0]*T
    for i,(a,r) in enumerate(options):
        for j in range(i):
            b,s=options[j]
            if valid(r|s):
                assert not enough(a|b)
                adj[i]|=1<<j
                adj[j]|=1<<i
    pending=(1<<T)-1
    change=True
    while change:
        change=False
        for i in verify.bits(pending):
            z=options[i][0]
            for j in verify.bits(adj[i]&pending):
                z|=options[j][0]
                if enough(z):break
            if not enough(z):
                pending^=1<<i
                change=True
    # For the final vertex, intersect bitsets for candidate sizes
    # before testing actual coverage of the missing points.
    by_size=[sum(1<<i for i,(a,_) in enumerate(options) if a.bit_count()>=j)
             for j in range(len(xs)+1)]
    by_first=[sum(1<<i for i,(a,_) in enumerate(options) if (a&left).bit_count()>=j)
              for j in range(n+1)]
    by_second=[sum(1<<i for i,(a,_) in enumerate(options) if (a&~left).bit_count()>=j)
               for j in range(m+1)]
    for i in verify.bits(pending):
        a,r=options[i]
        js=adj[i]&pending&~((2<<i)-1)
        for j in verify.bits(js):
            b,s=options[j]
            ab=a|b
            need1=max(0,n//2+1-(ab&left).bit_count())
            need2=max(0,m//2+1-(ab&~left).bit_count())
            last=js&adj[j]&~((2<<j)-1)&by_size[need1+need2]&by_first[need1]&by_second[need2]
            for t in verify.bits(last):
                c,v=options[t]
                if enough(ab|c):
                    tested+=1
                    assert not valid(r|s|v)
    return T,tested


def unlimited(xs,n,control,d):
    left=(1<<n)-1
    right=((1<<len(xs))-1)^left
    def banned(y):
        return sum(1<<i for i,x in enumerate(xs) if all(a<=b+d for a,b in zip(x,y)))
    rules=[[banned(y) for y in rows] for rows in control]
    rules.sort(key=lambda r: -sum(m.bit_count() for m in r)/len(r))
    ok,peak=verify.exclusion(left,right,rules)
    assert ok
    return peak


def show(xs,rows,groups,a,b):
    g0=None
    out=Counter()
    tot=[]
    for r,k in zip(rows,[0,1,2,3],strict=True):
        assert (int(r['one']),int(r['two']),int(r['boxes']))==(a,b,k)
        d=int(r['gap'])
        assert d>=0
        if not k:
            g0=d
            last=0
        else:
            assert last<=d<=g0
            last=d
        ids=list(map(int,r['blockers'].split()))
        assert len(ids)==len(set(ids)) and {a,b}.isdisjoint(ids)
        controls=[groups[m] for m in ids]
        chosen=list(map(int,r['witness'].split()))
        if d==0:
            assert not chosen
        else:
            assert chosen and (not k or len(chosen)<=k)
            assert all(0<u<(1<<len(xs)) for u in chosen)
            cuts=[tuple(min(v) for v in zip(*(xs[j] for j in verify.bits(u)))) for u in chosen]
            best=None
            for m,targets in groups.items():
                vals=sorted(min(max(c-x for c,x in zip(cut,t)) for cut in cuts) for t in targets)
                critical=vals[len(vals)//2]
                if m in (a,b):
                    assert critical<=0
                else:
                    assert critical>=d
                    best=critical if best is None else min(best,critical)
            assert best==d
            out["solutions"]+=1
        if k==0:
            peak=unlimited(xs,len(groups[a]),controls,d)
            out["dp"]+=1
            tot.append((peak,0,0))
            infinite_ids=ids
        elif d==g0:
            assert ids==infinite_ids
            out['nested']+=1
        else:
            count,tests=finite(xs,len(groups[a]),k,controls,d)
            tot.append((0,count,tests))
            out['graph']+=1
    return out,tot


def audit(root,source,out):
    rows=verify.read(source/"endpoints.csv")
    corners_given=verify.read(source/"anchors.csv")
    by_pool={s:load(root,s) for s in ["eligible","issue"]}
    a,b=by_pool.values()
    by_pool["add"]={**a,201309:b[201309]}
    by_pool["drop"]={**b,201309:a[201309]}
    result=[]
    for key,groups in by_pool.items():
        data=[r for r in rows if r["pool"]==key]
        pairs=list(combinations([m for m in groups if m%100==12],2))
        if key in ("add","drop"):
            pairs=[(201812,202212)]
        assert len(data)==4*len(pairs)
        counts=Counter()
        log=[]
        for i,(p,q) in enumerate(pairs):
            sub=data[4*i:4*i+4]
            xs=groups[p]+groups[q]
            checked,amounts=show(xs,sub,groups,p,q)
            counts+=checked
            log+=amounts
        result.append(dict(pool=key,rows=len(data),solutions=counts["solutions"],dp=counts["dp"],
                           nested=counts["nested"],graph=counts["graph"],
                           peak=max(q for q,_,_ in log),largest=max(v for _,v,_ in log),
                           final_tests=sum(n for _,_,n in log)))
        print(result[-1],flush=True)
    assert len(rows)==sum(t["rows"] for t in result)
    actual=iter(corners_given)
    for r in rows:
        k=r["pool"]
        p,q=int(r["one"]),int(r["two"])
        xs=by_pool[k][p]+by_pool[k][q]
        for i,mask in enumerate(map(int,r["witness"].split()),1):
            c=next(actual)
            assert all(r[j]==c[j] for j in ("pool","one","two","boxes"))
            assert i==int(c["number"])
            for j,name in enumerate(["u30","u50","minus40","D"]):
                assert min(xs[t][j] for t in verify.bits(mask))==int(c[name])
    assert next(actual,None) is None
    out.mkdir(parents=True,exist_ok=True)
    with (out/"checked.csv").open("w",encoding="utf8",newline="") as f:
        z=csv.DictWriter(f,fieldnames=list(result[0]),lineterminator="\n")
        z.writeheader()
        z.writerows(result)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    audit(*map(Path,sys.argv[1:4]))
