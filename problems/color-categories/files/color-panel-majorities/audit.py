"""Check the short proof, cubic identity and selected boundaries from the histograms."""
import sys,csv
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict,Counter
from math import comb
from decimal import Decimal as D,localcontext


def read(path):
    with path.open(encoding='utf8') as f:
        return list(csv.DictReader(f))


def write(path,rows):
    with path.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def poly(x,r):
    if r==3:
        return x*x*(3-2*x)
    assert r==5
    return x**3*(10-15*x+6*x*x)


def check(root,out):
    archived={(int(t['origin']),int(t['inner']),int(t['m']),t['id']):t for t in read(out/'rates.csv')}
    control={(int(t['origin']),int(t['m']),int(t['votes'])):float(t['v'])
             for v in read(root/'votes.csv') for t in [dict(origin=v['origin'],m=v['m'],votes=k,v=v['v'+str(k)]) for k in (3,5)]}
    half=F(1,2)
    details=[]
    clipped=[]
    main=defaultdict(list)
    alt=defaultdict(list)
    for o in range(1,5):
        for t in read(root/f'hist{o}.csv'):
            m=int(t['m'])
            d=comb(10,m)
            dist=list(map(int,t['distribution'].split()))
            n=sum(dist)
            mu,s2,s3=[F(sum(j**i*a for j,a in enumerate(dist)),n*d**i) for i in (1,2,3)]
            var=s2-mu**2
            skew=s3-3*mu*s2+2*mu**3
            for r in (3,5):
                p=sum(poly(F(k,d),r)*c for k,c in enumerate(dist) if c)/n
                other=poly(mu,r)
                if r==3:
                    assert p-other==3*(1-2*mu)*var-2*skew
                    details.append(dict(origin=o,m=m,id=t['id'],language=t['language'],mu=mu,
                                        variance=var,third=skew,diff=p-other,
                                        cross=int((p-half)*(other-half)<0)))
                rr=archived[o,r,m,t['id']]
                assert p==F(rr['value'])
                main[o,r,m].append((p,F(rr['low']),F(rr['high'])))
                alt[o,r,m].append(other)
    for k,g in main.items():
        assert len(g)==79
        assert abs(float(sum(v[0] for v in g)/79)-control[k[0],k[2],k[1]])<1.e-12
    for o in range(1,5):
        for r in (3,5):
            start=3 if r==3 and o!=4 else 1
            winner=5 if start==3 else 6
            lower=sum(v[1] for v in main[o,r,winner])
            assert all(lower>sum(v[2] for v in main[o,r,m]) for m in range(2,9) if m!=winner)
            for l in (2,3,4,5,7,8):
                events=Counter()
                for m,sign,col in ((6,1,1),(l,-1,2)):
                    for t in main[o,r,m]:
                        p=t[col]
                        g=(p if start==1 else poly(p,3))-half
                        assert g
                        events[abs(g)]+=sign if g>0 else -sign
                # Piecewise linear accumulation in absolute transformed distance.
                slope=sum(events.values())
                value=last=F(0)
                values=[]
                for z,a in sorted(events.items()):
                    value+=slope*(z-last)
                    values.append(value)
                    slope-=a
                    last=z
                assert value>0 and min(values)>=0 and slope==0
                clipped.append(dict(origin=o,inner=r,other=l,outer=start,
                                    nodes=len(values),minimum=min(values)/79,final=value/79))
    write(out/'moments.csv',details)
    write(out/'clipping.csv',clipped)
    print('checks',len(archived),len(clipped),sum(t['nodes'] for t in clipped))
    print('cross',Counter((t['origin'],t['m']) for t in details if t['cross']))
    return alt


def direct(q,n,choose):
    if q==0 or q==1:
        return D(q.numerator)
    rev=q>F(1,2)
    s=1-q if rev else q
    p=D(s.numerator)/D(s.denominator)
    v=1-p
    j=(n+1)//2
    term=choose*p**j*v**(n-j)
    ans=term
    ratio=p/v
    while j<n and term>D('1e-58'):
        term=term*ratio*(n-j)/(j+1)
        ans+=term
        j+=1
    return 1-ans if rev else ans


def compare(out,alt):
    rows=[]
    for r in read(out/'boundary.csv'):
        k,n=int(r['inner']),int(r['outer'])
        choose=D(comb(n,n//2))
        with localcontext() as ctx:
            ctx.prec=68
            ctx.Emin=-9999999
            def avg(m):
                return sum(direct(q,n,choose) for q in alt[3,k,m])/79
            diff=avg(6)-avg(5)
            low,high=[D(r[key])/D(r['scale']) for key in ('low','high')]
            assert low-D('1e-25')<=diff<=high+D('1e-25')
            rows.append(dict(inner=k,outer=n,nominal=diff,low=low,high=high))
    write(out/'direct.csv',rows)
    print('boundary comparisons',len(rows))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    out=Path(sys.argv[2])
    alt=check(Path(sys.argv[1]),out)
    if '--short' not in sys.argv:
        compare(out,alt)
