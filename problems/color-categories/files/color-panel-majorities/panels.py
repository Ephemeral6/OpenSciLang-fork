"""Nested majorities on the published fixed-roster histograms. Standard library."""
from fractions import Fraction as F
from pathlib import Path
from collections import Counter,defaultdict
from math import comb
from time import perf_counter
import csv,sys

SIZES=range(2,9)
H=F(1,2)


def read(file):
    with file.open(encoding='utf8') as f:
        return list(csv.DictReader(f))


def write(file,rows):
    with file.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def exact(k,d,r):
    return sum(comb(r,j)*k**j*(d-k)**(r-j) for j in range(r//2+1,r+1))


def panels(root,o,r):
    out=[]
    raw=read(root/f'hist{o}.csv')
    for m in SIZES:
        d=comb(10,m)
        nums=[exact(k,d,r) for k in range(d+1)]
        assert nums[0]==0 and nums[-1]==d**r
        assert all(a+b==d**r for a,b in zip(nums,reversed(nums)))
        step=max(b-a for a,b in zip(nums,nums[1:]))
        for t in raw:
            if int(t['m'])!=m:
                continue
            counts=list(map(int,t['distribution'].split()))
            n=int(t['sets'])
            assert n==sum(counts)==comb(int(t['n']),10) and len(counts)==d+1
            assert sum(i*q for i,q in enumerate(counts))==int(t['both'])
            flags=int(t['near_edge'])+int(t['near_ring'])
            num=sum(x*y for x,y in zip(nums,counts))
            den=n*d**r
            p=F(num,den)
            pad=F(step*flags,den)
            low=max(F(0),p-pad)
            high=min(F(1),p+pad)
            assert high<H or low>H
            out.append(dict(origin=o,inner=r,m=m,language=t['language'],id=t['id'],
                            value=p,low=low,high=high,flags=flags))
    assert len(out)==len({(t['m'],t['id']) for t in out})==553
    return out


def hist(rows):
    return {m:[r for r in rows if r['m']==m] for m in SIZES}


def compare(z,w,l):
    # Pointwise worst difference over the independent uncertainty intervals.
    shift=0
    coeff=Counter()
    for a,k,s in [(w,'low',1),(l,'high',-1)]:
        for r in z[a]:
            p=r[k]
            shift+=s*(p>H)
            q=min(p,1-p)
            if q:
                coeff[q]+=s if p<H else -s
    terms=sorted(((q,v) for q,v in coeff.items() if v),reverse=True)
    return shift,terms


def ceildiv(a,b):
    return -(-a//b)


def upper_power(x,n,scale):
    y=ceildiv(x.numerator*scale,x.denominator)
    z=scale
    while n:
        if n%2:
            z=ceildiv(z*y,scale)
        n//=2
        y=ceildiv(y*y,scale)
    return z


def tail(d,terms,b):
    # Bound only negative tails; use a common scale for all upward rounding.
    unit=1<<80
    if d>0:
        weight=sum(-v*upper_power(4*q*(1-q),b,unit) for q,v in terms if v<0)
        return d*unit-weight
    if d==0 and terms and terms[0][1]>0:
        t,c=terms[0]
        weight=sum(-v*upper_power(q*(1-q)/(t*(1-t)),b,unit) for q,v in terms if v<0)
        return c*unit-weight
    return -1


def certificate(z):
    for w in SIZES:
        records=[]
        for m in SIZES:
            if w==m:
                continue
            d,t=compare(z,w,m)
            if d<0 or d==0 and (not t or t[0][1]<0):
                break
            b=1
            while b<=10000000 and tail(d,t,b)<=0:
                b*=2
            if b>10000000:
                break
            low=-1
            while b>low+1:
                j=(b+low)//2
                if tail(d,t,j)>0:
                    b=j
                else:
                    low=j
            records.append(dict(winner=w,other=m,limit_gap=d,largest=t[0][0] if t else 0,
                                multiplicity=t[0][1] if t else 0,index=b,slack=tail(d,t,b)))
        else:
            return records
    raise ValueError('No common certified winner')


def enclose(q,end,unit):
    # Monotone decreasing majority probability when q < 1/2.
    def bounds(x):
        return x.numerator*unit//x.denominator,ceildiv(x.numerator*unit,x.denominator)
    t,u=bounds(q)
    a,c=bounds(2*q*(1-q))
    l,h=bounds(q*(1-q)*(1-2*q))
    for b in range(end):
        yield t,u
        if not u:
            return
        t=max(0,t-h)
        u=max(0,u-l)
        low=(b+2)*unit
        l=l*a*(2*b+3)//low
        h=ceildiv(h*c*(2*b+3),low)


def sweep(z,end,bits):
    unit=1<<bits
    base=79*unit
    grid={}
    for m in SIZES:
        for k in ['low','high']:
            acc=[0]*end
            offset=0
            for r in z[m]:
                p=r[k]
                offset+=unit*(p>H)
                q=min(p,1-p)
                if q:
                    for b,(l,h) in enumerate(enclose(q,end,unit)):
                        acc[b]+=(l if k=='low' else h) if p<H else -(h if k=='low' else l)
            grid[m,k]=[x+offset for x in acc]
    winners=[]
    for b in range(end):
        w=max(SIZES,key=lambda m:grid[m,'low'][b])
        runner=max((m for m in SIZES if m!=w),key=lambda m:grid[m,'high'][b])
        gap=grid[w,'low'][b]-grid[runner,'high'][b]
        if gap<=0:
            raise ArithmeticError((b,w,runner,gap))
        winners.append((w,gap,runner))
    return winners,grid,base


def run(root,out,bits=112):
    from itertools import groupby
    start=perf_counter()
    out.mkdir(exist_ok=True,parents=True)
    overall,rates,certs,windows,examples=[],[],[],[],[]
    for o in range(1,5):
        for r in (3,5):
            data=panels(root,o,r)
            rates.extend(data)
            z=hist(data)
            cs=certificate(z)
            end=max(row['index'] for row in cs)
            for t in cs:
                certs.append(dict(origin=o,inner=r,**t))
            for m in SIZES:
                q=min(z[m],key=lambda a:abs(a['value']-H))
                overall.append(dict(origin=o,inner=r,m=m,above=sum(t['value']>H for t in z[m]),
                                    nearest=q['language'],p=q['value'],flagged=sum(t['flags'] for t in z[m])))
            wins,grid,scale=sweep(z,end,bits)
            print(o,r,'up to',2*end-1,'elapsed',round(perf_counter()-start,2),flush=True)
            for w,g in groupby(enumerate(wins),key=lambda x:x[1][0]):
                span=list(g)
                b,(_,gap,next_m)=min(span,key=lambda p:p[1][1])
                windows.append(dict(origin=o,inner=r,start=2*span[0][0]+1,finish=2*span[-1][0]+1,
                                    winner=w,worst_at=2*b+1,other=next_m,minimum=gap,scale=scale))
                print(windows[-1],flush=True)
            for b in sorted({0,1,2,3,4,5,12,25,50,end-1}|{j for j in range(end) if j and wins[j][0]!=wins[j-1][0]}):
                for m in SIZES:
                    examples.append(dict(origin=o,inner=r,outer=2*b+1,m=m,low=grid[m,'low'][b],
                                         high=grid[m,'high'][b],scale=scale,winner=wins[b][0]))
            assert wins[-1][0]==cs[0]['winner']
    for name,rows in [('rates',rates),('limits',overall),('tails',certs),('finite',windows),('points',examples)]:
        write(out/(name+'.csv'),rows)
    print('elapsed',perf_counter()-start)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    run(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else 112)
