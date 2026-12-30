"""Endpoint sums, with exact binomial tails and Arb enclosures of errors."""
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
from flint import arb as R,ctx
import sys
from branches import expansions,save
from recurrence import series

BASE=(16,32,64,128,256,512,1024,2048)
ORDERS=tuple(n for k in BASE for n in (k-1,k))
DEPTHS=(0,1,2,4,8,12)


def ball(a):
    return R(a.numerator)/a.denominator


def show(a):
    return a.str(21,radius=True)


@lru_cache(None)
def binomials(power):
    # Exact sums for (1-w)^power and (1+w)^power through degree n.
    u=Q(1)
    plus=minus=Q(1)
    data={}
    for n in range(1,max(ORDERS)+1):
        u*=Q(power+1-n,n)
        plus+=u*(-1)**n
        minus+=u
        if n in ORDERS:
            data[n]=(plus,minus)
    return data


def correction(power,side,n):
    p,m=binomials(power)[n]
    if side==1:
        return -ball(p)
    assert power.denominator==2
    return R(2).sqrt()*(1<<(power.numerator//2))-ball(m)


def tails(seq,prec):
    ctx.prec=prec
    L=R(8).log()
    pi=R.pi()
    c=2*R(2).sqrt()/(pi*pi.sqrt())
    scale=R(2).sqrt()/pi
    g=(R(1)/4).gamma()**4/(4*pi*pi)
    f=pi*(g-pi)/2
    values={"G":g,"F":f}
    totals={"F":R(0),"G":R(0)}
    local={side:expansions(side,max(DEPTHS)) for side in (1,-1)}
    coefficients=[]
    norms=[]
    errors=[]
    index={}
    for n,items in enumerate(seq):
        a,b,d,h=[ball(q/(1<<n)) for q in items]
        vals={"F":a*L**2+b*L+d+h*pi**2,"G":b+2*L*a}
        for label in vals:
            totals[label]+=vals[label]
        if n in ORDERS:
            parity=(-1)**n
            lead=c/(n*R(n).sqrt())
            pref=R(1)/2-R(parity)/4
            columns=[("A",a,R(1),R(0)),("B",b,-2*L,R(-2)),
                     ("C",d,L**2-pi**2/4,2*L),("D",h,R(1)/4,R(0))]
            for col,num,base,derivative in columns:
                ratio=(num/lead-base)*n
                pred=pref*base-3*derivative/2
                norm=ratio-pred
                coefficients.append(dict(n=n,label=col,scaled_deviation=show(ratio),
                                         predicted=show(pred),difference=show(norm)))
                index[n,col,"asymptotic"]=norm
        if n not in ORDERS:
            continue
        for label in ["F","G"]:
            raw=values[label]-totals[label]
            assert raw>0
            ratio=(R(n)*R(n).sqrt()/(2*c) if label=="G"
                   else 2*n*n*R(n).sqrt()/(3*c))
            norm=raw*ratio
            norms.append(dict(n=n,label=label,tail=show(raw),normalized=show(norm)))
            index[n,label,"raw"]=raw
            updates={1:R(0),-1:R(0)}
            for j in range(max(DEPTHS)+1):
                for side in (1,-1):
                    power,terms=local[side][label]
                    updates[side]+=scale*ball(terms[j])*correction(power+j,side,n)
                if j in DEPTHS:
                    pos=raw-updates[1]
                    both=pos-updates[-1]
                    errors.append(dict(n=n,label=label,last=j,uncorrected=show(raw),
                                       only_positive=show(pos),both=show(both),
                                       absolute_both=show(abs(both))))
                    index[n,label,j,"positive"]=pos
                    index[n,label,j,"both"]=both
    return coefficients,norms,errors,index

def run(out):
    seq=series(max(ORDERS))
    *_,small=tails(seq,384)
    co,base,rows,large=tails(seq,640)
    assert small.keys()==large.keys()
    assert all(small[k].overlaps(large[k]) for k in large)
    print("ball comparisons",len(large))
    for label in ("G","F"):
        for n in (15,16,63,64,2047,2048):
            a=large[n,label,"raw"]
            b=abs(large[n,label,12,"positive"])
            d=abs(large[n,label,12,"both"])
            print(label,n,a.str(5),b.str(5),d.str(5))
    save(out,"coefficients",co)
    save(out,"tails",base)
    save(out,"corrected",rows)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run(Path(sys.argv[1]))
