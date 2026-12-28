"""Outward bounds conditional on the pilot's adopted continuous model.

This calculation uses integer and rational arithmetic only until formatting.
It is independent of the randomized integration. The variables are
S=|v/v_c|^2, R=S * 10^(-b), P=sin(view angle), and F=R/(gamma*P).
Integrating the common log scale at fixed S,b,Z gives normalized F density
(2/pi)*sqrt(F*(2-F)^3), times S^(-3/2) and the depth likelihood.
"""
from collections import defaultdict
from fractions import Fraction as Q
from math import isqrt,factorial
from pathlib import Path
import csv
import hashlib
import sys
from time import perf_counter

W=10**12
# Narrow rational enclosures of constants (also checked below).
PILO=Q("3.14159265358979")
PIHI=Q("3.14159265358980")
LNLO=Q("2.30258509299404")
LNHI=Q("2.30258509299405")
# Decimal envelopes for measured speed components in absolute value (m/s),
# their errors, circular speed, and depth in projected separation units.
YLO=(19459,27631,45808)
YHI=(19460,27632,45809)
ELO=(1485,1139,4337)
EHI=(1486,1140,4338)
CLO,CHI=63282,63283
DLO,DHI=20467,20469
SLO,SHI=11614,11615


def upper(a,b):
    return -(-a//b)


def ceiling(x):
    return upper(x.numerator,x.denominator)


def floor(x):
    return x.numerator//x.denominator


def radical(x,n=W):
    k=isqrt(floor(x*n*n))
    return Q(k,n),Q(k+1,n)


def negative(x,scale=W):
    # For 0<=x<=64, (1-x/n)^n <= exp(-x) <= (1+x/n)^(-n).
    # For x>64, exp(-64)<1/W. Keep integer enclosures through the powers.
    assert x>=0
    if x>64:
        assert scale<=W
        return 0,1
    n=2**48
    fixed=2**108
    u=floor((1-x/n)*fixed)
    v=ceiling(fixed/(1+x/n))
    for _ in range(48):
        u=u*u//fixed
        v=upper(v*v,fixed)
    return u*scale//fixed,upper(v*scale,fixed)


def exp10lo(x):
    if x>=0:
        return Q(W,negative(x*LNLO)[1])
    return Q(negative(-x*LNHI)[0],W)


def exp10hi(x):
    if x>=0:
        return Q(W,negative(x*LNHI)[0])
    return Q(negative(-x*LNLO)[1],W)


def constants():
    def atan_sum(k,n):
        return sum(Q((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(n))
    assert PILO<16*atan_sum(5,14)-4*atan_sum(239,7)
    assert PIHI>16*atan_sum(5,15)-4*atan_sum(239,6)
    # ln(10)=2 atanh(9/11), geometric bound on the positive remainder.
    t=Q(9,11)
    s=sum(2*t**(2*j+1)/(2*j+1) for j in range(120))
    assert LNLO<s and s+2*t**241/(1-t*t)<LNHI
    assert negative(Q(64))[1]<=1
    assert negative(Q(32),10**20)[1]<1300000
    # 2 / sqrt(2 pi), used for a two-sided Gaussian tail bound.
    assert Q(8,10)**2*2*PILO>4


def measured(root):
    file=root/"gaia_purewb_3D_valueadded_harpscorr_perspective.csv"
    assert hashlib.sha256(file.read_bytes()).hexdigest()==(
        "96858de349a841ccf0e3035455a443bb7c4ee815438e4ce408057ff23ac327dd")
    with file.open(encoding="utf8",newline="") as f:
        t=next(csv.DictReader(f))
    assert (t["source_id1"],t["source_id2"])==("2776055105362407680","2776054899203977728")
    def pair(pre,unit,post=""):
        return [Q(t[f"{pre}{j}{post}[{unit}]"]) for j in (1,2)]
    d1,d2=pair("d","pc")
    s1,s2=pair("d","pc","_err")
    d=(d1*s2*s2+d2*s1*s1)/(s1*s1+s2*s2)
    ra1,ra2=pair("RA","deg")
    dec1,dec2=pair("DEC","deg")
    # cos via alternating Taylor sums at the enclosed positive endpoints.
    al,ah=[(dec1+dec2)*pi/360 for pi in (PILO,PIHI)]
    assert 0<al<ah<1 and ra2>ra1 and dec2<dec1
    def cos_sum(x,n):
        return sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(n))
    xl=(ra2-ra1)*cos_sum(ah,8)
    xh=(ra2-ra1)*cos_sum(al,9)
    y=dec1-dec2
    rlo=radical(xl*xl+y*y)[0]
    rhi=radical(xh*xh+y*y)[1]
    assert xl/rhi>Q(8167,10000) and y/rhi>Q(5770,10000)
    assert xh/rlo<Q(8168,10000)
    sl,sh=rlo*d*3600,rhi*d*3600
    g=Q("6.6743e-11")*Q("1.9884e30")*sum(pair("M","Msun"))/Q("1.496e11")
    assert Q(CLO,100)**2<g/sh and g/sl<Q(CHI,100)**2
    west,north=[pair("mu","mas/yr",k) for k in ("ra","dec")]
    assert west[0]>west[1] and north[1]<north[0]
    diff=[abs(a-b) for a,b in [west,north]]
    se=[sum(x*x for x in pair("mu","mas/yr",k)) for k in ("ra_err","dec_err")]
    for pi in (PILO,PIHI):
        fact=d*pi/648000*Q("3.085677e13")/Q("3.15582e7")
        for i in range(2):
            assert YLO[i]<100*diff[i]*fact<YHI[i]
            assert ELO[i]**2<10000*se[i]*fact**2<EHI[i]**2
    va,vb=pair("RV","km/s")
    assert YLO[2]<100000*(vb-va)<YHI[2]
    serr=sum(x*x for x in pair("RV","km/s","_err"))+Q(".04")**2
    assert ELO[2]**2<10**10*serr<EHI[2]**2
    kl=1000*648000/(PIHI*sh)
    kh=1000*648000/(PILO*sl)
    assert DLO<kl*(d1-d2)<kh*(d1-d2)<DHI
    assert SLO**2<kl**2*(s1*s1+s2*s2)<kh**2*(s1*s1+s2*s2)<SHI**2
    # The velocity component perpendicular to the observed projected axis
    # is also perpendicular to either possible 3D radius direction.
    low=[x-8*e for x,e in zip(YLO,EHI)]
    high=[x+8*e for x,e in zip(YHI,EHI)]
    assert min(low)>0
    cross=(8167*low[1]+5770*low[0])/Q(10000)
    assert 25*cross**2>sum(x*x for x in high)
    assert Q(26,1000)*Q(1974,1000)/25>1-Q(999,1000)**2
    assert Q(999,1000)*Q(1001,1000)==1-Q(1,1000)**2
    return low,high


def compact(poly,den,up=False):
    div=upper if up else int.__floordiv__
    return {i:v for i,u in poly.items() if (v:=div(u,den))}


def normal(n):
    # Standard normal mass on intervals [k/n,(k+1)/n] inside +/-8.
    # Midpoint quadrature error <= sup|density''|/(24 n^3) <= 1/(60 n^3).
    c1=radical(1/(2*PIHI))[0]
    c2=radical(1/(2*PILO))[1]
    assert c2<Q(2,5)
    err=Q(W,60*n**3)
    terms=[]
    for k in range(8*n):
        a,b=negative(Q((2*k+1)**2,8*n*n))
        low=max(0,floor(a*c1/n-err))
        high=ceiling(b*c2/n+err)
        # Also intersect with the endpoint envelope.
        low=max(low,floor(negative(Q((k+1)**2,2*n*n))[0]*c1/n))
        high=min(high,ceiling(negative(Q(k*k,2*n*n))[1]*c2/n))
        assert 0<=low<=high
        terms.extend(((k,low,high),(-1-k,low,high)))
    assert sum(x[1] for x in terms)<W<=sum(x[2] for x in terms)+1
    return terms


def speed_bins(terms,n,kgrid):
    # Convolution over three independent errors, indexing each cell by
    # floor(kgrid * minimum squared speed), with a uniform width envelope.
    probs=[{0:1},{0:1}]
    spread=0
    for j in range(3):
        widths=[]
        axis=[defaultdict(int),defaultdict(int)]
        for k,pl,ph in terms:
            a=n*YLO[j]+k*(ELO[j] if k>=0 else EHI[j])
            b=n*YHI[j]+(k+1)*(EHI[j] if k+1>=0 else ELO[j])
            assert 0<a<=b
            left=(a*a*kgrid)//((n*CHI)**2)
            right=upper(b*b*kgrid,(n*CLO)**2)
            axis[0][left]+=pl
            axis[1][left]+=ph
            widths.append(right-left)
        spread+=max(widths)
        for end in range(2):
            out=defaultdict(int)
            for i,x in probs[end].items():
                for k,y in axis[end].items():
                    out[i+k]+=x*y
            probs[end]=out
    # Include S^(-3/2), adjusting each endpoint outward.
    lower={}
    higher={}
    for k,p in probs[0].items():
        assert k>0
        low=isqrt((W*W*kgrid**3)//(k+spread)**3)
        lower[k]=p*low//W**3
    for k,p in probs[1].items():
        high=1+isqrt((W*W*kgrid**3)//k**3)
        higher[k]=upper(p*high,W**3)
    # Move each weighted S bin through the independent log-mass intervals.
    lo=defaultdict(int)
    hi=defaultdict(int)
    for j,pl,ph in terms:
        ml=floor(W*exp10lo(Q(-21*(j+1),1000*n)))
        mh=ceiling(W*exp10hi(Q(-21*j,1000*n)))
        for k,y in lower.items():
            lo[k*ml//W]+=pl*y
        for k,y in higher.items():
            hi[upper((k+spread)*mh,W)]+=ph*y
    lo,hi=compact(lo,W),compact(hi,W,True)
    assert min(lo)*100>2*kgrid and max(hi)<4*kgrid
    return lo,hi,spread


def depth_bins(n,kgrid,positive=None):
    # Total depth weight by P cell. Each cell represents uniform Z on
    # an interval of width 1/n. The endpoint cells include the two poles.
    def depth(i):
        if abs(i)==n:
            return None
        a,b=radical(Q(n*n-i*i,n*n))
        v=[Q(i,n)/e for e in (a,b)]
        return 1000*min(v),1000*max(v)
    lo=defaultdict(int)
    hi=defaultdict(int)
    left=depth(-n)
    for i in range(-n,n):
        right=depth(i+1)
        small=min(abs(i),abs(i+1))
        big=max(abs(i),abs(i+1))
        ph=min(kgrid,isqrt((kgrid*kgrid*(n*n-small*small))//(n*n))+1)
        pl=isqrt((kgrid*kgrid*(n*n-big*big))//(n*n))
        if left is None or right is None:
            bottom,top=0,W
        else:
            a,b=left[0]-DHI,right[1]-DLO
            least=0 if a<=0<=b else min(abs(a),abs(b))
            greatest=max(abs(a),abs(b))
            bottom=negative((greatest/SLO)**2/2)[0]
            top=negative((Q(least)/SHI)**2/2)[1]
        assert 0<=bottom<=top<=W
        if positive is not None and i>=0:
            positive.append((bottom,top))
        lo[ph]+=bottom
        hi[pl]+=top
        left=right
    return compact(lo,2*n),compact(hi,2*n,True)


def ratio_distribution(q,p,h,up=False):
    # R/P is increasing in R, decreasing in P. Saturate at 200, where
    # even F=R/(100P) reaches the top of its support.
    out=defaultdict(int)
    for k,x in q.items():
        for j,y in p.items():
            pos=((k*h+j-1 if up else k*h)//j if j else 200*h)
            out[min(200*h,pos)]+=x*y
    return compact(out,W,up)


def beta_tables(n):
    # F itself lies in (0,2). Its density reaches its maximum at 1/2.
    # A lower integral counts only cells inside the guaranteed region for e.
    def density(i):
        h=isqrt((W*W*i*(2*n-i)**3)//n**4)
        return floor(2*h/PIHI),ceiling(2*(h+1)/PILO)
    assert n%2==0
    low=[0]
    high=[0]
    a=density(0)
    for j in range(2*n):
        b=density(j+1)
        ok=(1000*j>=26*n and 1000*(j+1)<=1974*n
            and (1000*(j+1)<=999*n or 1000*j>=1001*n))
        low.append(low[-1]+(min(a[0],b[0]) if ok else 0))
        high.append(high[-1]+max(a[1],b[1]))
        a=b
    assert Q(99,100)<Q(low[-1],n*W)<1<Q(high[-1],n*W)<Q(101,100)
    return [x//n for x in low],[min(W,upper(x,n)) for x in high]


def integrate(poly,cdf,h,n,t,up=False):
    # Integrate to F <= (R/P)*10^(-2t). Round both endpoints outward.
    factor=exp10hi(-2*t) if up else exp10lo(-2*t)
    a=n*factor.numerator
    b=h*factor.denominator
    total=0
    for i,x in poly.items():
        index=min(2*n,(i*a+b-1 if up else i*a)//b)
        total+=x*cdf[index]
    return upper(total,W) if up else total//W


def outside():
    # Standardized variables outside [-8,8] in any of four coordinates.
    # Gaussian Mills ratio and exp(-32) < 1.3e-14 from constants().
    prior=4*Q(8,10)*Q(13,10**15)/8
    # For |b|<1, Q in units of v_c^2 is at least P/1000.
    # Drop the cuts. The normalized F integral uses C=pi/(4 ln 10).
    # The Z-average of P^(-3/2) is <= integral_0^1 (1-z)^(-3/4) dz = 4.
    assert 3*PILO>4*LNHI and 32000**2>1000**3 and 3**2>2**3
    omitted=prior*2*3*32000*4*3
    assert omitted<Q(2,10**8)
    return ceiling(W*omitted)


def calculate(root,scale):
    constants()
    low,high=measured(root)
    assert 100*sum(x*x for x in low)*exp10lo(-Q(168,1000))>2*CHI**2
    assert sum(x*x for x in high)*exp10hi(Q(168,1000))<4*CLO**2
    m,k,n,h=32*scale,512*scale,2048*scale,512*scale
    beta_n=4096*scale
    qlo,qhi,spread=speed_bins(normal(m),m,k)
    plo,phi=depth_bins(n,k)
    a=ratio_distribution(qlo,plo,h)
    b=ratio_distribution(qhi,phi,h,True)
    f,g=beta_tables(beta_n)
    tail=outside()
    # At the lower Gamma limit, the upper F cut exceeds 2 everywhere
    # on the box. At the upper limit lose at most discard.
    discard=integrate(b,g,h,beta_n,Q(1),True)
    total_lo=sum(a.values())*f[-1]//W-discard
    total_hi=sum(b.values())+tail
    assert 0<total_lo<total_hi
    res=[]
    def bound(label,t,x,y):
        assert 0<=x<=y
        aa=x*10**8//total_hi
        bb=min(10**8,upper(y*10**8,total_lo))
        res.append([scale,label,t,aa,bb])
        return aa,bb
    # Event P <= .7, with a global loss at the high-Gamma end.
    skylo=sum(v for j,v in plo.items() if 10*j<=7*k)
    skyhi=sum(v for j,v in phi.items() if 10*j<=7*k)
    x=(sum(qlo.values())*skylo*f[-1])//(W*W)-discard
    y=upper(sum(qhi.values())*skyhi,W)+tail
    depth=bound("P_le","0.70",x,y)
    print(scale,"spread",spread,"box",total_lo,total_hi,"discard",discard,
          "outside",tail,"depth",depth,flush=True)
    for p in [70,75,80,85,88,90,91,92,93,94,95,96,98,99,100,101,102,105,110,115,120,150,200,250,300,310,314,317]:
        threshold=Q(p,1000)
        x=integrate(a,f,h,beta_n,threshold)-discard
        y=integrate(b,g,h,beta_n,threshold,True)+tail
        bounds=bound("Gamma_ge",f"{p/1000:.3f}",max(0,x),y)
        if p in (80,90,100,110,200,314):
            print(p,bounds)
    evidence=[scale,m,k,n,h,beta_n,spread,tail,discard,total_lo,total_hi]
    return res,evidence


def ordering(root,dest):
    # Short alternative upper bound. At fixed S,b the untrimmed retained
    # Beta probability is nondecreasing in P. Compare to its value at .7.
    constants()
    low,high=measured(root)
    assert 100*sum(x*x for x in low)*exp10lo(-Q(168,1000))>2*CHI**2
    assert sum(x*x for x in high)*exp10hi(Q(168,1000))<4*CLO**2
    n=32768
    plo,phi=depth_bins(n,n)
    a=sum(x for j,x in phi.items() if 10*j<=7*n)
    b=sum(plo.values())-a
    # Guaranteed fraction of the F integral without any Gamma cut.
    f,g=beta_tables(16384)
    loss=W-f[-1]
    keep=W-g[upper(4*16384,70)]
    assert keep>loss and b>0
    inside=Q(a*keep,a*keep+b*(keep-loss))
    # A crude lower bound on the denominator. On the 8-sigma box
    # S<4, prior mass >.99, and the good P side retains keep-loss.
    denominator=Q(99,100)*Q(1,8)*Q(b,W)*Q(keep-loss,W)
    result=inside+Q(outside(),W)/denominator
    print("monotone bound",float(result))
    assert result<Q(3,10)
    with (dest/"ordering.csv").open("w",encoding="utf8",newline="") as file:
        out=csv.writer(file,lineterminator="\n")
        out.writerow("scale A_high B_low beta_loss beta_keep bound_times_1e8".split())
        out.writerow([W,a,b,loss,keep,ceiling(result*10**8)])


def main(root,dest,maximum=2):
    tic=perf_counter()
    dest.mkdir(parents=True,exist_ok=True)
    out=[]
    ordering(root,dest)
    detail=[]
    for i in (1,2,4,8):
        if i>maximum:
            break
        q,w=calculate(root,i)
        out.extend(q)
        detail.append(w)
        print("elapsed",round(perf_counter()-tic,1),flush=True)
    for name,labels,data in [
        ("bounds","scale event threshold lower_times_1e8 upper_times_1e8",out),
        ("boxes","scale normal_grid speed_grid depth_grid ratio_grid F_grid spread "
                 "outside loss denominator_low denominator_high",detail)]:
        with (dest/(name+".csv")).open("w",encoding="utf8",newline="") as f:
            writer=csv.writer(f,lineterminator="\n")
            writer.writerow(labels.split())
            writer.writerows(data)


if __name__=="__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else 2)
