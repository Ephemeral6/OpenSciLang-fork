"""A deterministic lower bound for two high-acceleration posterior tails.
All tests and probability bounds before decimal reporting use rational arithmetic.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import factorial
import sys

from pilot32 import write
from harps import original
from bound import constants,PILO,PIHI,radical,exp10hi,exp10lo,floor,outside,W


def enclose(root,index):
    # The pilot catalog loader checks the exact SHA-256 and ordered identifiers.
    t=original(root)[index-1]
    def pair(s,u,suffix=""):
        return [Q(t[f"{s}{k}{suffix}[{u}]"]) for k in (1,2)]
    d1,d2=pair("d","pc")
    a,b=pair("d","pc","_err")
    dm=(d1*b**2+d2*a**2)/(a*a+b*b)
    x1,x2=pair("RA","deg")
    y1,y2=pair("DEC","deg")
    assert x2<x1 and y2!=y1
    low,high=[abs(y1+y2)*p/360 for p in (PILO,PIHI)]
    assert 0<low<high<1
    def cosine(x,n):
        return sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(n))
    xl=(x1-x2)*cosine(high,8)
    xh=(x1-x2)*cosine(low,9)
    y=abs(y2-y1)
    short=radical(xl*xl+y*y)[0]
    long=radical(xh*xh+y*y)[1]
    near,far=short*3600*dm,long*3600*dm
    G=Q("6.6743e-11")*Q("1.9884e30")*sum(pair("M","Msun"))/Q("1.496e11")
    assert (d1-d2)**2<a*a+b*b
    assert (a*a+b*b)*(648000/(PIHI*far))**2>40**2
    # In the two selected rows the contributions to u_x v_y - u_y v_x
    # have the same sign, and keep their signs in the eight-SD box.
    mx,my=[pair("mu","mas/yr",k) for k in ("ra","dec")]
    assert mx[0]>mx[1] and (my[1]-my[0])*(y2-y1)<0
    lower=[]
    higher=[]
    for (i,j),name in [(mx,"ra_err"),(my,"dec_err")]:
        v=abs(i-j)
        s=radical(sum(q*q for q in pair("mu","mas/yr",name)))[1]
        def speed(p):
            return dm*p*Q("3.085677e13")/(648000*Q("3.15582e7"))
        assert v>8*s
        lower.append((v-8*s)*speed(PILO))
        higher.append((v+8*s)*speed(PIHI))
    ra,rb=pair("RV","km/s")
    rv=abs(ra-rb)
    err=radical(sum(q*q for q in pair("RV","km/s","_err"))+Q(".04")**2)[1]
    lower.append(1000*max(0,rv-8*err))
    higher.append(1000*(rv+8*err))
    vmin=sum(q*q for q in lower)
    vmax=sum(q*q for q in higher)
    cross=(xl*lower[1]+y*lower[0])/long
    lo=vmin*near/G
    hi=vmax*far/G
    assert 0<lo<hi<1
    assert cross**2>Q(49,100)*vmax
    return lo*exp10lo(-Q(".168")),hi*exp10hi(Q(".168")),cross**2/vmax


def main(root,out):
    constants()
    # Omega, the speed and mass box, has prior mass >.99. Inside, S<1
    # and L(0)>exp(-1/2)>.60. The maximum omitted scaled contribution
    # is small even before using the actual depth likelihood.
    assert Q(outside(),W)<Q(12,10**9)
    assert radical(Q(15))[0]/4*(1-Q(15,3200))/(1+Q(12,10**9)/Q(".594"))>Q(".95")
    res=[]
    for i,fleft,h0,h1 in [(17,".046",".300",".188"),(22,".0022",".0131",".0082")]:
        lo,hi,sin2=enclose(root,i)
        if i==17:
            lr,ur=Q(".301"),Q("1.122")
        else:
            lr,ur=Q(".0132"),Q(".0453")
        assert lr<lo<hi<ur
        f=Q(fleft)
        # F intervals must satisfy all eccentricity and gravity cuts.
        assert f*(2-f)*Q(".49")>1-Q(".999")**2
        assert ur<Q(100,4)*f
        for threshold,right in [(Q(0),Q(h0)),(Q(".1"),Q(h1))]:
            assert f<right<Q(".999")
            assert lr>right*exp10hi(2*threshold)
            # Integrate sqrt(F) exactly, lower bound the (2-F)^1.5 factor.
            q=4/(3*PIHI)*radical((2-right)**3)[0]*(radical(right**3)[0]-radical(f**3)[1])
            prob=floor(10**8*Q(".95")*q)
            print(i,float(threshold),float(lo),float(hi),float(sin2),prob)
            res.append([i,float(threshold),float(lr),float(ur),float(f),float(right),prob])
    out.mkdir(parents=True,exist_ok=True)
    write(out/"bounds.csv","pilot Gamma_threshold R_lower R_upper F_lower F_upper "
          "probability_lower_times_1e8",res)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
