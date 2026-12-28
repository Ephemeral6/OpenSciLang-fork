"""Conditional tail lower bounds from an inward-rounded safe set for pair 22."""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import sys
from states import original,write
from lower import enclose
from bound import constants,PILO,PIHI,floor,radical,exp10hi,negative,outside,W


def projection(root):
    # All constants are treated as exact decimal inputs to the catalog model.
    t=original(root)[21]
    def pair(prefix,suffix):
        return [Q(t[prefix+str(k)+suffix]) for k in (1,2)]
    a,b=pair("d","[pc]")
    ea,eb=pair("d","_err[pc]")
    avg=(a*eb**2+b*ea**2)/(ea**2+eb**2)
    ra,rb=pair("RA","[deg]")
    la,lb=pair("DEC","[deg]")
    assert ra>rb and lb>la
    dec=abs(la+lb)/360
    assert dec*PIHI<1
    def cos(x,n):
        return sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(n))
    small=(ra-rb)*cos(dec*PIHI,8)
    large=(ra-rb)*cos(dec*PILO,9)
    north=lb-la
    span=radical(large**2+north**2)[1]
    short=radical(small**2+north**2)[0]
    assert Q(".632")<small/span<large/short<Q(".634")
    assert 0<north/short<Q(".775")
    assert (b-a)*648000/(avg*3600*span*PIHI)>30
    assert (b-a)**2<Q(9,16)*(ea**2+eb**2)
    assert Q(negative(Q(9,32))[0],W)>Q(".75")
    vx,vy=[],[]
    for label,vals in (("ra",vx),("dec",vy)):
        x,y=pair("mu",label+"[mas/yr]")
        assert x>y
        s=radical(sum(q*q for q in pair("mu",label+"_err[mas/yr]")))[1]
        c=avg*Q("3.085677e13")/(648000*Q("3.15582e7"))
        vals.extend(((x-y-8*s)*c*PILO,(x-y+8*s)*c*PIHI))
    # v_y is the negative of the second absolute component.
    assert 885<vx[0] and 0<vy[0]<vy[1]<252
    x,y=pair("RV","[km/s]")
    s=radical(sum(q*q for q in pair("RV","_err[km/s]"))+Q(".04")**2)[1]
    assert -561<(x-y-8*s)*1000<(x-y+8*s)*1000<80
    # H_y/P<0 requires ell<u_x v_z/v_x for the positive projection.
    assert Q(".634")*80/885<Q(".06")
    assert -Q(".40")/radical(1-Q(".40")**2)[1]<-Q(".634")*561/885
    # c>0 throughout the negative-depth segment with |Z|<=.96.
    assert Q(".632")*885-Q(".775")*252>Q(24,7)*80


def main(root,out):
    constants()
    projection(root)
    lo,hi,s2=enclose(root,22)
    assert Q(".0132")<lo<hi<Q(".0453") and s2>Q(".49")
    # P>=.28, and the common F lower endpoint covers the Gamma upper cut.
    left=Q(".0022")
    assert left*(2-left)*Q(".49")>1-Q(".999")**2
    assert 100*left*Q(".28")>Q(".0453")
    assert radical(1-Q(".96")**2)[0]==Q(".28")
    # The widest in-box relative denominator length is 1.06.
    # The smallest common factor in the numerator and denominator is 1/16.
    exterior=Q(outside(),W)
    assert exterior<Q(12,10**9)
    assert Q(".75")/(Q("1.06")+16*exterior/Q(".99"))>Q(".70")
    results=[]
    cells=[]
    for cut in (Q(0),Q(".02"),Q(".10")):
        total=0
        for j in range(40,96):
            z=Q(j,100)
            p=radical(1-z*z)[1]
            right=Q(".0132")/(p*exp10hi(2*cut))
            assert left<right<Q(".05")
            mass=Q(4,3)/PIHI*radical((2-right)**3)[0]*(radical(right**3)[0]-radical(left**3)[1])
            scaled=floor(W*mass)
            cells.append([float(cut),j,floor(right*W),scaled])
            total+=scaled
        answer=floor(Q(total,100*W)*Q(".70")*10**8)
        print("22 threshold",cut,"bound /1e8",answer)
        results.append([22,float(cut),answer])
    assert results[0][-1]>2521*50 and results[1][-1]>170*50 and results[2][-1]>0
    out.mkdir(parents=True,exist_ok=True)
    write(out/"certified.csv","pilot threshold probability_lower_times_1e8",results)
    write(out/"intervals.csv","threshold abs_Z_left_times_100 F_report_floor_times_1e12 "
          "beta_mass_lower_times_1e12",cells)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
