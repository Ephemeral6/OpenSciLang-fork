"""A bound on positive acute inclination with the principal arctangent.
Uses the sign of the orbital normal and integrates the necessary depth tail.
"""
from pathlib import Path
from math import isqrt
import sys
import csv
from bound import (W,CLO,CHI,YLO,YHI,ELO,EHI,normal,depth_bins,beta_tables,
                   upper,calculate)


def boxes(n,j):
    out=[]
    for k,pl,ph in normal(n):
        a=n*YLO[j]+k*(ELO[j] if k>=0 else EHI[j])
        b=n*YHI[j]+(k+1)*(EHI[j] if k+1>=0 else ELO[j])
        assert 0<a<=b
        out.append((a,b,pl,ph))
    return out


def sumtail(m):
    raw=[]
    depth_bins(m,m,raw)
    assert len(raw)==m
    low=[0]*(m+1)
    high=[0]*(m+1)
    for j in range(m-1,-1,-1):
        low[j]=low[j+1]+raw[j][0]
        high[j]=high[j+1]+raw[j][1]
    return [v//(2*m) for v in low],[upper(v,2*m) for v in high]


def sector(n,m,tails,den):
    # All three speed components have fixed sign inside the eight-SD box.
    # h_z>0 requires the positive projected sign. Then h_y>0 iff
    # Z/P > abs(u_x)*abs(v_z)/v_x. The probability of this sign is 1/2
    # in the untrimmed proposal, before the orbital cuts.
    ranges=[boxes(n,j) for j in range(3)]
    a,b=tails
    numlo,numhi=0,0
    constlo=W*W*(n*CLO)**6
    consthi=W*W*(n*CHI)**6
    for x,X,px,PX in ranges[0]:
        for z,Z,pz,PZ in ranges[2]:
            lo,hi=8167*z,8168*Z
            left=isqrt((m*lo)**2//(lo*lo+(10000*X)**2))
            right=1+isqrt((m*hi)**2//(hi*hi+(10000*x)**2))
            assert 0<=left<=right<=m
            v0=x*x+z*z
            v1=X*X+Z*Z
            wlow=whigh=0
            for y,Y,py,PY in ranges[1]:
                wlow+=py*isqrt(constlo//(v1+Y*Y)**3)
                whigh+=PY*(1+isqrt(consthi//(v0+y*y)**3))
            numlo+=px*pz*wlow*a[right]
            numhi+=PX*PZ*whigh*b[left]
    # Three normal bin weights, one inverse speed cube and one depth
    # probability all carry scale W. Use the coarsest safe lost-mass bound.
    lost,cutoff,lower,higher=den[-4:]
    f,_=beta_tables(4096)
    # Mass is independent. Its omitted normal tail is <1/W.
    u=max(0,numlo*f[-1]*(W-1)//(2*W**6)-cutoff)
    v=upper(numhi,2*W**4)+lost
    return [n,m,u,v,lower,higher,10**8*u//higher,upper(10**8*v,lower)]


def main(root,dest):
    dest.mkdir(parents=True,exist_ok=True)
    _,den=calculate(root,1)
    out=[]
    m=8192
    tails=sumtail(m)
    for n in (2,4,8):
        row=sector(n,m,tails,den)
        out.append(row)
        print("sector",row,flush=True)
    assert out[-1][-1]<6000000
    with (dest/"sector.csv").open("w",encoding="utf8",newline="") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow("normal_grid depth_grid numerator_lo numerator_hi denominator_lo denominator_hi "
                        "lower_times_1e8 upper_times_1e8".split())
        writer.writerows(out)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
