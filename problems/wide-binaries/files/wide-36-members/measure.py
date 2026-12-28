"""Compare fixed memberships at common inputs. Only derived numbers are saved."""
from pathlib import Path
from math import sqrt,hypot
from itertools import combinations
from fractions import Fraction
import sys
import numpy as np

from member_data import ARCH,OTHER,catalog,ordered,write

# (km/s)^2 kau per nominal solar mass, exact adopted IAU conversions
K=Fraction(132712440000000000000,149597870700*1000*10**6)
SETS="all75 st v2 v5 common32 union40 st_only v5_only st_no3_59 v2_no3_59 v5_no3_59 common_no3_59".split()


def groups(flags):
    base=set(flags)
    assert base==set(range(1,76))
    st,v2,v5=[{i for i in base if int(flags[i][tag])} for tag in ("st","v2","v5")]
    common=st&v5
    assert len(common)==32 and common<=v2 and v2<=st|v5
    keep=base-{3,59}
    assert not ({3,59}-common)
    values=[base,st,v2,v5,common,st|v5,st-v5,v5-st,st&keep,v2&keep,v5&keep,common&keep]
    return {tag:tuple(sorted(g)) for tag,g in zip(SETS,values)}


def ratio2(p,r,s,m):
    assert s>0 and m>0
    return (p*p+r*r)*s/(2*K*m)


def controls():
    # Choose s so v_esc=5 in the chosen units.
    s=2*K*7/25
    assert ratio2(3,-4,s,7)==ratio2(4,3,s,7)==1
    assert ratio2(0,0,s,7)==0 and ratio2(3,-4,s,14)==Fraction(1,2)
    assert ratio2(3,-5,s,7)>1 and ratio2(0,4,s,7)<1
    assert ratio2(3,-4,3*s,21)==1


def score(row):
    p,ep,r,er,v,ev,c,s,a,b=[Fraction(row[k]) for k in
        ("vp[km/s]","vp_err[km/s]","vr[km/s]","vr_err[km/s]","v[km/s]",
         "v_err[km/s]","vc[km/s]","s[kau]","M_A[Msun]","M_B[Msun]")]
    m=a+b
    assert min(ep,er,ev,c,s,a,b)>0
    q=ratio2(p,r,s,m)
    # Worst corners if p, r, s and both masses are rounded to nearest .001.
    h=Fraction(1,2000)
    lo=ratio2(max(0,p-h),max(0,abs(r)-h),s-h,m+2*h)
    hi=ratio2(p+h,abs(r)+h,s+h,m-2*h)
    assert lo<=q<=hi
    vc=sqrt(K*m/s)
    norm=hypot(p,r)
    alt=(v/c)**2/2
    u=ratio2(p,0,s,m)
    z=ratio2(0,r,s,m)
    assert u+z==q
    return {"x":q,"p2":u,"r2":z,"eta":sqrt(q),"transverse":sqrt(2*u),
            "lo":lo,"hi":hi,"alt":alt,"dv":abs(norm-float(v)),"dc":abs(vc-float(c)),
            "data":list(map(float,[p,ep,r,er,v,ev,s/(2*K*m)]))}


def subset(cells,ids):
    n=len(ids)
    q=[cells[i] for i in ids]
    avg=lambda k:sum(t[k] for t in q)/n
    cnt=lambda k,b:sum(int(t[k]>b) for t in q)
    return [n,cnt("x",1),cnt("lo",1),cnt("hi",1),
            float(np.median([t["eta"] for t in q])),float(avg("x")),float(avg("lo")),
            float(avg("hi")),float(avg("p2")),float(avg("r2")),cnt("alt",1),float(avg("alt")),
            cnt("transverse",1.2),cnt("transverse",1.4),max(t["transverse"] for t in q)]


def split(cells,common,exclusive,aa,bb):
    # Exact rational comparisons for all mean-square ranks.
    rows=[]
    for add in combinations(exclusive,4):
        a=tuple(sorted((*common,*add)))
        b=tuple(sorted((*common,*(set(exclusive)-set(add)))))
        label="st-v5" if a==aa else ("v5-st" if a==bb else "other")
        x,y=subset(cells,a),subset(cells,b)
        d=sum(cells[i]["x"]*(1 if i in add else -1) for i in exclusive)/len(a)
        assert abs(x[5]-y[5]-float(d))<1e-13
        rows.append((label," ".join(map(str,add)),x[1]-y[1],x[4]-y[4],d))
    assert len(rows)==70
    val=next(t[-1] for t in rows if t[0]=="st-v5")
    print("conditional",float(val),sum(t[-1]>=val for t in rows),
          sum(abs(t[-1])>=abs(val) for t in rows),"of",len(rows))
    return [[*t[:-1],float(t[-1]),sum(u[-1]>=t[-1] for u in rows)] for t in rows]


def compute(root,dest):
    controls()
    summary=[]
    scores=[]
    swaps=[]
    for tag,name in [("corrected",ARCH),("other",OTHER)]:
        table=catalog(root,name)
        g=groups(ordered(dest/"membership.csv",table))
        cells={i:score(r) for i,r in enumerate(table.values(),1)}
        print(tag,"max speed and vc checks (km/s)",max(t["dv"] for t in cells.values()),
              max(t["dc"] for t in cells.values()))
        for i,t in cells.items():
            scores.append([tag,i,*[float(t[k]) for k in
                           ("eta","x","p2","r2","lo","hi","alt","transverse","dv","dc")]])
        for group,ids in g.items():
            vals=subset(cells,ids)
            summary.append([tag,group,*vals])
            if tag=="corrected" or group in ("st","v2","v5"):
                print(group,*(round(x,5) for x in vals))
        both=g["common32"]
        rare=tuple(sorted(g["st_only"]+g["v5_only"]))
        for r in split(cells,both,rare,g["st"],g["v5"]):
            swaps.append([tag,*r])
        for i in rare:
            print(i,round(cells[i]["eta"],5),round(cells[i]["transverse"],5))
    write(dest/"groups.csv","input group n above above_lo above_hi median_eta mean_q mean_lo mean_hi "
          "mean_q_sky mean_q_radial above_alt mean_alt sky_gt_1p2 sky_gt_1p4 sky_max",summary)
    write(dest/"scores.csv","input id eta q q_sky q_radial q_lo q_hi q_alt vp_over_vc abs_dv abs_dvc",scores)
    write(dest/"splits.csv","input split included_extra_ids delta_count delta_median delta_mean_q "
          "n_at_least_this_mean_difference",swaps)


if __name__=="__main__":
    compute(*map(Path,sys.argv[1:]))
