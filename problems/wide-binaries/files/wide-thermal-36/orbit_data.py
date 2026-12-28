"""Observations for the public general-orbit model, reconstructed from the table."""
from dataclasses import dataclass
from pathlib import Path
from math import hypot,sqrt,cos,pi
import numpy as np
import sys

HERE=Path(__file__).resolve().parent
MEMBERS=HERE.parent/"wide-36-members"
sys.path.insert(0,str(MEMBERS))
from member_data import ARCH,OTHER,ordered,catalog,rows,write

# SI per solar mass and per au, and mas/yr at 1 pc to m/s as used by the model.
AU=1.496e11
GM=6.6743e-11*1.9884e30
ARC=648000/pi
SCALE=3.085677e13/(3.15582e7*ARC)
LN=2*np.log(10.)
MASS=.021
E_LOW=.001
E_HIGH=.999


@dataclass
class Binary:
    i:int
    sky:np.ndarray       # direction from A to B, west and north
    s:float              # au
    vc:float             # m/s
    d:float              # pc
    y:np.ndarray         # west, north and toward observer (m/s)
    sigma:np.ndarray     # component errors (m/s)
    ell:float            # measured depth divided by s
    width:float          # depth error divided by s
    mass:float           # sum in solar masses


def system(i,row):
    def fields(s):
        return [float(row[k]) for k in s.split()]
    da,ea,db,eb=fields("d_A[pc] d_A_err[pc] d_B[pc] d_B_err[pc]")
    d=(da*eb**2+db*ea**2)/(ea**2+eb**2)
    ra,ba,rb,bb=np.deg2rad(fields("RA_A[deg] DEC_A[deg] RA_B[deg] DEC_B[deg]"))
    dx=-(rb-ra)*cos((ba+bb)/2)
    dy=bb-ba
    angle=hypot(dx,dy)
    s=angle*d*ARC
    m=sum(fields("M_A[Msun] M_B[Msun]"))
    vc=sqrt(GM*m/(AU*s))
    ax,sx,ay,sy=fields("pmra_A[mas/yr] pmra_A_err[mas/yr] pmdec_A[mas/yr] pmdec_A_err[mas/yr]")
    bx,tx,by,ty=fields("pmra_B[mas/yr] pmra_B_err[mas/yr] pmdec_B[mas/yr] mudec_B_err[mas/yr]")
    va,vb,se=fields("RV_A[km/s] RV_B[km/s] vr_err[km/s]")
    y=np.array([(ax-bx)*d*SCALE,(by-ay)*d*SCALE,(va-vb)*1000])
    sig=np.array([hypot(sx,tx)*d*SCALE,hypot(sy,ty)*d*SCALE,se*1000])
    assert min(*sig,m,ea,eb,s,vc)>0
    assert abs(float(row["vr[km/s]"])*1000-y[2])<1e-6
    return Binary(i,np.array([dx,dy])/angle,s,vc,d,y,sig,
                  (da-db)*ARC/s,hypot(ea,eb)*ARC/s,m)


def inputs(root,name=ARCH):
    table=catalog(root,name)
    flags=ordered(MEMBERS/"membership.csv",table)
    data=[system(i,r) for i,r in enumerate(table.values(),1)]
    groups={k:tuple(i for i,f in flags.items() if int(f[k])) for k in ("v5","st","v2")}
    groups["common"]=tuple(sorted(set(groups["v5"])&set(groups["st"])))
    assert list(map(len,groups.values()))==[36,36,36,32]
    for k,t in list(groups.items()):
        assert {3,59}<=set(t)
        groups[k+"_34" if len(t)==36 else k+"_30"]=tuple(i for i in t if i not in (3,59))
    return data,groups


def compare(root):
    for name in (ARCH,OTHER):
        table=catalog(root,name)
        systems,groups=inputs(root,name)
        for t in ("s","vc","d","ell","width"):
            x=[getattr(a,t) for a in systems]
            print(t,min(x),max(x))
        print("depth pulls",sorted([(abs(t.ell/t.width),t.i) for t in systems],reverse=True)[:8])
        print("smallest depth errors",sorted([(t.width,t.i) for t in systems])[:6])
        print("smallest S/N",sorted([(np.linalg.norm(t.y/t.sigma),t.i) for t in systems])[:6])
        for attr,fn in [("s[kau]",lambda r:r.s/1000),("vp[km/s]",lambda r:np.linalg.norm(r.y[:2])/1000),
                        ("vc[km/s]",lambda r:r.vc/1000)]:
            print(attr,sorted([(abs(float(q[attr])-fn(t)),t.i) for q,t in
                               zip(table.values(),systems)],reverse=True)[:4])


if __name__=="__main__":
    compare(Path(sys.argv[1]))
