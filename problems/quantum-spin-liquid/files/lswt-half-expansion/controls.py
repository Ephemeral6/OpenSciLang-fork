"""Spin-1/2 controls, directly from the integrals, independent of asymptotic fits."""
from pathlib import Path
import sys
from flint import arb, ctx
from quadrature import ball,bound,save,LEVELS,integral,constants

GRID = {
    "N":["0","0.05","0.10","0.15","0.20","0.25","0.30","0.35",
         "0.3779232136","0.3779232138","0.40","0.45","0.49","0.499"],
    "C":["0.501","0.51","0.5127051441","0.5127051443","0.52","0.60","0.75","1.0"]}


def run(folder):
    items=[]
    for side,grid in GRID.items():
        for g in grid:
            values=[]
            for bits,n,T in LEVELS[:2]:
                ctx.prec=bits
                e=abs(arb("0.5")-arb(g))
                d,tail,strip,arith=integral(side,e,n,T)
                values.append(arb("0.5")-d)
            m=values[-1]
            assert m.rad()<arb("1e-34") and m.overlaps(values[0])
            if g=="0":
                known=1-(arb(1)/4).gamma()**4/(8*arb.pi()**3)
                assert m.contains(known)
            if g in ("0.3779232136","0.5127051443"):
                assert m>0
            if g in ("0.3779232138","0.5127051441"):
                assert m<0
            print(side,g,m.str(14),flush=True)
            items.append(dict(side=side,g=g,coarse=ball(values[0]),refined=ball(m),
                              refined_radius=bound(m.rad()),sign=int(m>0)-int(m<0)))
        save(folder,"magnetization",items)
    # Constants by independent forms from beta functions and gamma values.
    F=lambda s: ((arb(s)/4).gamma()*(arb(1)/2-arb(s)/4).gamma())**2/(8*arb.pi())
    c1,c3=constants()
    assert (F(1)/9).overlaps(F(-3))
    assert c1.overlaps((F(1)+F(-1))/arb.pi()**2)
    assert c3.overlaps((F(-1)+F(-3))/arb.pi()**2)
    save(folder,"coefficients",[dict(name="C1",value=ball(c1)),dict(name="C3",value=ball(c3))])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    dest=Path(sys.argv[1])
    dest.mkdir(exist_ok=True,parents=True)
    run(dest)
