"""Certified linear-spin-wave depletion integrals for the square J1-J2 model.
Python 3.12 and python-flint 0.9.0. No asymptotic subtraction in quadrature.
"""
import csv
from pathlib import Path
import sys
from flint import arb, acb, ctx

LEVELS = [(160,5,65), (260,10,119), (420,20,211)]


def nterm(x,e):
    """Integrate out y=tan(ky/2) at fixed x=tan(kx/2)."""
    xx = x*x
    p,s = 1+e*xx, xx+e
    w = e*xx/s
    q = e*w/p
    y = acb.elliptic_rf(0,q,1)-(w-q)*acb.elliptic_rj(0,q,1,w)/3
    assert y.is_finite() and y.imag.contains(0) and y.real>0
    return (p/s).sqrt()*y.real


def cterm(x,e):
    """Integrate out kx at fixed x=tan(ky/2)."""
    t = e*x*x/(1+e)
    q = 4*t/(1+t)**2
    y = acb.elliptic_rf(0,q,1)
    assert y.is_finite() and y.imag.contains(0) and y.real>0
    return y.real


def integral(side,e,n,limit):
    assert side in ("N","C") and e>0 and e<=arb(1)
    f = nterm if side=="N" else cterm
    val = arb(0)
    step = arb(1)/n
    two = arb(2)
    # Use both +/- nodes. Only the logarithmic coordinate is reflected.
    for i in range(limit*n+1):
        x = (step*i).exp()
        weight = x/(1+x*x)
        parts = f(x,e)
        if i:
            parts += f(1/x,e)
        val += weight*parts
    val *= step
    a = arb(149)/100
    eta = 2/(a.cos()**2*((2*arb.pi()*a*n).exp()-1))
    # Each tail is bounded by a decreasing integral starting at limit.
    tail = 2*(limit+3+(two/e).log())*arb(-limit).exp()/e.sqrt()
    assert 0<eta<1
    scale = 2/arb.pi()**2
    disc = (eta*val+tail)/(1-eta)
    assert disc>0 and val>disc
    delta = (val+arb(0,disc.abs_upper()))*scale-arb(1)/2
    assert delta.is_finite()
    return delta, scale*tail/(1-eta), scale*eta*val/(1-eta), scale*val.rad()


def constants():
    p = arb.pi()
    F1 = (arb(1)/4).gamma()**4/(8*p)
    Fm1 = 2*(arb(3)/4).gamma()**4/p
    return (F1+Fm1)/p**2, (Fm1+F1/9)/p**2


def terms(side,e):
    """Terms through the second integral-power correction on the Neel side
    and through order lambda^4 on the collinear side."""
    p=arb.pi()
    L=(4/e).log()
    if side=="N":
        return [L*L/(2*p**2)-arb(1)/4,
                e*((L*L-L-1)/p**2+arb(1)/4),
                e**2*((3*L*L-7*L-2)/(4*p**2)+arb(3)/16)]
    t=(e/(1+e)).sqrt()
    Q=(4/t**2).log()
    c1,c3=constants()
    return [L/(2*p)-arb(1)/2, c1*t,
            ((1-t*t)*Q-L)/(2*p)-c3*t**3, t**4*(Q-1)/(8*p)]


def ball(x,digits=45):
    s=x.str(digits)
    assert arb(s).contains(x)
    return s


def bound(x):
    assert x>=0
    return x.abs_upper().str(7)


def save(folder,name,items):
    with (folder/(name+".csv")).open("w",newline="",encoding="utf8") as f:
        w=csv.DictWriter(f,fieldnames=items[0].keys(),lineterminator="\n")
        w.writeheader()
        w.writerows(items)


def keyrow(key,side,text):
    return dict(label=key,side=side,epsilon=text)


def sample(side,text,level):
    bits,n,T = LEVELS[level]
    ctx.prec = bits
    return integral(side,arb(text),n,T)


def near(folder):
    records,convergence = [], []
    for k in (*range(2,16),18,20):
        for side in ("N","C"):
            key=keyrow(str(k),side,"1e-"+str(k))
            vals=[]
            for level,(bits,n,T) in enumerate(LEVELS):
                d,tail,discr,rad=sample(side,key["epsilon"],level)
                assert all(d.overlaps(old) for old in vals)
                vals.append(d)
                convergence.append(dict(**key,bits=bits,n=n,T=T,
                                        delta=ball(d,83),tail=bound(tail),
                                        strip=bound(discr),raw_arith=bound(rad),
                                        total_radius=bound(d.rad())))
            e=arb(key["epsilon"])
            L=(4/e).log()
            ll=(1/e).log()
            seq=terms(side,e)
            assert d.rad()<arb("1e-75")
            residual=d-seq[0]
            rem=d-sum(seq)
            factor=e*ll**2 if side=="N" else e.sqrt()
            final_scale=e**3*L**2 if side=="N" else e**2*e.sqrt()
            wrong=abs(d-seq[0]+seq[1])
            assert residual>0 and rem>0 and wrong>abs(rem)
            if side=="N":
                assert (d-ll**2/(2*arb.pi()**2)) > 0
            records.append(dict(**key,delta=ball(d,57),
                                leading_formula=ball(seq[0]),residual=ball(residual),
                                first_ratio=ball(residual/factor),after_first=ball(residual-seq[1]),
                                after_all=ball(rem),scaled_remainder=ball(rem/final_scale),
                                reversed_sign_abs=ball(wrong)))
            print(side,k,rem.str(6),bound(d.rad()),flush=True)
        save(folder,"near",records)
        save(folder,"convergence",convergence)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertion checks")
    out=Path(sys.argv[1])
    out.mkdir(parents=True,exist_ok=True)
    near(out)
