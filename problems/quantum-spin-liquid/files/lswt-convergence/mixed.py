"""Independent enclosure of B+2LA on a mixed real/complex contour."""
import csv
from fractions import Fraction as F
from pathlib import Path
import sys
from flint import arb as R, acb as C, ctx

CASES=[(1,8),(1,5),(1,4),(3,8),(49,100),(1,2)]


def ball(x):
    return R(x.numerator)/x.denominator


def show(y,digits=48):
    return y.str(digits,radius=True)


def contour(z,N):
    # Full product grid via conjugate and cosine symmetry on real z.
    assert not N%2
    pi=R.pi()
    a=z/(1-z)
    nodes=[]
    for j in range(N//2+1):
        phi=pi*(2*j)/N
        nodes.append((1 if j==0 or j==N//2 else 2,C(phi.cos(),phi.sin())))
    c=[(w,(1+x.real)/2) for w,x in nodes]
    const=sum(w*((u+a*(1-u))/(1-u+a*u)).sqrt() for w,u in c)/N
    total=R(0)
    for weight,w in nodes:
        t=a*w/2
        kernel=t/((z+(1-z)*t)*(1-t).sqrt())
        upper=1-z*z+z*z/t
        lower=z*(1-t)
        inside=C(0)
        for v,u in c:
            p=upper*u+z*(1-u)
            q=1-u+lower*u
            assert p.real>0 and q.real>0
            inside+=v*p.sqrt()/q.sqrt()
        total+=weight*(kernel*inside).real
    # Uniform |2H+H0| <= 100 in each closed annulus with ratio 6/5.
    err=400*pi/((R(6)/5)**N-1)
    val=2*total/(N*N)
    answer=pi*(val+const)+R(0,err.upper())
    wrong=pi*(val-const)+R(0,err.upper())
    assert not wrong.overlaps(answer)
    return answer,wrong,err


def polynomial(z,path):
    L=(4/z).log()
    with (path/"coefficients.csv").open(encoding="utf8") as f:
        rows=list(csv.DictReader(f))
    assert [int(d["power"]) for d in rows]==list(range(65))
    val=R(0)
    for d in reversed(rows):
        val=val*z+ball(F(d["L"]))+2*L*ball(F(d["L_squared"]))
    return val


def cauchy(z):
    rho=R(47)/100
    a=rho/(1-rho)
    q=rho**2/(1-rho**2)
    size=512**2/((1-a)**3*(1-3*q))
    return 16*size*(1+(4/z).log())*(z/rho)**65/(1-z/rho)


def main(prior,out):
    data=[]
    for p,q in CASES:
        last=None
        for bits,N in ((160,256),(256,512)):
            ctx.prec=bits
            z=R(p)/q
            val,wrong,error=contour(z,N)
            partial=polynomial(z,prior)
            if last is not None:
                assert last.overlaps(val)
            last=val
            check="none"
            reference=""
            if 4*p<=q:
                err=cauchy(z)
                ref=partial+R(0,err.upper())
                check="cauchy"
            elif 2*p==q:
                ref=(R(1)/4).gamma()**4/(4*R.pi()**2)
                check="gamma"
            if check!="none":
                assert ref.overlaps(val)
                assert not ref.overlaps(wrong)
                reference=show(ref)
            data.append(dict(e=f"{p}/{q}",bits=bits,n=N,combination=show(val),
                             contour_error=show(error,10),opposite_residue=show(wrong,22),
                             independent=check,reference=reference,partial64=show(partial),
                             difference=show(val-partial,18)))
        print(p,q,data[-1]["combination"],data[-1]["difference"],flush=True)
    out.mkdir(exist_ok=True,parents=True)
    with (out/"mixed.csv").open("w",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(data)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main(*map(Path,sys.argv[1:3]))
