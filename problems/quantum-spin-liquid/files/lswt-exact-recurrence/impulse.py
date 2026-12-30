"""A single perturbation of C_2 followed exclusively by exact rational steps."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from pathlib import Path
import sys
from recurrence import P,series,triple,save


def impulse(stop):
    out=[F(0),F(0),F(1)]
    for n in range(3,stop+1):
        d=-sum(triple(P[j],n-j)[0]*out[n-j] for j in range(1,min(n,5)+1))
        out.append(d/(n**3*(n-1)))
    return out


def rounded(n,X):
    # No transcendental or floating arithmetic in the recurrence.
    a=1-D(3).sqrt()/2
    return a**n*n**5*D(X.numerator)/D(X.denominator)


def main(out):
    errors=impulse(2048)
    base=series(160)
    bad=series(160,error=F(1,2**52))
    for n in range(161):
        assert bad[n][2]-base[n][2]==errors[n]/2**52
    data=[]
    with localcontext() as ctx:
        for n in (8,16,32,64,128,256,512,1024,2048):
            ctx.prec=44
            x=rounded(n,errors[n])
            ctx.prec=88
            y=rounded(n,errors[n])
            assert format(x,".22g")==format(y,".22g")
            data.append(dict(n=n,normalized=format(y,".22g"),
                             excess=format(y-D(1)/9,".16e")))
    save(out,"impulse",data)
    print(len(errors)-1,"orders",data[-1])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main(Path(sys.argv[1]))
