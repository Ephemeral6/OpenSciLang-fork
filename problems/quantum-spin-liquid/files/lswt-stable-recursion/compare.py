"""Compare exact columns, propagated seeds, and cancellation at the endpoint."""
import math
from fractions import Fraction as Q
from pathlib import Path
import sys
from forward import coefficients
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"lswt-exact-recurrence"))
from recurrence import series,save

ORDERS=(2,8,16,32,48,64,96,128,160,256,512,1024,2048)


def constant_bounds():
    def atan(p):
        a=sum(Q((-1)**k,(2*k+1)*p**(2*k+1)) for k in range(64))
        return a,a+Q(1,129*p**129)
    a,b=atan(5)
    u,v=atan(239)
    pi=(16*a-4*v,16*b-4*u)
    log=sum(Q(6,(2*k+1)*3**(2*k+1)) for k in range(80))
    return pi,(log,log+Q(6*9,8*161*3**161))


def comparison(q):
    return format(float(q),".12e")


def mixed(n,lag,ref,row,bounds):
    (pl,ph),(ll,lh)=bounds
    a,b,c,d=ref
    assert a>0 and b<0 and d>0
    lo=a*ll*ll+b*lh+c+d*pl*pl
    hi=a*lh*lh+b*ll+c+d*ph*ph
    assert hi>=lo>0
    def evaluate(t):
        A,B,C,D=t
        L=math.log(8)
        approx=Q(A*L*L+B*L+C+D*math.pi*math.pi)
        x=abs(approx/lo-1)
        y=abs(approx/hi-1)
        assert not lo<=approx<=hi
        assert comparison(min(x,y))==comparison(max(x,y))
        return comparison(x)
    return dict(n=n,lag=lag,calculated=evaluate(row),
                individually_rounded=evaluate(tuple(map(float,ref))))


def test(out):
    assert sys.float_info.radix==2 and sys.float_info.mant_dig==53
    data=series(2048)
    exact=[tuple(v/(1<<n) for v in y) for n,y in enumerate(data)]
    constants=constant_bounds()
    sizes=[]
    stress=[]
    cases=[]
    for lag in (5,4,3):
        stop=160 if lag==5 else 2048
        got=list(coefficients(stop,lag))
        same=list(coefficients(128,lag,one=Q(1)))
        assert same==exact[:129]
        impulse=list(coefficients(stop,lag,one=Q(1),impulse=True))
        maxima=[(Q(0),0)]*4
        for n in range(1,stop+1):
            errors=[abs(Q(x)/y-1) for x,y in zip(got[n],exact[n])]
            for i,e in enumerate(errors):
                maxima[i]=max(maxima[i],(e,n))
            if n in ORDERS:
                size=abs(impulse[n][2]/exact[n][2])
                cases.append(dict(lag=lag,n=n,
                                  **{"relative_"+t:comparison(e) for t,e in zip("ABCD",errors)},
                                  unit_C2_relative=comparison(size)))
                stress.append(mixed(n,lag,exact[n],got[n],constants))
        for col,(peak,i) in zip("ABCD",maxima):
            sizes.append(dict(lag=lag,last=stop,column=col,n=i,peak=comparison(peak)))
        print("lag",lag,"max",[(comparison(a),n) for a,n in maxima],"last",cases[-1],stress[-1])
    save(out,"worst",sizes)
    save(out,"comparison",cases)
    save(out,"cancellation",stress)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    test(Path(sys.argv[1]))
