"""Outward dyadic intervals. No floating point or special-function library."""
from math import isqrt
from fractions import Fraction as F
from pathlib import Path
import sys
import csv


def up(a,b):
    assert b>0
    return -((-a)//b)


class Box:
    def __init__(self,a,b):
        assert isinstance(a,int) and isinstance(b,int) and a<=b
        self.a=a
        self.b=b

    def __add__(self,other):
        v=exact(other)
        return Box(self.a+v.a,self.b+v.b)

    __radd__=__add__

    def __neg__(self):
        return Box(-self.b,-self.a)

    def __sub__(self,other):
        return self+(-other)

    def __rsub__(self,other):
        return (-self)+other

    def __mul__(self,other):
        v=exact(other)
        p=(self.a*v.a,self.b*v.b,self.a*v.b,self.b*v.a)
        return Box(min(p)//unit,up(max(p),unit))

    __rmul__=__mul__

    def __truediv__(self,other):
        v=exact(other)
        assert v.a>0
        return self*Box(unit*unit//v.b,up(unit*unit,v.a))

    def __rtruediv__(self,other):
        return exact(other)/self

    def sqrt(self):
        assert self.a>=0
        return Box(isqrt(self.a*unit),isqrt(self.b*unit)+1)

    def overlap(self,v):
        return self.a<=v.b and v.a<=self.b

    def hull(self,v):
        return Box(min(self.a,v.a),max(self.b,v.b))

    def width(self):
        return F(self.b-self.a,unit)

    def endpoints(self,places=72):
        scale=10**places
        a=self.a*scale//unit
        b=up(self.b*scale,unit)
        return str(a)+"e-"+str(places),str(b)+"e-"+str(places)


def exact(x):
    if isinstance(x,Box):
        return x
    assert isinstance(x,(int,F))
    u=x.numerator*unit
    return Box(u//x.denominator,up(u,x.denominator))


def atan_reciprocal(p,steps):
    a=F(0)
    for j in range(steps):
        a+=F((-1)**j,(2*j+1)*p**(2*j+1))
    b=a+F((-1)**steps,(2*steps+1)*p**(2*steps+1))
    return exact(a).hull(exact(b))


def exp_minus(t,steps):
    assert 0<t.a<=t.b<64*unit
    x=-t/64
    term=total=exact(1)
    for j in range(1,steps+1):
        term=term*x/j
        total=total+term
    val=total.hull(total+term*x/(steps+1))
    for _ in range(6):
        val=val*val
    return val


def log1p(v,steps):
    assert 0<v.a<=v.b<unit//2
    new=exact(0)
    term=v
    for j in range(1,steps+1):
        new=new+term/j
        term=-term*v
    return new.hull(new+term/(steps+1))


def load(folder,filename):
    with (folder/(filename+".csv")).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def write(folder,key,rows):
    folder.mkdir(exist_ok=True,parents=True)
    with (folder/(key+".csv")).open("w",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def displayed(text):
    mid,err=map(F,text.strip("[]").split(" +/- "))
    return exact(mid-err).hull(exact(mid+err))


def upper(v,n=15):
    # Round upward on a decimal grid. v is positive.
    assert v>0
    p=n+len(str(v.denominator))-len(str(v.numerator))-1
    assert p>=0
    return f"{up(v.numerator*10**p,v.denominator)}e-{p}"

def run(source,prec):
    global unit
    unit=2**prec
    terms=prec//4
    pi=16*atan_reciprocal(5,terms)-4*atan_reciprocal(239,terms)
    pp=pi*pi
    R=F(47,100)
    alpha=R/(1-R)
    Q=R*R/(1-R*R)
    radius2=512**2/((1-alpha)**3*(1-3*Q))
    cf=load(source,"coefficients")
    assert [int(r["power"]) for r in cf]==list(range(65))
    co=[[F(r[s]) for s in ("L_squared","L","one","pi_squared")] for r in cf]
    cases={}
    records=[]
    for row in load(source,"roots"):
        if row["side"]!="N":
            continue
        spin=int(row["twice_spin"])
        T=pi*exact(F(2*spin+1,2)).sqrt()
        base=4*exp_minus(T,terms)
        scale=base*T
        assert int(row['b'])==int(row['a'])+1 and int(row["digits"])==22
        for label,old,direction in (("a","m_low",-1),("b","m_high",1)):
            z=F(int(row[label]),10**22)
            jump=scale*z
            e=base*(1+jump)
            L=T-log1p(jump,prec)
            assert 0<e.a<=e.b<unit*R
            ratio=e/R
            bound=8*radius2*(L+1)*(L+1)/(pp*(1-ratio))
            ratio_power=exact(1)
            power=exact(1)
            poly=exact(0)
            first=None
            saved=displayed(row[old])
            assert (direction*saved).a>0
            for n,(a,b,c,d) in enumerate(co):
                poly=poly+power*(a*L*L+b*L+c+d*pp)
                mag=exact(F(spin,2))-poly/pp
                power=power*e
                ratio_power=ratio_power*ratio
                tail=bound*ratio_power
                val=mag+Box(-tail.b,tail.b)
                assert val.overlap(saved)
                if first is None and (direction*val).a>0:
                    first=n
                if n==0:
                    assert (direction*val).a<=0
            assert first is not None and (direction*val).a>0
            lo,hi=val.endpoints()
            assert direction*F(lo)>0 and direction*F(hi)>0
            assert F(lo)<=F(val.a,unit)<=F(val.b,unit)<=F(hi)
            cases[spin,label]=(e,L,mag,val,first)
            records.append(dict(bits=prec,twice_spin=spin,endpoint=label,tick=row[label],
                                first_certified=first,tail64_upper=upper(F(tail.b,unit)),
                                rounding_width=upper(mag.width()),lower=lo,upper=hi))
    assert len(cases)==22
    for spin,label in cases:
        if label=="a":
            assert cases[spin,"a"][0].b<cases[spin,"b"][0].a
    return cases,records


def main(src,out):
    first,rows=run(src,640)
    second,more=run(src,960)
    for key,old in first.items():
        current=second[key]
        assert old[-1]==current[-1]
        for x,y in zip(old[:-1],current[:-1]):
            assert Box(x.a<<(960-640),x.b<<(960-640)).overlap(y)
    write(out,"signs",rows+more)
    for r in more:
        print(r["twice_spin"],r["endpoint"],r["first_certified"],r["tail64_upper"])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main(*map(Path,sys.argv[1:3]))
