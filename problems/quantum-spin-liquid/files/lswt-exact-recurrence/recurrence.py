"""Frobenius recurrence with exact rational or explicitly rounded arithmetic."""
from pathlib import Path
from fractions import Fraction as F
from math import isfinite, comb
import csv
import sys

# P_j(x) in increasing powers, with P_0(x)=x^3(x-1).
P=((0,0,0,-1,1),(0,-2,-7,12,-9),(0,-6,2,2,8),
   (0,8,40,64,32),(0,-104,-232,-168,-48),(0,32,80,64,16))


def triple(row,k):
    a,b,c,d,h=row
    return ((((h*k+d)*k+c)*k+b)*k+a,
            ((4*h*k+3*d)*k+2*c)*k+b,(12*h*k+6*d)*k+2*c)


def advance(n,seq):
    f,g,h,unused=seq[0]
    A=B=C=f*0
    for j in range(1,min(5,n)+1):
        a,b,c,d=seq[n-j]
        p,u,v=triple(P[j],n-j)
        A=A-p*a
        B=B-p*b+2*u*a
        C=C-p*c+u*b-v*a
    p,u,v=triple(P[0],n)
    assert p==n**3*(n-1) and p>0
    a=A/p
    b=(B+2*u*a)/p
    c=(C+u*b-v*a)/p
    return a,b,c,a/4


def series(stop,one=F(1),error=None):
    zero=one*0
    seq=[(one/2,zero,zero,-one/4),(one,-one,-one,one/4)]
    for n in range(2,stop+1):
        a,b,c,d=advance(n,seq)
        if error is not None and n==2:
            c+=error
        seq.append((a,b,c,d))
    return seq


def read(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def save(out,key,rows):
    out.mkdir(exist_ok=True,parents=True)
    with (out/(key+".csv")).open("w",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def reference(src,seq):
    rows=read(src/"coefficients.csv")
    assert len(rows)==65
    for n,r in enumerate(rows):
        assert int(r["power"])==n
        expected=tuple(F(r[k]) for k in ["L_squared","L","one","pi_squared"])
        assert seq[n]==expected
    parent=src.parent/"lswt-log-constant"
    old=read(parent/"single.csv")
    assert len(old)==1024
    for r in old:
        n=int(r["order"])
        assert seq[n][0]*4**(n-1)==int(r["scaled"])
    # Also take a sparse set of larger independent absolute-deviation sums.
    check=[]
    for n in [1025,1152,1279,1536,1791,2048]:
        acc=0
        term=comb(2*n,n)
        for k in range((n+1)//2):
            acc+=(n-2*k)*term
            term,r=divmod(term*(n-k)**2*(2*k+1),(k+1)**2*(2*n-2*k-1))
            assert not r
        assert F(acc,2*n)==seq[n][0]*4**(n-1)
        check.append(dict(n=n,positive_terms=(n+1)//2,match=1))
    return check

def errors(seq):
    rounded=series(160,1.0)
    tiny=F(1,2**52)
    noisy=series(160,F(1),tiny)
    rows=[]
    for n in range(2,161):
        assert all(isfinite(x) for x in rounded[n])
        # All four exact coefficients are nonzero in this range.
        relative=[abs((F(x)-y)/y) for x,y in zip(rounded[n],seq[n])]
        injection=abs((noisy[n][2]-seq[n][2])/seq[n][2])
        rows.append(dict(n=n,**{f"relative_{col}":format(float(q),".12e")
                               for col,q in zip("ABCD",relative)},
                         perturb_C=format(float(injection),".12e")))
    return rows


def main(src,out):
    z=series(2048)
    print("generated",len(z),flush=True)
    tests=reference(src,z)
    save(out,"direct",tests)
    save(out,"stability",errors(z))
    table=[]
    for n,(a,b,c,d) in enumerate(z):
        if n<=128 or n in [191,192,255,256,511,512,1023,1024,1535,1536,2047,2048]:
            table.append(dict(n=n,A=a,B=b,C=c,D=d))
    save(out,"rational",table)
    print("rational rows",len(table),flush=True)
    for r in errors(z):
        if r['n'] in (20,32,48,64,80,96,128,160):
            print(r)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main(*map(Path,sys.argv[1:3]))
