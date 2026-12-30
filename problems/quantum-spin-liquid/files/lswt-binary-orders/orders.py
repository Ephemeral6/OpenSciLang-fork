"""Exact checks on the order, residue and period formulas. Python >= 3.10."""
from pathlib import Path
from math import comb, prod, factorial
from fractions import Fraction as Q
from itertools import combinations
import csv
import sys


def v(n):
    assert n
    return (n & -n).bit_length()-1


def res(x,b):
    assert x.denominator%2
    return x.numerator*pow(x.denominator,-1,1<<b)%(1<<b)


def write(folder,key,data):
    folder.mkdir(exist_ok=True,parents=True)
    with (folder/(key+".csv")).open("w",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def direct(n,q):
    # Compute the positive half of the original absolute-value sum.
    term=q
    total=0
    for k in range((n+1)//2):
        total+=(n-2*k)*term
        if k+1<(n+1)//2:
            term,r=divmod(term*(n-k)**2*(2*k+1),(k+1)**2*(2*n-2*k-1))
            assert not r
    z,r=divmod(total,2*n)
    assert not r and z>0
    return z


def down(m,t):
    return prod(range(m-t+1,m+1))


def newton(n):
    # Directly sum the first, balanced expansion.
    m=n//2
    c=n-m-1
    w=Q(1)
    s=Q(0)
    for j in range(c+1):
        s+=comb(m,j)*comb(c,j)*w
        w*=Q(2*j+1,2*j+1-2*n)
    return s/comb(n-1,m)


def transformed(n):
    m=n//2
    c=n-m-1
    return sum(Q((-2)**t*down(m,t)*down(c,t)*n,
                 factorial(t)*(n-t)*prod(2*n-1-2*i for i in range(t)))
               for t in range(c+1))


def local(m,odd,b):
    # Keep only t < 2b. At integer arguments beyond the finite
    # support the cancelled expressions are zero, including t=n.
    n=2*m+odd
    c=n-m-1
    assert n>=1
    s=Q(0)
    top=den=1
    for t in range(2*b):
        if t:
            top*=-2*(m+1-t)*(c+1-t)
            den*=t*(2*n+1-2*t)
        if t<=c:
            s+=Q(top*n,den*(n-t))
        if odd:
            s-=Q(4**(t+1),2*(t+1)**2*comb(2*t+2,t+1))
    if odd:
        s/=m+1
    return res(s,b)


def coefficients(prior,out,N,b):
    with (prior/"single.csv").open(encoding="utf8") as f:
        past={int(r["order"]):int(r["scaled"]) for r in csv.DictReader(f)}
    assert sorted(past)==list(range(1,1025))
    central=[1]
    results=[]
    seq=[{},{}]
    wrong=0
    for n in range(1,N+1):
        q,r=divmod(central[-1]*(4*n-2),n)
        assert not r
        central.append(q)
        z=direct(n,q)
        if n in past:
            assert past[n]==z
        m,odd=divmod(n,2)
        h=Q((2 if odd else 8)*z,q*central[m]**2)
        exact=int(n<=192)
        if exact:
            assert h==newton(n)==transformed(n)
        u=h/(m+1) if odd else h
        full=res(u,b)
        short=local(m,odd,b)
        expected=3*(n.bit_count()-1)+max(0,v(n+1)-1)
        assert full==short and full%4==1 and v(z)==expected
        naive=3*(n.bit_count()-1)
        wrong+=naive!=expected
        seq[odd][m]=full
        results.append(dict(n=n,ones=n.bit_count(),order=v(z),expected=expected,
                            without_extra=naive,full=full,short=short,exact_transform=exact,
                            prior=int(n in past)))
    write(out,"orders",results)
    print(N,"coefficients",len(past),"prior",wrong,"fail without the extra term",flush=True)
    return seq

def periods(seq,out,b):
    rows=[]
    for odd,data in enumerate(seq):
        trials=0
        for parity in [0,1]:
            for x,y in combinations([i for i in data if i%2==parity],2):
                h=y-x
                assert v(h)+2<=b
                assert (data[y]-data[x]-2*h*(x+odd))%(4*(h & -h))==0
                trials+=1
        print("EO"[odd],trials,"even steps")
        for k in range(1,b):
            w=2**k
            period=1 if k<=2 else 2**(k-1)
            assert len(data)>=2*period
            arr=[t%w for t in data.values()]
            assert arr[:-period]==arr[period:]
            differences=0 if period==1 else sum(x!=y for x,y in zip(arr,arr[period//2:]))
            assert period==1 or differences>0
            unit={r%w for m,r in data.items() if (m+odd)%2}
            assert unit==set(range(1,w,4))
            rows.append(dict(column="EO"[odd],bits=k,period=period,
                             comparisons=len(data)-period,failed_half_shift=differences,
                             restricted_residues=len(unit)))
    write(out,"periods",rows)


def truncated(out):
    rows=[]
    value=Q(0)
    for n in range(1,257):
        a=Q(4**n,2*n*n*comb(2*n,n))
        assert a.denominator%2
        value+=a
        order=v(value.numerator)-v(value.denominator)
        assert order>=n-1
        rows.append(dict(terms=n,order=order,lower=n-1))
    write(out,"partial",rows)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    before,dest=map(Path,sys.argv[1:3])
    seq=coefficients(before,dest,4096,12)
    periods(seq,dest,12)
    truncated(dest)
