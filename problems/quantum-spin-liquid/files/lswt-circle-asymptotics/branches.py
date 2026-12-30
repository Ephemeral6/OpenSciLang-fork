"""Local nonanalytic solutions and the three endpoint combinations."""
from fractions import Fraction as Q
from math import comb
from functools import lru_cache
from collections import defaultdict
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"lswt-exact-recurrence"))
from recurrence import P,save

@lru_cache(None)
def action(b,u):
    # t=1-z/b, theta=(t-1)d/dt. Entries multiply t^(u+d).
    ans=defaultdict(Q)
    terms={0:Q(1)}
    for k in range(1,5):
        sub=defaultdict(Q)
        for h,v in terms.items():
            sub[h]+=(u+h)*v
            sub[h-1]-=(u+h)*v
        terms=sub
        for j,p in enumerate(P):
            for l in range(j+1):
                weight=b**j*p[k]*comb(j,l)*(-1)**l
                for h,v in terms.items():
                    ans[h+l]+=v*weight
    assert ans[-4]==0
    return ans

def branch(side,degree):
    b=Q(side,2)
    sigma=Q(1,2) if side==1 else Q(3,2)
    coeff=[Q(1)]
    assert action(b,sigma)[-3]==0
    for n in range(1,degree+1):
        rest=sum(action(b,sigma+n-h)[h-3]*coeff[n-h]
                 for h in range(1,min(n,8)+1))
        coeff.append(-rest/action(b,sigma+n)[-3])
    for l in range(degree+1):
        assert not sum(coeff[k]*action(b,sigma+k)[l-k-3] for k in range(l+1))
    return sigma,coeff


def product(a,b):
    return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(len(a))]


def expansions(side,d):
    # The common multiplier is sqrt(2)/pi.
    factor=Q(-4) if side==1 else Q(-2,3)
    sigma,shape=branch(side,d+2)
    col_a=[t*factor for t in shape]
    log=[Q(0)]+[Q(1,j) for j in range(1,d+3)]
    col_g=[-2*t for t in product(log,col_a)]
    col_f=product(log,product(log,col_a))
    assert col_g[0]==0 and col_g[1]==-2*factor
    assert col_f[:2]==[0,0] and col_f[2]==factor
    if side==1:
        assert shape[1]==Q(-1,12)
    return {"A":(sigma,col_a[:d+1]),"G":(sigma+1,col_g[1:d+2]),"F":(sigma+2,col_f[2:d+3])}


def local_rows(d):
    rows=[]
    for side in [1,-1]:
        for label,(power,terms) in expansions(side,d).items():
            for j,t in enumerate(terms):
                rows.append(dict(side=side,column=label,j=j,exponent=power+j,
                                 multiplier=t))
    return rows


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    save(Path(sys.argv[1]),"local",local_rows(12))
