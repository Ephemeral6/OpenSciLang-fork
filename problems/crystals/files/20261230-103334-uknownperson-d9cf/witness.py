"""Two-phase trial configurations. A feasible cell alone gives a lower bound on prediction minus minimum."""
from bound import polys,val
import certify as b
from certify import R,ctx,upper,lower
from models import *
def enclosure(C,n,p,model):
    # t=+1 on [0,p), -1 on [p,n); n-p even. s indices from s0=1.
    assert p>48 and n-p>48 and (n-p)%2==0
    cnt=F(2*p-n,n)
    if n>100000:raise ValueError
    t=[1]*p+[-1]*(n-p)
    seq=[1]
    for v in t:seq.append(seq[-1]*v)
    assert seq[-1]==1
    s=''.join('+' if v>0 else '-' for v in seq[:-1])
    x=values(s)
    assert x[1]==cnt and x[3]==cnt and x[2]==1-F(4,n) and x[5]==1-F(8,n) and x[6]==1-F(12,n)
    # Trial gaps constant separately on each plateau, exact rational parameters.
    u0,u1,z0,zc,*a=read('uniform.json')['trial']
    def rat(q):return R(q.numerator)/q.denominator if isinstance(q,F) else R(q)
    u=rat(u0+u1*cnt)/10**15
    zp=rat(z0+zc*cnt+2*sum(a))/10**15
    zm=rat(z0+zc*cnt-2*sum(a))/10**15
    assert b.Ulo<u<b.Uhi and b.lo<zm<zp<b.hi
    f=R(p)/n
    A=u**2*b.PL[6]-2*u*b.PL[3]
    limit=A; actual=A
    for m in range(1,b.M+1):
        def V(same,d):
            h=(d/(m*b.Z))**2-1
            return u**2*val(C[m,int(not same),6],h)-2*u*val(C[m,int(not same),3],h)
        pure_p=V(m%3==0,m*zp)
        pure_m=V(m%2==0,m*zm)
        limit+=f*pure_p+(1-f)*pure_m
        # all but m-1 starts per boundary have homogeneous t and gap throughout.
        v=(p-m+1)*pure_p+(n-p-m+1)*pure_m
        for end in (p,n):
            for k in range(1,m):
                j=end-k
                r=sum(t[(j+l)%n]==1 for l in range(m))
                align=sum(seq[(j+l)%n] for l in range(m))%3==0
                v+=V(align,r*zp+(m-r)*zm)
        actual+=v/n
    # For m>M use Jensen on d^-10 and d^-4.
    # Upper bound: replace repulsive by mixture (convex), attractive by mean-gap.
    mix=R(0);hi=R(0)
    mean=f*zp+(1-f)*zm
    for k,w in [(6,u**2),(3,-2*u)]:
        r=2*k-2
        a=b.c(k)*R(r).zeta(b.M+1)
        uniform=a*(f*zp**(-r)+(1-f)*zm**(-r))
        rem=b.tiny*a*b.lo**(-r)
        mix+=w*(uniform+b.rad(rem))
        hi+=w*((uniform if k==6 else a*mean**(-r))+b.rad(rem))
    weights=read('fits.json')[model]['weights']
    approx=rat(prediction(weights,x))
    unif=rat(prediction(weights,[F(1),cnt,F(1),cnt,cnt**2,F(1),F(1)]))
    def floor(v):return int((lower(v)*10**18).floor().unique_fmpz())
    return dict(model=model,N=n,plus=p,minus=n-p,c=str(cnt),error_lower=floor(approx-actual-hi),
                limit_lower=floor(unif-limit-mix))
if __name__=='__main__':
    C=polys(b.precompute())
    rr=[]
    for name,k in [('H',41),('J',59),('E',53),('G',64),('E_old',56)]:
        for n in [256,8192]:
            rr.append(enclosure(C,n,k*n//128,name))
            print(rr[-1],flush=True)
    Path('witness.json').write_text(json.dumps(rr,indent=2),encoding='ascii')
