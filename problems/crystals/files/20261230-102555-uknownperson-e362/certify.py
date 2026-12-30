"""Ball-arithmetic certificate. Only consumes rational input centers and frozen law.
Run python -B certify.py from experiment directory. No floating-point solver imported.
"""
import sys,os,math,itertools,hashlib,json,csv
from pathlib import Path
from fractions import Fraction as F
sys.path.append(str(Path('../hl-arb-libs').resolve()))
import flint
from flint import arb as R,ctx
ctx.prec=420
if not __debug__: raise RuntimeError("Certificate requires assertions")
PI=R.pi()
area=R(3).sqrt()/2
Z=R('0.81644')
lo=R('0.81630');hi=R('0.81658')
Ulo=R('1.19080');Uhi=R('1.19170')
u=R('1.19125 +/- 0.00045')
zz=R('0.81644 +/- 0.00014')
M=48; K=6
tiny=R('1e-18')
def rad(x): return R(0,abs(x).upper())
def c(p):return PI/(area*(p-1))
def upper(x):return x.upper()
def lower(x):return x.lower()
def show(x):return x.str(20)
def plane(p):
    return 3*R(p).zeta()*(R(p).zeta(R(1)/3)-R(p).zeta(R(2)/3))/3**p
PL={p:plane(p) for p in [3,6]}

# Omitted harmonic/zero mode <=1e-18 for 3<=p<=13. j=max(|k|,|l|).
# g*d>=5*m*j. For x>=100, 2(x/2)^(p-1) K_(p-1)(x)/(p-2)! <= exp(-x/2).
def check_harmonic_bound():
    assert 2*PI*lo>5
    for k in range(2,13):
        # Check x=100. Log-derivative of ratio to exp(-x/2) is < k/100-1/2.
        assert 2*R(50)**k*(PI/200).sqrt()*(R(-50)+R(k*k)/200).exp()/math.factorial(k-1)<1
    assert 8*20*R(-50).exp()/(1-R('-2.5').exp())**2<tiny

def precompute():
    ctx.prec=420
    check_harmonic_bound()
    out={}
    for m in range(1,M+1):
        z=m*Z
        J=99//(5*m)
        shell={}
        for i,j in itertools.product(range(-J,J+1),repeat=2):
            if not i and not j: continue
            q=i*i-i*j+j*j
            pair=shell.setdefault(q,[0,0])
            pair[0]+=2; pair[1]+=2 if (i+j)%3==0 else -1
        data={p:[R(0),R(0)] for p in range(3,14)}
        for q,(a,b) in shell.items():
            x=4*PI*(R(q)/3).sqrt()*z
            # Positive recurrence for K_k, starting with 0 and 1.
            # For large x the elementary majorant is tighter than direct evaluation at working precision.
            f,g=(x.bessel_k(0),x.bessel_k(1)) if x<96 else (None,None)
            for k in range(2,13):
                if f is None:
                    bk=rad((PI/(2*x)).sqrt()*(-x+k*k/(2*x)).exp())
                else:
                    f,g=g,f+2*(k-1)*g/x
                    bk=g
                term=(x/2)**k*bk/math.factorial(k-1)
                data[k+1][0]+=a*term
                data[k+1][1]+=b*term
        for p in data:
            zero=c(p)*z**(2-2*p)
            for t in [0,1]:
                val=zero*(1+data[p][t]+rad(tiny))
                assert val>0 and val.rad()<zero*R('1e-16'),(m,t,p,val,zero)
                out[m,t,p]=val
    ctx.prec=144
    return out

def span(vals):return min(v.lower() for v in vals).union(max(v.upper() for v in vals))
def sumtail(power):return R(M)**(1-power)/(power-1)
def ttail(p,weight=0):
    # sum_{m>M} m^weight T_p, a pointwise bound, any registry.
    return 2*c(p)*lo**(2-2*p)*sumtail(2*p-2-weight)
def stiffness(T,verbose=False):
    uu=2*PL[6]
    cross=R(0); axial=R(0)
    shear=72*u*u*PL[6]-36*u*PL[3]
    slip=R(0); mix=R(0)
    parts=[]
    for m in range(1,M+1):
        vals=[]
        for reg in ([1] if m==1 else [0,1]):
            # For each summand at d=m*z the ratio of squared distances to
            # the one at m*Z lies between (lo/Z)^2 and (hi/Z)^2.
            t={p:T[m,reg,p]*((Z/hi)**(2*p)).union((Z/lo)**(2*p)) for p in range(3,9)}
            d=m*zz
            first=lambda p:-2*p*d*t[p+1]
            second=lambda p:-2*p*t[p+1]+4*p*(p+1)*d**2*t[p+2]
            du=2*u*first(6)-2*first(3)
            ax=u*u*second(6)-2*u*second(3)
            # Horizontal tensor contractions of triangular shells.
            def D(p): return 2*p*(-(t[p]-d*d*t[p+1])+(p+1)*(t[p]-2*d*d*t[p+1]+d**4*t[p+2]))
            def B(p): return 2*p*(-t[p+1]+(p+1)*(t[p+1]-d*d*t[p+2]))
            aa=u*u*D(6)-2*u*D(3)
            bb=u*u*B(6)-2*u*B(3)
            # Bound mixed shear/slip term via Cauchy on the shells outside the 3 nearest.
            rr=R(1)/3
            s=d*d+rr
            r1=t[4]-d*d*t[5]
            r2=t[3]-2*d*d*t[4]+d**4*t[5]
            near=R(0)
            if m==1:
                r1-=3*rr/s**5; r2-=3*rr**2/s**5
                near=3*rr*rr.sqrt()*abs(42*u*u/s**8-24*u/s**5)
            assert (lo*lo+R(4)/3)**3>R(7)/4*Uhi and (2*lo)**6>R(7)/4*Uhi
            ab=2*(near+24*Uhi*(upper(r1)*upper(r2)).sqrt())
            vals.append([t[6],du,ax,aa,bb,ab])
        aa,du,ax,dd,bb,ab=[span(v) for v in zip(*vals)]
        # Mean of a length-m window squared <= m^2 mean square.
        uu+=2*lower(aa)
        cross+=m*upper(abs(du))
        axial+=m*m*(lower(ax) if m==1 else min(R(0),lower(ax)))
        shear+=lower(dd)
        slip+=m*m*(lower(bb) if m==1 else min(R(0),lower(bb)))
        mix+=m*upper(abs(ab))
        if m in [1,2,3,10,M]:parts.append([m,*map(show,[uu,cross,axial,shear,mix,slip])])
    cross+=hi*(24*Uhi*ttail(7,2)+12*ttail(4,2))
    for p,w in [(6,Uhi**2),(3,2*Uhi)]:
        axial-=w*(2*p+4*p*(p+1))*ttail(p+1,2)
        shear-=w*2*p*(p+2)*ttail(p)
        slip-=w*2*p*(p+2)*ttail(p+1,2)
        mix+=w*2*p*(p+1)*ttail(p)/lo
    full=[uu,cross,axial,shear,mix,slip]
    if verbose: print('stiffness',*parts, list(map(show,full)),sep='\n',flush=True)
    mu=R(1)
    assert uu>mu and axial>mu and (uu-mu)*(axial-mu)>cross**2
    assert shear>0 and slip>0 and shear*slip>mix**2
    return dict(zip(['uu_min','uz_max','zz_min','shear_min','coupling_max','slip_min'],map(show,full)))

if __name__=='__main__' and '--test' in sys.argv:
    stiffness(precompute(),True)
