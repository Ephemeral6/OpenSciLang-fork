"""All-period energy reduction with Arb enclosures and Boolean spin monomials.
No N-dependent input. A monomial (d,m) denotes c^d times a product of t's.
"""
import math,itertools,json
from pathlib import Path
import certify as b
from certify import R,upper,lower,rad,ctx,show
from kernel import kernel,constants
from collections import defaultdict
def plus(*ps):
    q=defaultdict(lambda:R(0))
    for p in ps:
        for k,v in p.items():q[k]+=v
    return dict(q)
def num(a):return {(0,0):R(a)}
def times(p,a):return {k:v*a for k,v in p.items()}
def mul(a,b):
    q=defaultdict(lambda:R(0))
    for (j,m),x in a.items():
        for (k,n),y in b.items():q[j+k,m^n]+=x*y
    return dict(q)
def norm(p):return upper(sum((abs(v) for v in p.values()),R(0)))
def reduce(p):
    # Applied only under a period average. Single t becomes c.
    q=defaultdict(lambda:R(0))
    for (k,m),v in p.items():
        if m:m//=m&-m
        if m==1:m=0;k+=1
        q[k,m]+=v
    return dict(q)
def spin(j):return {(0,1<<(8+j)):R(1)}
def shifted(p,amount):
    assert amount>=0 or all(not (m%(1<<(-amount))) for _,m in p)
    return {(k,m<<amount if amount>=0 else m>>(-amount)):v for (k,m),v in p.items()}
def alignment(m):
    # Walsh expansion for the event "the end planes align", over t_0..t_(m-2)
    n=m-1
    ans={}
    for mask in range(1<<n):
        total=0
        for w in range(1<<n):
            s=1;acc=s
            for j in range(n):
                if (w>>j)&1:s=-s
                acc+=s
            if acc%3==0:total+=(-1)**((mask&w).bit_count())
        if total:ans[0,mask<<8]=R(total)/(1<<n)
    return ans

def poly(T,m,reg,p,D):
    # Taylor in the mean displacement x of the m gaps, z=Z+x.
    # Return coefficients up to 3 and uniform tails in value and x derivative.
    Z=b.Z
    val=[R(0)]*13
    for k in range(7):
        pref=(-1)**k*math.comb(p+k-1,k)*(m*Z)**(2*k)*T[m,reg,p+k]
        for j in range(k+1):
            val[k+j]+=pref*math.comb(k,j)*2**(k-j)/Z**(k+j)
    h=2*D/Z+(D/Z)**2
    r=p*h
    assert r<R('.1')
    a=T[m,reg,p]*math.comb(p+6,7)*h**7
    e=a/(1-r)+sum(abs(val[j])*D**j for j in range(4,13))
    g=a/h*(2/Z+2*D/Z**2)*(7/(1-r)+r/(1-r)**2)+sum(j*abs(val[j])*D**(j-1) for j in range(4,13))
    return val[:4],upper(e),upper(g)
def make(T):
    hessian=b.stiffness(T)
    (a,d,z,r,L),meta=kernel(T)
    G=meta[-1];amp=meta[-3]
    # 4 taps on either side, initialized with truncated inverse-stiffness weights.
    L=[-amp*g for g in G[:4]]
    zc=r-2*L[3]
    params=[a,d,z,zc,(L[0]+L[1])/2,(L[1]+L[2])/2,(L[2]+L[3])/2,L[3]/2]
    _,_,_,aa,bb,hs,*_=constants(T)
    hh=hs[0]+2*sum(hs[1:])
    det=aa*hh-bb*bb
    for j in range(3):
        P=[int(round(float(y)*1e15)) for y in params]
        if j==2:return bound_at_trial(T,hessian,meta,P,True)
        du,dz=bound_at_trial(T,hessian,meta,P,False)
        for degree in [0,1]:
            uerr=du.get((degree,0),R(0));zerr=dz.get((degree,0),R(0))
            params[degree]-=(hh*uerr-bb*zerr)/det
            params[degree+2]-=(aa*zerr-bb*uerr)/det
        for j in range(4):
            params[4+j]-=dz.get((0,1<<(8+j)),R(0))/hs[0]
    raise RuntimeError

def bound_at_trial(T,hessian,meta,params,final):
    k,rho,rmax,gerr,amp,tail,G=meta
    a,d,z,r,*half=[R(y)/10**15 for y in params]
    u={(0,0):a,(1,0):d}
    u2=mul(u,u);U=norm(u)
    v={(0,0):z-b.Z,(1,0):r}
    w=half[::-1]+half
    x=plus(v,*[times(spin(j-4),q) for j,q in enumerate(w)])
    D=norm(x);assert D<R('.000062')
    print('trial fixed',params,'radius',show(D),flush=True)
    assert a-abs(d)>b.Ulo and a+abs(d)<b.Uhi and b.Z-D>b.lo and b.Z+D<b.hi
    val=plus(times(u2,b.PL[6]),times(u,-2*b.PL[3]))
    gu=plus(times(u,2*b.PL[6]),num(-2*b.PL[3]));gz={}
    er,eu,ez=R(0),R(0),R(0)
    cutoff=10
    for m in range(1,b.M+1):
        # xbar=v+sum q_j t_(j-4) is the mean displacement of this window.
        q=[sum(w[max(0,j-m+1):min(j+1,len(w))],R(0))/m for j in range(m+7)]
        xb=plus(v,*[times(spin(j-4),qj) for j,qj in enumerate(q)])
        x2=mul(xb,xb)
        avx2=reduce(x2)
        omitted=norm({key:y for key,y in avx2.items() if key[1].bit_length()>cutoff})
        avx2={key:y for key,y in avx2.items() if key[1].bit_length()<=cutoff}
        if m<=5: powers=[num(1),xb,x2,mul(x2,xb)]
        # For m>=4, derivative of the average of xbar^2 uses triangular counts.
        if m>=4:
            window=defaultdict(lambda:R(0))
            for j,qj in enumerate(q):
                for shift in range(m):window[j-4-shift]+=qj/m
            sm=plus(v,*[times(spin(j),qj) for j,qj in window.items() if j>=-8])
            remote=sum((abs(qj) for j,qj in window.items() if j< -8),R(0))
        for p,mult,der,ab,du in [(6,u2,times(u,2),U**2,2*U),(3,times(u,-2),num(-2),2*U,R(2))]:
            f,e1,e2=poly(T,m,1,p,D)
            g,e3,e4=poly(T,m,0,p,D) if m>1 else (f,e1,e2)
            # For ranges not resolved as words, use a COMMON mid-registry polynomial
            # and bound the omitted registry contrast before averaging over sites.
            union=[(i+j)/2 for i,j in zip(f,g)]
            change=[upper(abs(i-j)/2) for i,j in zip(f,g)]
            e=max(e1,e3);eg=max(e2,e4)
            if m<=5:
                A=alignment(m)
                co=[plus(num(i),times(A,j-i)) for i,j in zip(f,g)]
                F=reduce(plus(*[mul(h,pp) for h,pp in zip(co,powers)]))
            else:
                F=plus(num(union[0]),times(reduce(xb),union[1]),times(avx2,union[2]))
                e+=abs(union[3])*D**3+abs(union[2])*omitted
                e+=sum(change[j]*D**j for j in range(4))
            val=plus(val,mul(F,mult))
            gu=plus(gu,mul(F,der))
            er+=ab*e;eu+=du*e
            if m<=3:
                g0=plus(*[times(mul(co[j],powers[j-1]),j) for j in range(1,4)])
                derz=times(plus(*(shifted(g0,-i) for i in range(m))),R(1)/m)
            else:
                derz=plus(num(union[1]),times(sm,2*union[2]))
                eg+=3*abs(union[3])*D**2+2*abs(union[2])*remote
                eg+=sum(j*change[j]*D**(j-1) for j in range(1,4))
            gz=plus(gz,mul(derz,mult))
            ez+=ab*eg
    # m>M, all nonzero harmonics below the relative bound. Preserve mean linear term.
    for p,mult,der,ab,du in [(6,u2,times(u,2),U**2,2*U),(3,times(u,-2),num(-2),2*U,R(2))]:
        power=2*p-2
        base=b.c(p)*R(power).zeta(b.M+1)
        t0=base*b.Z**(-power);t1=-power*t0/b.Z
        curvature=base*power*(power+1)*b.lo**(-power-2)
        F=plus(num(t0),times(reduce(x),t1))
        val=plus(val,mul(mult,F));gu=plus(gu,mul(der,F));gz=plus(gz,times(mult,t1))
        e=curvature*D**2/2+b.tiny*base*b.lo**(-power)
        er+=ab*e;eu+=du*e
        ez+=ab*(curvature*D+b.tiny*power*base*b.lo**(-power-1))
    gu=reduce(gu)
    if not final:return gu,gz
    er+=norm({key:y for key,y in val.items() if key[1].bit_length()>cutoff})
    val={key:y for key,y in val.items() if key[1].bit_length()<=cutoff}
    for field in [gu,gz]:
        print('leading',sorted([(float(v),j,m) for (j,m),v in field.items()],key=lambda a:-abs(a[0]))[:12])
    ru=norm(gu)+eu;rz=norm(gz)+ez
    # Matrix majorants in max norm, then convexity in rms norm.
    A=R('12.12');B=R(42);C=R(210)
    det=A*C-B*B
    du=2*(C*ru+B*rz)/det; dz=2*(B*ru+A*rz)/det
    assert a-abs(d)-du>b.Ulo and a+abs(d)+du<b.Uhi
    assert b.Z-D-dz>b.lo and b.Z+D+dz<b.hi
    opt=(C*ru**2+2*B*ru*rz+A*rz**2)/(2*det)
    print('terms',len(val),'tail,gu,gz,du,dz,opt',*[show(t) for t in (er,ru,rz,du,dz,opt)],flush=True)
    print('gu,gz',norm(gu),norm(gz),eu,ez)
    # outward round all coefficients to integers, carry each rounding uncertainty into one radius
    def up(t):return int(upper(t*10**22).ceil().unique_fmpz())
    coeff=[];rem=R(0)
    for (j,mask),t in sorted(val.items()):
        assert 0<=j<=6 and 0<=mask<1024
        a0=up(t)
        rem+=upper(abs(t-R(a0)/10**22))
        if a0:coeff.append([j,mask,a0])
    assert ru>0 and rz>0 and det>0
    qcoeff={}
    for lag in range(2,7):
        v=-amp**2*(G[lag-1]+2*G[lag]+G[lag+1])/4
        err=abs(amp)**2*gerr
        qcoeff[lag]=[int((lower(v-err)*10**15).floor().unique_fmpz()),int((upper(v+err)*10**15).ceil().unique_fmpz())]
    report=dict(trial=params,energy=coeff,rounding=up(rem),tail=up(er),optimization=up(opt),
                harmonic_coeffs_1e15=qcoeff,
                grad=[show(ru),show(rz)],rectangle=[show(du),show(dz)],hessian=hessian,
                kernel=dict(k=show(k),rho=show(rho),rmax=show(rmax),tail=show(tail),gerr=show(gerr),amp=show(amp),
                     first_G=[show(g+b.rad(gerr)) for g in G[:8]]))
    Path('uniform.json').write_text(json.dumps(report,indent=2),encoding='ascii')
    return report
if __name__=='__main__':make(b.precompute())
