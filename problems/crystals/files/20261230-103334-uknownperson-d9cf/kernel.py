"""Constant-clamped Hessian on the infinite gap lattice. This part uses Arb."""
import certify as b
from certify import R,ctx
import math
def midterm(T,m,p):
    z=m*b.Z
    # expansion in x = (sum gaps / m) - Z. Coefficients up to cubic.
    d=T[m,1,p] if m==1 else (T[m,0,p]+T[m,1,p])/2
    a=lambda j:T[m,1,j] if m==1 else (T[m,0,j]+T[m,1,j])/2
    return [d,-2*p*m*z*a(p+1),m*m*(-p*a(p+1)+2*p*(p+1)*z*z*a(p+2))]
def constants(T):
    M=b.M
    # Linearize around the mean of the FCC and HCP endpoint parameters.
    # Reference kernel uses averaged registry at m>=2.
    U=R('1.19125');Z=b.Z
    bu=2*(U*b.PL[6]-b.PL[3]); bz=R(0)
    uu=2*b.PL[6];uz=R(0);h=[R(0)]*M
    for m in range(1,M+1):
        A=midterm(T,m,6);B=midterm(T,m,3)
        bu+=2*(U*A[0]-B[0]); bz+=U*U*A[1]-2*U*B[1]
        uu+=2*A[0];uz+=2*(U*A[1]-B[1])
        k=2*(U*U*A[2]-2*U*B[2])/(m*m)
        for j in range(m): h[j]+=k*(m-j)
    for p in (6,3):
        r=2*p-2
        a=b.c(p)*Z**(-r)*R(r).zeta(M+1)
        u=2*U if p==6 else -2
        bu+=u*a; bz-=r*a/Z*(U*U if p==6 else -2*U)
        uz-=r*a/Z*u
        if p==6: uu+=2*a
    # tail in all three derivatives above is the exact uniform zero mode
    # up to the tiny omitted registry. Only a predictor, not a proof of stationarity.
    hk=h[0]+2*sum(h[1:])
    hu=2*(U*(T[2,1,6]-T[2,0,6])-(T[2,1,3]-T[2,0,3]))/2
    amp=(U**2*(-12)*(2*Z)*(T[2,1,7]-T[2,0,7])+12*U*(2*Z)*(T[2,1,4]-T[2,0,4]))
    det=uu*hk-uz**2
    u0=U+(-hk*bu+uz*bz)/det;u1=(-hk*hu+uz*amp)/det
    z0=Z+(uz*bu-uu*bz)/det;z1=(uz*hu-uu*amp)/det
    return U,hu,amp,uu,uz,h,u0,u1,z0,z1
def kernel(T):
    U,hu,amp,uu,uz,h,u0,u1,z0,z1=constants(T)
    M=b.M
    assert all(x<0 for x in h[1:]) and h[0]>0
    k=h[0]
    # B=I-H_48/k; convolutions on Z up to ten steps
    B=[-a/k for a in h]; B[0]=R(0)
    rho=2*sum(B)
    assert rho<R('0.1')
    vec=[R(1)]; tot=[R(1)]
    for j in range(10):
        nxt=[R(0)]*(len(vec)+M-1)
        for i in range(len(nxt)):
            for a in range(max(1,i-len(vec)+1),min(M,i+len(vec))):
                nxt[i]+=B[a]*vec[abs(i-a)]
                if i+a<len(vec): nxt[i]+=B[a]*vec[i+a]
        vec=nxt
        tot.extend([R(0)]*(len(vec)-len(tot)))
        for i,x in enumerate(vec):tot[i]+=x
    # L1 bound for exact long-range Hessian tail
    tail=R(0)
    for p,w in [(6,U**2),(3,2*U)]:
        tail+=w*(2*p+4*p*(p+1))*b.ttail(p+1,2)
    rmax=rho+tail/k
    gerr=(tail/k/((1-rho)*(1-rmax))+rho**11/(1-rho))/k
    G=[x/k for x in tot]
    L=[-amp*g for g in G[:3]]
    zc=z1-L[0]-2*sum(L[1:])
    print('k, rho, tail, gerr, b',*map(float,[k,rho,tail,gerr,amp]))
    print('G',list(map(float,G[:9])))
    print('trial',[float(q) for q in [u0,u1,z0,zc,*L]])
    print('local q',[(r,float(-amp**2*(G[r-1]+2*G[r]+G[r+1])/4)*1e12) for r in range(2,8)])
    return (u0,u1,z0,zc,L),(k,rho,rmax,gerr,amp,tail,G)
if __name__=='__main__':kernel(b.precompute())
