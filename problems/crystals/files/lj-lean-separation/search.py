"""Independent numerical search for compact P1 certificates. Results need check.py."""
import numpy as np
from scipy.linalg import cho_factor,cho_solve
import time,sys,json
from pathlib import Path
from fractions import Fraction as Q
start=time.perf_counter()
def log(*msg): print('%6.2f'%(time.perf_counter()-start),*msg,flush=True)
def solve(A,c,b,rounds=70):
    # min c.x, Ax+s=b. Scale variables and constraints. General primal-dual
    # predictor/corrector using normal equations with small regularization.
    m,n=A.shape
    scale=np.max(abs(A),axis=0)
    A=A/scale
    c=c/scale
    x=np.ones(n); s=np.ones(m); y=np.ones(m)/m; z=np.ones(n)/n
    def alpha(v,dv):
        return 1/max(1,-(dv/v).min())
    best=(1e15,None)
    for it in range(rounds):
        f=b-A@x-s; g=z-c-A.T@y
        mu=(x@z+s@y)/(n+m)
        err=max(np.max(abs(f)),np.max(abs(g)),mu*(n+m))
        if err<best[0]:best=(err,x)
        if err<1e-7 or (it>20 and err>1e3*best[0]):break
        w=y/s
        M=A*np.sqrt(w[:,None])
        H=M.T@M
        H.flat[::n+1]+=z/x
        d=H.diagonal()**-0.5
        H=d[:,None]*H*d
        H.flat[::n+1]+=1e-14
        try: factor=cho_factor(H,check_finite=False)
        except np.linalg.LinAlgError: break
        def direction(h,j):
            dx=d*cho_solve(factor,d*(g+h/x-A.T@((j-y*f)/s)),check_finite=False)
            ds=f-A@dx
            dy=(j-y*ds)/s; dz=(h-z*dx)/x
            ax=min(alpha(x,dx),alpha(s,ds))
            ay=min(alpha(y,dy),alpha(z,dz))
            return dx,ds,dy,dz,ax,ay
        u,v,w,t,p,q=direction(-x*z,-s*y)
        ratio=((x+p*u)@(z+q*t)+(s+p*v)@(y+q*w))/((m+n)*mu)
        corr=mu*min(1,ratio)**3
        u,v,w,t,p,q=direction(corr-x*z-u*t,corr-s*y-v*w)
        x=x+(.995*p)*u; s=s+(.995*p)*v
        z=z+(.995*q)*t; y=y+(.995*q)*w
    return best[1]/scale,(it,best[0])
def search(m,N,cap=.55,r0=.975,ngrid=5,steps=8):
    h=r0/m; R=N*h; K=np.pi/h; r=r0
    q=np.arange(int(1.47/h)+1,N+1)
    t=q*h
    def J(r):return .5*r**(-4)-.1*r**(-10)
    c=np.r_[R**(-9)/9-2*R**(-3)/3,r**-12-2*r**-6,J(t)-J(t-h)]/2
    def rows(k):
        k=k[:,None]; v=k*R; d=np.where(k==0,1,k)
        ball=np.where(k==0,R**3/3,(np.sin(v)-v*np.cos(v))/d**3)
        return np.hstack([-ball,np.sinc(k*r/np.pi),
                 np.sinc(k*h/(2*np.pi))*np.sinc(k*(t-h/2)/np.pi)*h*(t-h/2)])
    def bound(k):
        k=k[:,None]
        return np.hstack([R*np.cos(k*R),k*0, np.cos(k*(t-h))-np.cos(k*t)])/(K*K*cap)
    kb=np.linspace(0,K,ngrid*N+1)
    k=kb.copy(); kc=kb[::2].copy()
    def values(k,x,capmode=False):
        coef=np.zeros(N+1); coef[q]=x[2:]
        coef[:-1]=np.diff(coef); coef[-1]=R*x[0]-coef[-1]
        d=np.where(k>0,k,1)
        a=np.polynomial.chebyshev.chebval(np.cos(k*h),coef)
        if capmode:return 1+a/(K*K*cap)
        # Chebyshev near k=0 loses relative accuracy
        out=1+x[1]*np.sinc(k*r/np.pi)+(a-x[0]*np.sin(k*R)/d)/d**2
        near=k<.35; out[near]=1+rows(k[near])@x
        return out
    def minima(x,capmode=False):
        d=K/(N*30)
        g=np.arange(N*30+1)*d; y=values(g,x,capmode)
        i=np.where((y[1:-1]<=y[2:])&(y[1:-1]<=y[:-2])&(y[1:-1]<.005))[0]+1
        a=g[i]
        for scale in [1,.2,.04,.008]:
            v=d*scale
            y0=values(a,x,capmode)
            yl=values(a-v,x,capmode); yr=values(a+v,x,capmode)
            a=a+v*np.clip(.5*(yl-yr)/np.maximum(1e-21,yr+yl-2*y0),-1,1)
        a=np.r_[0,a,K]; y=values(a,x,capmode)
        return a[y<5e-5],y.min(),a[y.argmin()]
    best=0
    for L in range(steps):
        A=np.vstack((rows(k),bound(kc)))
        x,stats=solve(-A,c,np.ones(len(A)))
        v=-c@x
        new,lo,pos=minima(x)
        newc,loc,pc=minima(x,True)
        value=v/(1-min(0,lo))
        log(m,N,L,len(A),stats,'V %.9f, min %.2g at %.5f, cap %.3g, score %.9f'%(v,lo,pos,loc,value),len(new),len(newc))
        if value>best and loc>-.05:
            best=value
            out=dict(m=m,N=N,cap=cap,r0=str(r0),D=x[0],w=x[1],T=np.r_[np.zeros(q[0]-1),x[2:]].tolist(),margin=lo,val=v,score=value)
            Path('lp-%d-%d.json'%(m,N)).write_text(json.dumps(out))
        if min(lo,loc)>-1e-5:break
        k=np.unique(np.r_[k,new]);kc=np.unique(np.r_[kc,newc])
if __name__=='__main__':
    search(int(sys.argv[1]),int(sys.argv[2]),*[float(x) for x in sys.argv[3:5]],*[int(x) for x in sys.argv[5:]])
