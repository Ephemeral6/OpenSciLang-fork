"""Independent three-dimensional LJ Ewald energy & analytic gradient (NumPy)."""
import math, hashlib, itertools
import numpy as np
from math import sqrt, pi
Z0=sqrt(2/3)
A0=.9712
# Strain coordinates: xx yy zz xy xz yz; later components are tensor entries.
basis=np.zeros((6,3,3))
for k,(i,j) in enumerate([(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]):
    basis[k,i,j]=basis[k,j,i]=1

def geom(s,a=A0,z=None):
    n=len(s)
    if z is None: z=np.full(n,Z0)
    z=np.asarray(z)
    steps=np.cumsum([0]+[1 if c=='+' else -1 for c in s])
    offset=((steps+1)%3-1)/3
    cell=a*np.array([[1,0,0],[.5,sqrt(.75),0],[1.5*offset[-1],sqrt(.75)*offset[-1],sum(z)]])
    height=np.r_[0.,np.cumsum(z[:-1])]/sum(z)
    u=offset[:-1]-height*offset[-1]
    frac=np.column_stack((u%1,u%1,height))
    return cell,frac

def perturb(s,seed,idx):
    if not idx: return None
    binary=hashlib.sha256(f'{seed}/{s}/{idx}'.encode('ascii')).digest()
    rng=np.random.Generator(np.random.PCG64(int.from_bytes(binary[:16],'big')))
    eps=rng.normal(0,.01,6)
    d=rng.normal(0,.02,(len(s),3))
    return eps,d-d.mean(axis=0)

def grid(cell,r,extra):
    bounds=np.ceil(r*np.linalg.norm(np.linalg.inv(cell),axis=0)).astype(int)+extra
    return np.stack(np.meshgrid(*[np.arange(-m,m+1) for m in bounds],indexing='ij'),-1).reshape(-1,3)

def ewald_weights(y,alpha,vol):
    # F_b(y) = integral_0^1 t^(b-1) exp(-y/t) dt, F'_b=-F_(b-1).
    # For zero frequency the dy term multiplies zero.
    x=np.where(y==0,1.,y)
    f=np.sqrt(pi/x)*np.fromiter(map(math.erfc,np.sqrt(x)),float,len(x))
    ex=np.exp(-y)
    f05=(ex-y*f)/.5
    f15=(ex-y*f05)/1.5
    f25=(ex-y*f15)/2.5
    f35=(ex-y*f25)/3.5
    f45=(ex-y*f35)/4.5
    u=pi**1.5/vol*alpha**1.5
    k=alpha**3/120
    return u*(k*f45-f15),u*(f05-k*f35)

def encode(cell,frac):
    return {'cell':cell.tolist(),'atoms':(frac%1).tolist()}

class Crystal:
    """x holds 6 symmetric strains and 3(n-1) orthonormal relative Cartesian modes.
    The reference cell is a row basis.  All positions move affinely with the cell.
    """
    def __init__(self,s,a=A0,z=None,alpha=2.35,cut=46.):
        self.n=n=len(s)
        self.s=s
        self.alpha=alpha
        self.cut=cut
        self.c,fr=geom(s,a,z)
        self.vol=np.linalg.det(self.c)
        self.p=fr@self.c
        self.scale=sqrt(n)
        self.size=6+3*(n-1)
        self.rel=np.linalg.qr(np.column_stack((np.ones(n),np.eye(n)[:,1:])))[0][:,1:]
        # Cover min singular value >=.84 and atom displacements <=.19.
        outer=sqrt(cut/alpha)/.84+.38
        shifts=grid(self.c,outer,1)@self.c
        diff=self.p[:,None,:]-self.p[None,:,:]
        r2=sum((diff[:,:,k,None]+shifts[:,k])**2 for k in range(3))
        i,j,t=np.nonzero((r2>1.e-10)&(r2<=outer**2))
        keep=(i<j)|((i==j)&(t>len(shifts)//2))
        self.i,self.j=i[keep],j[keep]
        self.r0=diff[self.i,self.j]+shifts[t[keep]]
        b=2*pi*np.linalg.inv(self.c).T
        reach=sqrt(4*alpha*cut)*1.16
        g=grid(b,reach,0)@b
        self.g0=g[np.einsum('ij,ij->i',g,g)<=reach**2]

    def initial(self,seed='',idx=0):
        if not idx: return np.zeros(self.size)
        eps,d=perturb(self.s,seed,idx)
        return np.r_[eps*self.scale, (self.rel.T@d).ravel()]

    def unpack(self,x):
        F=np.eye(3)+np.einsum('i,ijk->jk',x[:6]/self.scale,basis)
        u=self.rel@x[6:].reshape(-1,3)
        return F,u

    def coords(self,x):
        F,u=self.unpack(x)
        return encode(self.c@F,(self.p+u)@np.linalg.inv(self.c))

    def evaluate(self,x):
        F,u=self.unpack(x)
        if np.linalg.norm(F-np.eye(3))>.16 or np.max(np.linalg.norm(u,axis=1))>.19:
            raise ValueError('step outside neighbor list envelope')
        alpha=self.alpha
        n=self.n
        r=(self.r0+u[self.i]-u[self.j])@F
        d2=np.einsum('ij,ij->i',r,r)
        mask=d2<self.cut/alpha
        r=r[mask]; d2=d2[mask]
        v=alpha*d2
        inv3=1/(d2*d2*d2)
        pol3=1+v*(1+.5*v)
        pol6=pol3+v**3*(1/6+v*(1/24+v/120))
        ex=np.exp(-v)
        Ereal=(ex*inv3*(inv3*pol6-2*pol3)).sum()
        force=12*ex*inv3/d2*(pol3+v**3/6-inv3*(pol6+v**6/720))
        dr=force[:,None]*r
        i,j=self.i[mask],self.j[mask]
        gp=np.column_stack([np.bincount(i,w,minlength=n)-np.bincount(j,w,minlength=n) for w in dr.T])
        vir=r.T@dr
        # reciprocal sum and metric derivative
        invF=np.linalg.inv(F)
        g=self.g0@invF.T
        y=np.einsum('ij,ij->i',g,g)/(4*alpha)
        active=y<self.cut
        y=y[active]; g=g[active]
        W,dW=ewald_weights(y,alpha,self.vol*np.linalg.det(F))
        phase=(self.p+u)@self.g0[active].T
        sn,cs=np.sin(phase),np.cos(phase)
        ss,cc=sn.sum(axis=0),cs.sum(axis=0)
        ssq=ss**2+cc**2
        Erec=.5*(ssq@W)
        gp+=((cs*ss-sn*cc)*W)@g
        vir-=np.eye(3)*Erec+g.T@((ssq*dW/(4*alpha))[:,None]*g)
        Eself=-.5*n*(alpha**6/720-alpha**3/3)
        strain=np.einsum('ij,kij->k',invF.T@vir,basis)/self.scale
        displ=(self.rel.T@gp@F.T).ravel()
        return (Ereal+Erec+Eself)/n, np.r_[strain,displ]/n

def hessian(obj,x,h=2e-6):
    H=np.stack([(obj.evaluate(x+dx)[1]-obj.evaluate(x-dx)[1])/(2*h) for dx in np.eye(len(x))*h])
    return .5*(H+H.T)

def precondition(obj):
    # Positive nearest-bond Gram approximation to the Hessian; the target is unchanged.
    mask=np.einsum('ij,ij->i',obj.r0,obj.r0)<1.05
    r=obj.r0[mask];a=obj.i[mask];b=obj.j[mask]
    A=np.einsum('ai,kij,aj->ak',r,basis,r)/obj.scale
    B=((obj.rel[a]-obj.rel[b])[:,:,None]*r[:,None,:]).reshape(len(r),-1)
    K=np.column_stack((A,B))
    return np.linalg.inv((115*K.T@K+np.eye(obj.size)*.01)/obj.n)

def relax(obj,x,gtol=2e-10,H0=None):
    energy,grad=obj.evaluate(x)
    H=precondition(obj) if H0 is None else H0.copy()
    trace=[]
    calls=1
    for i in range(400):
        norm=max(abs(grad))
        trace.append([float(energy),float(norm)])
        if norm<gtol: break
        step=-H@grad
        if i>=50 and norm<1e-5 and i%25==0:
            Hess=hessian(obj,x)
            calls+=2*len(x)
            if np.linalg.eigvalsh(Hess)[0]>1e-7:
                H=np.linalg.inv(Hess)
                step=-H@grad
        for j in range(22):
            try:
                E,G=obj.evaluate(x+step); calls+=1
                if E<=energy+1e-4*grad@step+5.e-14: break
            except ValueError:
                pass
            step*=.5
        else: break
        d=G-grad; den=d@step
        if den>1.e-28:
            w=H@d
            H+=((1+(d@w)/den)*np.outer(step,step)-np.outer(step,w)-np.outer(w,step))/den
        x=x+step; energy,grad=E,G
    else: trace.append([float(energy),float(max(abs(grad)))])
    return x,trace,calls
