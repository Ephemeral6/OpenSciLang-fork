"""Independent planar summation by 2-D Poisson transformation.
Length variables z_j=h_j/a. The nonzero reciprocal harmonics are expanded in
squared height near the ideal stack, the horizontal zero mode in periodic
gap deviations via the Hurwitz zeta function. No 3-D Ewald calls.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np, mpmath as mp
import math, functools, itertools, csv
from math import sqrt,pi,factorial,comb
from pathlib import Path
from models import read,sha,now
Z=sqrt(2/3)
AREA=sqrt(.75)
A=.9712
mp.mp.dps=30

def intralayer(p):
    return float(3*mp.zeta(p)*(mp.zeta(p,mp.mpf(1)/3)-mp.zeta(p,mp.mpf(2)/3))/3**p)

@functools.lru_cache(None)
def harmonics(M,K,Q):
    # Two registry classes (0, hollow). K_nu by its convergent integral.
    nodes,weights=np.polynomial.legendre.leggauss(Q)
    x=(nodes+1)*3
    weights=weights*3
    shell={}
    for i,j in itertools.product(range(-20,21),repeat=2):
        r=i*i-i*j+j*j
        if not r: continue
        w=shell.setdefault(r,np.zeros(2))
        w+=np.array([1.,1. if (i+j)%3==0 else -.5])
    out=np.zeros((M,2,7+K))
    for m in range(1,M+1):
        z=Z*m
        for r,w in sorted(shell.items()):
            g=4*pi/sqrt(3)*sqrt(r)
            if g*z>85: break
            base=weights*np.exp(-g*z*np.cosh(x))
            for p in range(3,7+K):
                kval=base@np.cosh((p-1)*x)
                out[m-1,:,p]+=w*2*pi/AREA/factorial(p-1)*(g/(2*z))**(p-1)*kval
    return {p:np.array([(-1)**k*comb(p+k-1,k)*out[:,:,p+k] for k in range(K+1)]) for p in (3,6)}

def polynomial(coeff,v):
    f=coeff[-1]
    d=0.
    for c in coeff[-2::-1]:
        d=d*v+f
        f=f*v+c
    return f,d

def zero_mode(p,n,K):
    b=2*p-2
    return np.array([[float((-1)**k*comb(b+k-1,k)*mp.zeta(b+k,mp.mpf(r)/n)*(mp.mpf(r)/n)**k/n**b)
                      for r in range(1,n+1)] for k in range(K+1)])[:,:,None]

class Layers:
    def __init__(self,words,K=8,M=10,Q=128):
        n=self.n=len(words[0]); self.M=M
        assert all(len(w)==n for w in words)
        self.words=words
        steps=np.array([[1 if c=='+' else -1 for c in w] for w in words])
        C=np.array([np.roll(np.eye(n),-i,axis=0) for i in range(max(M,n))]).cumsum(axis=0)
        self.mat=C.reshape(-1,n)
        self.denom=np.arange(1,n+1)[:,None]
        reg=((steps@self.mat[:M*n].T).reshape(-1,M,n)%3!=0).astype(int)
        self.intra={p:intralayer(p) for p in (3,6)}
        self.zero={p:zero_mode(p,n,K) for p in (3,6)}
        self.harm={p:T[:,np.arange(M)[None,:,None],reg] for p,T in harmonics(M,K,Q).items()}

    def sums(self,z):
        n=self.n; M=self.M
        if np.max(abs(z-Z))>.001: raise ValueError('Outside layer series domain')
        d=z.mean(axis=1)
        seg=(z@self.mat.T).reshape(len(z),-1,n)
        w=seg[:,:n]/(d[:,None,None]*self.denom)-1
        heights=seg[:,:M]
        t=heights**2-(np.arange(1,M+1)[:,None]*Z)**2
        def one(p):
            b=2*p-2
            f,df=polynomial(self.zero[p],w)
            pref=pi/AREA/(p-1)/n*d**(-b)
            val=self.intra[p]+pref*f.sum(axis=(1,2))
            grad=((df/self.denom).reshape(len(z),-1)@self.mat[:n*n]
                   -((1+w)*df+b*f).sum(axis=(1,2))[:,None]/n)*(pref/d)[:,None]
            v,dv=polynomial(self.harm[p],t)
            val+=v.sum(axis=(1,2))/n
            grad+=((2*heights*dv).reshape(len(z),-1)@self.mat[:M*n])/n
            return val,grad
        return one(6)+one(3)

    def evaluate(self,z):
        B,dB,C,dC=self.sums(z)
        v=C/B
        return -C*v,v[:,None]*(v[:,None]*dB-2*dC),v**(-1/6)

    def compute(self):
        # Hessian from one ideal geometry acts only as preconditioner in relaxation.
        n=self.n
        init=np.full((len(self.words),n),Z)
        B,dB,C,dC=self.sums(init)
        fixed=B/A**12-2*C/A**6
        E,g,scale=self.evaluate(init)
        h=1.e-6
        H=np.stack([(self.evaluate(init+e)[1][0]-self.evaluate(init-e)[1][0])/(2*h) for e in np.eye(n)*h])
        H=(H+H.T)/2
        # Circulant average, then separate uniform and zero-mean modes.
        H=np.mean([np.roll(H,(i,i),axis=(0,1)) for i in range(n)],axis=0)
        assert np.linalg.eigvalsh(H)[0]>0
        inv=np.linalg.inv(H)
        kap=H.sum()
        ug=g.sum(axis=1)
        linear_uniform=-.5*ug**2/kap
        linear_all=-.5*((g@inv)*g).sum(axis=1)
        zu=init.copy(); zl=init.copy()
        for j in range(6):
            zu-=(self.evaluate(zu)[1].sum(axis=1)/kap)[:,None]
            zl-=self.evaluate(zl)[1]@inv
        Eu,gu,au=self.evaluate(zu)
        El,gl,al=self.evaluate(zl)
        if max(abs(gu.sum(axis=1)).max(),abs(gl).max())>1e-9: raise ValueError('layer solve failed')
        return dict(A12=B,A6=C,fixed=fixed,scale=E,uniform=Eu,layer=El,
                    gain_scale=E-fixed,gain_uniform=Eu-E,gain_local=El-Eu,
                    harmonic_uniform=linear_uniform,harmonic_local=linear_all-linear_uniform,
                    scale_a=scale,uniform_a=au,uniform_z=zu[:,0],layer_a=al,
                    layer_grad=abs(gl).max(axis=1),uniform_grad=abs(gu.sum(axis=1)),
                    slope=ug,kappa=np.full(len(E),kap)),zl,g,H

def run(high=False):
    start=now()
    # Include every old row to diagnose solver drift; no old energy enters the sums.
    with open('input/polytypes.tsv') as f:
        catalog=[r['hagg'] for r in csv.DictReader(f,delimiter='\t')]
    catalog+=[r['hagg'] for r in read('predictions.json')['all']]
    result=[]; details={}
    for n in range(1,15):
        words=[s for s in catalog if len(s)==n]
        model=Layers(words,K=10,M=13,Q=192) if high else Layers(words)
        cols,z,g,H=model.compute()
        for i,s in enumerate(words):
            result.append(dict(hagg=s,period=n,**{k:v[i] for k,v in cols.items()}))
        details[n]=dict(hagg=words,z=z.tolist(),grad_ideal=g.tolist(),H0=H.tolist())
        print(n,len(words),cols['layer_grad'].max(),cols['layer'].min(),cols['layer'].max(),flush=True)
    name='layers_tight' if high else 'layers'
    with open(name+'.csv','w',newline='',encoding='ascii') as f:
        w=csv.DictWriter(f,fieldnames=list(result[0]));w.writeheader();w.writerows(result)
    if not high:
        import json
        Path('layers-detail.json').write_text(json.dumps(details),encoding='ascii')
    print('start',start,'end',now(),sha('layers.py'),flush=True)
if __name__=='__main__':
    import sys
    run('--tight' in sys.argv)
