"""Shared evaluator before the next generation. Each column will be standardized."""
import numpy as np

def previous(b):
    p=b[:,1].mean()
    q=b[:,4].mean()
    s=(b[:,:3]**2).sum(1).mean()
    t=(b[:,3:]**2).sum(1).mean()
    return np.array([.5*(p+q),s-t,(s+t)/(1600*np.pi),p-q,p-q,(s+t)/(1600*np.pi),
                     p-q,.5*(s+t),.5*(p+q),s-t,p,t/(800*np.pi)],dtype=float)

def extended(b):
    x,y=np.diff(b[:,1]),np.diff(b[:,4])
    a=x-x.mean()
    c=y-y.mean()
    s,t=np.linalg.norm(a),np.linalg.norm(c)
    j=0. if min(s,t)<1.e-10 else (a@(c+c[::-1]))/(2*s*t)
    r=np.diff(np.sum(b*b,axis=1))/(1600*np.pi)
    v=(a-c)@(r-r.mean())/14
    return np.array([j,v])
