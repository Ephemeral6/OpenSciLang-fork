# Read each function before running. This file contains only measurement definitions.
import numpy as np
def previous(b):
    p=b[:,1].mean()
    q=b[:,4].mean()
    s=(b[:,:3]**2).sum(1).mean()
    t=(b[:,3:]**2).sum(1).mean()
    return np.array([.5*(p+q),s-t,(s+t)/(1600*np.pi),p-q,p-q,(s+t)/(1600*np.pi),
                     p-q,.5*(s+t),.5*(p+q),s-t,p,t/(800*np.pi)],dtype=float)

def raw(values):
    return previous(values)

_MEAN=np.array([90.10818645757585, 488.98092279563906, 3.7245006796020785, -1.5971557711529485, -1.5971557711529485, 3.7245006796020785, -1.5971557711529485, 9360.691178662457, 90.10818645757585, 488.98092279563906, 89.30960857199938, 3.6272210159263745])
_STD=np.array([19.13777265185241, 4093.6877722528334, 1.255032293927448, 22.12043892195111, 22.12043892195111, 1.255032293927448, 22.12043892195111, 3154.240187696332, 19.13777265185241, 4093.6877722528334, 22.234376387963074, 1.6131771820431868])

def observe(b):
    return (raw(b)-_MEAN)/_STD
