"""Hold out languages, their regions and the test vertices from calibration."""
from dataclasses import dataclass
from itertools import permutations
import numpy as np

from dataset import sectors


def rotate(z,k):
    return np.roll(z.reshape(15,40),-k,axis=1).ravel()


def ridge(x,y,splits,penalty=1.):
    pred=np.full_like(y,np.nan,dtype=float)
    for train,test in splits:
        cols=x[train]
        sd=cols.std(axis=0)
        scaled=(x-cols.mean(axis=0))/np.where(sd<1e-12,1.,sd)
        scaled[:,sd<1e-12]=0
        X=scaled[train]
        center=y[train].mean()
        beta=np.linalg.solve(X.T @ X+penalty*np.eye(x.shape[1]),X.T @ (y[train]-center))
        pred[test]=center+scaled[test] @ beta
    assert np.all(np.isfinite(pred))
    return np.clip(pred,0.,1.)


def rich(x):
    # Second-order visual features with an unexpanded donor column added later.
    i,j=np.triu_indices(x.shape[1])
    # Drop the two literal duplicates d*d and direction*direction.
    keep=~(((i==0)&(j==0))|((i==8)&(j==8)))
    return np.column_stack([x,x[:,i[keep]]*x[:,j[keep]]])


@dataclass
class Route:
    target:str
    source:str
    evaluate:np.ndarray
    donor:np.ndarray
    fit:np.ndarray
    intercept:np.ndarray
    direct:np.ndarray
    visual:np.ndarray
    augmented:np.ndarray

    def losses(self,y):
        return np.stack([np.abs(y[self.evaluate]-p) for p in
                         [self.intercept,self.direct,self.visual,self.augmented]],axis=-1)


def route(x,y,areas,target,source,splits,rotation=0,penalty=1.,signal=None):
    evaluate=np.flatnonzero(areas==target)
    donor=np.flatnonzero(areas==source)
    fit=np.flatnonzero((areas!=target)&(areas!=source))
    sets=[set(ix) for ix in (evaluate,donor,fit)]
    assert all(sets) and sum(map(len,sets))==len(set.union(*sets))==len(y)
    calibration=y[fit].mean(axis=0)
    z=rotate((y if signal is None else signal)[donor].mean(axis=0),rotation)
    constant=np.zeros(len(z))
    for train,test in splits:
        constant[test]=calibration[train].mean()
    a=ridge(x,calibration,splits,penalty)
    b=ridge(np.column_stack((x,z)),calibration,splits,penalty)
    return Route(target,source,evaluate,donor,fit,constant,z,a,b)


def compare(x,y,areas,splits=None,rotation=0,penalty=1.,signal=None):
    if splits is None:
        splits=list(sectors())
    domains=sorted(set(areas))
    routes=[]
    losses=np.zeros((*y.shape,4))
    for target,source in permutations(domains,2):
        one=route(x,y,areas,target,source,splits,rotation,penalty,signal)
        losses[one.evaluate]+=one.losses(y)/(len(domains)-1)
        routes.append(one)
    return losses,routes


def gain(loss):
    return loss[...,2]-loss[...,3]


def controls():
    splits=list(sectors())
    Z=np.arange(600)
    # Known correspondence and a displaced distractor on all 15 rings.
    areas=np.repeat(["a","b","c","d"],2)
    flat=np.full((8,600),.4)
    x=np.zeros((600,1))
    aligned=np.tile((Z%40==1)*.7+.1,(8,1))
    aligned_loss,_=compare(x,aligned,areas)
    shifted,_=compare(x,aligned,areas,rotation=11)
    no_change,_=compare(x,flat,areas)
    constant,_=compare(x,aligned,areas,signal=flat)
    assert abs(gain(no_change)).max()<1e-12 and abs(gain(constant)).max()<1e-12
    assert gain(aligned_loss).mean()>.01 and gain(shifted).mean()<0
    assert np.array_equal(rotate(rotate(Z,13),27),Z)
    assert rotate(Z,1)[39]==0 and rotate(Z,1)[319]==280 and rotate(Z,1)[599]==560
    print("toy gains aligned / shifted / flat",gain(aligned_loss).mean(),
          gain(shifted).mean(),gain(no_change).mean())
