"""Fixed ridge models. Predict a language by averaging the other languages' D only."""
from collections import defaultdict
from functools import lru_cache
from math import comb
import numpy as np


@lru_cache(None)
def abs_sum(m, k, a, b):
    # a,b people use this code only on the left, only on the right.
    return sum(abs(u-v)*comb(a,u)*comb(b,v)*comb(m-a-b,k-u-v)
               for u in range(min(a,k)+1) for v in range(min(b,k-u)+1))


def tv_pair(left, right):
    m = len(left)
    assert m==len(right) and m>=10
    gains, losses = defaultdict(int), defaultdict(int)
    for u,v in zip(left,right):
        if u!=v:
            gains[u] += 1
            losses[v] += 1
    terms = gains.keys() | losses.keys()
    d = sum(abs(gains[t]-losses[t]) for t in terms)/(2*m)
    d10 = sum(abs_sum(m,10,gains[t],losses[t]) for t in terms)/(20*comb(m,10))
    return d,d10


def design(x, mask):
    sd = np.std(x[mask],axis=0)
    constant = sd < 1.e-12
    result = (x-x[mask].mean(axis=0))/np.where(constant,1.,sd)
    result[:,constant] = 0
    return result


def predict(x, target, train, test):
    # Each target row is the edge-wise mean in one training set of languages.
    X = design(x, train)
    T = X[train]
    coef = np.linalg.solve(T.T @ T+np.eye(T.shape[1]),T.T @ target[:,train].T)
    return np.clip(target[:,train].mean(axis=1,keepdims=True)+(X[test] @ coef).T,0,1)


def leave_language(y):
    return (y.sum(axis=0)-y)/(len(y)-1)


def fit(x, z, y, masks=None):
    cols = len(x)
    if masks is None:
        masks = [(np.arange(cols),np.arange(cols))]
    target = leave_language(y)
    extended = np.column_stack((x,z))
    a = np.full_like(y,np.nan)
    b = a.copy()
    for train,test in masks:
        a[:,test] = predict(x,target,train,test)
        b[:,test] = predict(extended,target,train,test)
    assert np.isfinite(a).all() and np.isfinite(b).all()
    return a,b


def errors(a, b, y):
    return np.abs(a-y).mean(axis=1), np.abs(b-y).mean(axis=1)


def score(x, z, y, masks=None):
    a,b = fit(x,z,y,masks)
    base,extra = errors(a,b,y)
    return (base-extra).mean()


def jackknife(x,z,y):
    theta = np.array([score(x,z,np.delete(y,i,axis=0)) for i in range(len(y))])
    return np.sqrt((len(theta)-1)*np.mean((theta-theta.mean())**2)),theta.min(),theta.max()


def masks(pairs, sector):
    # In the sector test, a pair belongs to the sector of its first endpoint.
    bins = defaultdict(list)
    for j,(u,v,kind) in enumerate(pairs):
        bins[(int(u[1:])-1)//4 if sector else j].append(j)
    for labels in bins.values():
        vertices = {v for i in labels for v in pairs[i][:2]}
        train = [j for j,(a,b,_) in enumerate(pairs) if a not in vertices and b not in vertices]
        assert set(train).isdisjoint(labels)
        yield np.array(train),np.array(labels)


def samples(x, pairs, z, chips, n, seed, scheme):
    rng = np.random.Generator(np.random.PCG64(seed))
    groups = defaultdict(list)
    if scheme=="distance":
        for j,(_,_,kind) in enumerate(pairs):
            groups[kind,int(x[j,0]//5)].append(j)
        blocks = list(groups.values())
        values = z
    elif scheme=="row":
        keys = sorted(set(v for a,b,_ in pairs for v in (a,b)))
        for j,v in enumerate(keys):
            groups[v[0]].append(j)
        blocks = list(groups.values())
        values = np.array([chips[t].prob for t in keys])
    else:
        raise ValueError(scheme)
    out = np.tile(values,(n,1))
    for g in blocks:
        out[:,g] = rng.permuted(out[:,g],axis=1)
    if scheme=="row":
        out = (out[:,[keys.index(a) for a,b,_ in pairs]]+
               out[:,[keys.index(b) for a,b,_ in pairs]])/2
    return out, len(blocks), sum(len(q) for q in blocks if len(q)>1)


def refits(x, zs, y):
    # Schur complement for one additional standardized column, full pair set only.
    # No clipping before adding the fitted change. Check against direct refits.
    target = leave_language(y)
    X = design(x,np.arange(len(x)))
    P = X @ np.linalg.solve(X.T @ X+np.eye(X.shape[1]),X.T)
    visual = target @ P+target.mean(axis=1,keepdims=True)
    err = np.abs(y-np.clip(visual,0.,1.)).mean()
    diff = []
    for i in range(0,len(zs),64):
        z = zs[i:i+64]
        z = (z-z.mean(axis=1,keepdims=True))/z.std(axis=1,keepdims=True)
        resid = z-z @ P
        beta = (resid @ target.T)/(1+np.sum(z*resid,axis=1,keepdims=True))
        pred = np.clip(visual[None,:,:]+resid[:,None,:]*beta[:,:,None],0.,1.)
        diff.extend(err-np.abs(pred-y).mean(axis=(1,2)))
    return np.array(diff)


def training_error(pred,y):
    # For each fold evaluate the fitted curve on individual training languages.
    n = len(y)
    loss = np.abs(pred[:,None,:]-y[None,:,:]).mean(axis=2)
    return (loss.sum()-np.trace(loss))/(n*(n-1))
