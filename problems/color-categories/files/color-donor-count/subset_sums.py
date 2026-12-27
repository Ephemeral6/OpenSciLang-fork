"""Integer sums of absolute errors over all equal-size subsets."""
from math import comb
import numpy as np
from numba import njit


@njit
def buckets(values):
    # At most 13 items per half. Keep multiplicities when sums coincide.
    length=len(values)
    buckets=np.zeros((length+1,1716),dtype=np.int64)
    counts=np.zeros(length+1,dtype=np.int64)
    counts[0]=1
    for i in range(length):
        for k in range(i+1,0,-1):
            n=counts[k-1]
            m=counts[k]
            for j in range(n):
                buckets[k,m+j]=buckets[k-1,j]+values[i]
            counts[k]+=n
    for k in range(length+1):
        buckets[k,:counts[k]].sort()
    return buckets,counts


@njit
def sweep(a,b,cut,total):
    # a and b sorted. As x falls, every newly low y remains low.
    end=0
    prefix=0
    cost=0
    for r in range(len(a)-1,-1,-1):
        threshold=cut-a[r]
        while end<len(b) and b[end]<threshold:
            prefix+=b[end]
            end+=1
        below=threshold*end-prefix
        above=(total-prefix)-threshold*(len(b)-end)
        cost+=below+above
    return cost


@njit
def kernel(source,test):
    n,edges=source.shape
    m=len(test)
    mid=n//2
    result=np.zeros((edges,m,n+1),dtype=np.int64)
    for e in range(edges):
        left,nl=buckets(source[:mid,e])
        right,nr=buckets(source[mid:,e])
        for i in range(len(nl)):
            for j in range(len(nr)):
                k=i+j
                if not k:
                    continue
                a=left[i,:nl[i]]
                b=right[j,:nr[j]]
                if len(a)>len(b):
                    a,b=b,a
                total=b.sum()
                low=a[0]+b[0]
                high=a[-1]+b[-1]
                sums=a.sum()*len(b)+total*len(a)
                for t in range(m):
                    cut=k*test[t,e]
                    if cut<=low:
                        cost=sums-cut*len(a)*len(b)
                    elif cut>=high:
                        cost=cut*len(a)*len(b)-sums
                    else:
                        cost=sweep(a,b,cut,total)
                    result[e,t,k]+=cost
    return result


def totals(source,test,scale):
    n,edges=source.shape
    assert 1<=n<=25 and test.shape[1]==edges and len(test)>0
    assert 0<scale and 2*scale*n*comb(n,n//2)<2**63
    for a in (source,test):
        assert a.dtype==np.int64 and 0<=a.min() and a.max()<=scale
    costs=kernel(np.ascontiguousarray(source),np.ascontiguousarray(test))
    assert costs.min()>=0
    for k in range(1,n+1):
        assert costs[:,:,k].max()<=scale*k*comb(n,k)
    # Python integers across edges. A machine-word sum here could overflow.
    return costs.astype(object).sum(axis=0)[:,1:]


def controls():
    from itertools import combinations
    for n in (1,2,4,7,10,13):
        x=np.array([[(i*7+3)%11,3,0,10,i%2*10] for i in range(n)],dtype=np.int64)
        y=np.array([[0,3,0,10,5],[7,6,10,0,5],[10,0,3,4,1]],dtype=np.int64)
        ans=totals(x,y,10)
        for k in range(1,n+1):
            direct=np.zeros(len(y),dtype=np.int64)
            for subset in combinations(range(n),k):
                direct+=np.abs(x[list(subset)].sum(axis=0)-k*y).sum(axis=1)
            assert np.array_equal(direct,ans[:,k-1])
    print("all toy subset counts match")
