"""Check lag alignment and influence of the array columns on the group product.
Column is a storage index, not an assertion about any individual sampler run.
"""
from pathlib import Path
import sys
import numpy as np

from states import read,IDS,LEVELS,HERE,write,rows
from pilot32 import HIGH
from empirical import multiply,summary,smooth

PARENT=HERE.parent/"wide-harps-32"
STRIDE=200
STEP=.001
WIDTH=.0025


def runs(y):
    # Endpoints of contiguous true runs, in number of rows, for each column.
    a=np.zeros(y.shape[1],int)
    b=np.zeros_like(a)
    for z in y:
        a=(a+1)*z
        b=np.maximum(a,b)
    return b


def shape(i,x):
    lags=[]
    for lag in (1,2,50,100,198,199,200,201,202,400,600,800,1000,2000):
        same=x[lag:,5]==x[:-lag,5]
        if lag in (199,200,201):
            for k in range(5):
                np.testing.assert_array_equal(same,x[lag:,k]==x[:-lag,k])
        lags.append([i,lag,len(same),same.sum(),same.mean()])
    required={r[1]:r[3] for r in lags}
    assert required[200]>0 and required[199]==required[201]==0
    g=x[:,5].reshape(-1,STRIDE)
    fields=[]
    cols=[]
    for t in LEVELS:
        yes=g>=t
        count=yes.sum(axis=0)
        longest=runs(yes)
        allsame=(g[1:]==g[:-1])&yes[1:]
        uniq= [len(np.unique(v[v>=t])) for v in g.T]
        best=sorted(np.arange(STRIDE),key=lambda v:(-count[v],v))
        for j in range(STRIDE):
            cols.append([i,t,j,count[j],longest[j],allsame[:,j].sum(),uniq[j]])
        tot=count.sum()
        prop=sum((count/max(1,tot))**2)
        fields.append([i,t,tot,np.count_nonzero(count),count[best[0]],count[best[1]],
                       longest.max(),allsame.sum(),sum(uniq),prop,1/prop if prop else ""])
    print("pilot",i,"lag counts",required,"tails",fields,flush=True)
    return lags,fields,cols


def curves():
    saved=rows(PARENT/"archive_pdf.csv")
    fitted=rows(PARENT/"marginals.csv")
    def matrix(a):
        return np.array([[float(v["Gamma"]),*[float(v[f"id{k}"]) for k in range(1,33)]]
                         for v in a]).T
    ar=matrix(saved)
    m=matrix(fitted)
    return ar[0],ar[1:],np.array([np.interp(ar[0],m[0],v) for v in m[1:]])


def odds(x,d):
    product=multiply(d,HIGH)
    if product is None:
        return [0,"","","",""]
    median,_,_,lo,hi,_,_,left,_=summary(x,STEP,product)
    return [1,median,lo,hi,1-left]


def replacements(i,g):
    g=g.reshape(-1,STRIDE)
    num=(g>=0).sum(axis=0)
    rank=np.argsort(-num,kind="stable")
    y=np.array([np.bincount(np.floor((v+1)/STEP).astype(int),minlength=2000) for v in g.T])
    allcounts=y.sum(axis=0)
    x,raw,m=curves()
    np.testing.assert_allclose(x,-1+STEP*(np.arange(2000)+.5),atol=1.e-13,rtol=0)
    np.testing.assert_allclose(smooth(allcounts[None,:],STEP,WIDTH)[0]/STEP,
                               raw[i-1],atol=1.e-10,rtol=1.e-10)
    other=22 if i==17 else 17
    rec=[]
    width_test=[]
    for use_other in (0,1):
        d=raw.copy()
        if use_other:
            d[other-1]=m[other-1]
        def evaluate(omit,width):
            h=allcounts.copy()
            if len(omit):
                h-=y[list(omit)].sum(axis=0)
            assert h.sum()==g.size-len(omit)*len(g)
            d[i-1]=smooth(h[None,:],STEP,width)[0]/STEP
            return odds(x,d)
        for j in range(STRIDE):
            rec.append([i,use_other,j,int(num[j]),*evaluate([j],WIDTH)])
        for name,omit in [("none",[]),("first",rank[:1]),("top_two",rank[:2])]:
            for width in (0.,.001,.0025,.005,.010,.020):
                a=evaluate(omit,width)
                if width==WIDTH:
                    print("median",i,use_other,name,a,flush=True)
                width_test.append([i,use_other,name,width,*a])
    return rec,width_test


def main(root,dest):
    dest.mkdir(parents=True,exist_ok=True)
    names={"lags":"pilot lag denominator repeats fraction",
           "occupancy":"pilot threshold count active max_count second_count longest "
                       "adjacent_repeats unique_sum concentration reciprocal",
           "columns":"pilot threshold column count longest repeats distinct",
           "delete":"pilot replace_other column nonnegative defined median q16 q84 above_zero",
           "leverage":"pilot replace_other remove width defined median q16 q84 above_zero"}
    data={k:[] for k in names}
    for i in IDS:
        x=read(root,i)
        vals=(*shape(i,x),*replacements(i,x[:,5]))
        for k,v in zip(names,vals):
            data[k].extend(v)
    for k,v in data.items():
        write(dest/(k+".csv"),names[k],v)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
