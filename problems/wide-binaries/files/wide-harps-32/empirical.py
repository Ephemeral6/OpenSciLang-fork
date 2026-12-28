"""Products in Gamma estimated from the archived numeric draws. Empty bins
have zero mass, including after any explicitly requested kernel operation.
"""
from pathlib import Path
import io
import sys
import hashlib
import zlib
import zipfile
import numpy as np
from scipy.ndimage import gaussian_filter1d

from pilot32 import HERE,ALL,groups,write,rows,LABELS,LOW,VERY,contrast
from harps import original

STEP=.0005
WIDTH=.0025
NBLOCKS=20


def numeric(root,meta):
    path=root/meta["file"]
    if path.is_file():
        raw=path.read_bytes()
    else:
        with zipfile.ZipFile(root/"HARPS.zip") as z:
            info=z.getinfo(meta["member"])
            assert info.header_offset==int(meta["start"]) and info.file_size==16000128
            raw=z.read(info)
    assert len(raw)==int(meta["bytes"])
    assert f"{zlib.crc32(raw):08x}"==meta["crc32"]
    assert hashlib.sha256(raw).hexdigest()==meta["sha256"]
    y=np.load(io.BytesIO(raw),allow_pickle=False)
    assert y.shape==(2000000,) and y.dtype==np.float64 and np.isfinite(y).all()
    assert y.min()>-1 and y.max()<1
    return y


def histograms(root,pdf,out):
    meta=rows(HERE/"members.csv")
    table=original(root)
    article=rows(pdf/"printed.csv")
    assert len(table)==len(meta)==len(article)==32
    assert tuple(int(r["pilot"]) for r in article if float(r["logg_general"])<-9)==LOW
    assert tuple(int(r["pilot"]) for r in article if float(r["logg_general"])<-9.5)==VERY
    assert tuple(int(r["pilot"]) for r in article if float(r["logg_fixed"])<-9)==tuple(sorted((*LOW,28)))
    n=round(2/STEP)
    results=[]
    bins=np.zeros((32,NBLOCKS,n),np.int64)
    for j,(r,q,t) in enumerate(zip(table,meta,article)):
        assert j+1==int(q["pilot"])==int(t["pilot"])
        assert (r["source_id1"],r["source_id2"])==(q["gaia_a"],q["gaia_b"])
        assert q["member"]==f"HARPS/Gam_{q['gaia_a']}_HARPS_general_run2.npy"
        y=numeric(root,q)
        blocks=y.reshape(NBLOCKS,-1)
        for k,z in enumerate(blocks):
            bins[j,k]=np.bincount(np.floor((z+1)/STEP).astype(int),minlength=n)
        assert np.all(bins[j].sum(axis=1)==len(blocks[0]))
        v=np.median(blocks,axis=1)
        q16,mid,q84=np.percentile(y,[16,50,84])
        results.append([j+1,int(j+1 in LOW),int(j+1 in VERY),int(float(t["logg_fixed"])<-9),
                        q16,mid,q84,mid-float(t["median"]),v.min(),v.max(),y.min(),y.max()])
    print("archive vs Table 2 median differences exceeding .005",
          [(r[0],r[7]) for r in results if abs(r[7])>.005])
    write(out/"archive_individual.csv","pilot low very_low fixed_low q16 median q84 minus_printed "
          "block_min block_max draw_min draw_max",results)
    return bins


def rebin(h,step,shift):
    k=round(step/STEP)
    assert k%2==0 and h.shape[-1]%k==0
    if shift:
        h=np.pad(h,((0,0),(k//2,k//2)))
    y=h.reshape(h.shape[0],-1,k).sum(axis=-1)
    x=-1+(np.arange(y.shape[1])+(.0 if shift else .5))*step
    return x,y


def smooth(y,step,width):
    y=y/y.sum(axis=1,keepdims=True)
    if width>0:
        y=gaussian_filter1d(y,width/step,axis=1,mode="constant",truncate=6.)
    return y


def support(x,step):
    left=np.maximum(-1,x-.5*step)
    right=np.minimum(1,x+.5*step)
    return left,right


def multiply(h,idx):
    y=h[np.asarray(idx)-1]
    ok=np.min(y,axis=0)>0
    if not ok.any():
        return None
    s=np.log(y[:,ok]).sum(axis=0)
    result=np.zeros(y.shape[-1])
    result[ok]=np.exp(s-s.max())
    return result


def summary(x,step,u):
    left,right=support(x,step)
    mass=(right-left)*u
    mass/=mass.sum()
    c=mass.cumsum()
    def quantile(v):
        k=np.searchsorted(c,v)
        return right[k]-(c[k]-v)*(right[k]-left[k])/mass[k]
    lo,a,b,m,d,e,hi=map(quantile,[.023,.025,.16,.50,.84,.975,.977])
    p0=np.sum(mass*np.clip(-left/(right-left),0,1))
    return [m,(m-lo)/2,(hi-m)/2,b,d,a,e,p0,10**(2*m)]


def run(root,pdf,out):
    out.mkdir(parents=True,exist_ok=False)
    bins=histograms(root,pdf,out)
    h=bins.sum(axis=1)
    variants=[]
    sections=[]
    main={}
    for step in (.001,.002,.005,.010,.020):
        for shift in (False,True):
            x,y=rebin(h,step,shift)
            for width in (0.,.001,.0025,.005,.010,.020):
                d=smooth(y,step,width)
                for key,idx in groups().items():
                    v=multiply(d,idx)
                    s=summary(x,step,v)
                    variants.append([key,step,int(shift),width,*s,np.sum((support(x,step)[1]-support(x,step)[0])*(v>0))])
                    if step==.001 and not shift and width==WIDTH:
                        main[key]=v/(v.sum()*step)
                        print(key,np.round(s,7))
    x,y=rebin(h,.001,False)
    d=smooth(y,.001,WIDTH)
    for k in range(NBLOCKS):
        for name,u in (("single",bins[:,k]),("delete",h-bins[:,k])):
            _,b=rebin(u,.001,False)
            b=smooth(b,.001,WIDTH)
            for key,idx in groups().items():
                v=multiply(b,idx)
                if v is None:
                    sections.append([key,name,k,0,*([""]*9)])
                    print(key,name,k,"empty intersection")
                else:
                    sections.append([key,name,k,1,*summary(x,.001,v)])
    assert len(main)==len(groups())
    differences=[]
    for key in ("low","low_no24","very_low","low_no1","low_no1_24"):
        differences.append([key,*contrast(main[key],main["high"],x)])
    write(out/"variants.csv","group step shifted width "+LABELS+" support_width",variants)
    write(out/"segments.csv","group part block overlap "+LABELS,sections)
    write(out/"differences.csv","group "+LABELS,differences)
    write(out/"archive_curves.csv","Gamma "+" ".join(main),
          ([a,*v] for a,v in zip(x,np.asarray(list(main.values())).T)))
    write(out/"archive_pdf.csv","Gamma "+" ".join(f"id{i}" for i in ALL),
          ([a,*v] for a,v in zip(x,(d/(.001*d.sum(axis=1,keepdims=True))).T)))


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
