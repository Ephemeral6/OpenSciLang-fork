"""Momentum and production diagnostics for the five Yao-Hussain archives."""
import csv
import hashlib
import io
from pathlib import Path
import sys
import zipfile
import numpy as np

CASES={"180":181,"550":549,"1K":998,"2K":2001,"5K":5197}
REB=(5300,19000,37700,83000,240000)


def save(out,key,rows):
    out.mkdir(exist_ok=True,parents=True)
    with (out/(key+".csv")).open("w",encoding="utf8",newline="") as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def load(folder,c,sources=None):
    path=folder/f"Retau_{c}.zip"
    if sources is not None:
        sha=hashlib.sha256(path.read_bytes()).hexdigest()
    values=[]
    with zipfile.ZipFile(path) as f:
        for label in ("MEAN","RMS","RSTE_uzuz","RSTE_uruz","RSTE_k","RMS_stdev","MEAN_stdev"):
            key=f"PIPE_Re{c}_{label}.dat"
            data=f.read(key)
            n=np.loadtxt(io.BytesIO(data))
            values.append(n)
            if sources is not None:
                headers=data.decode().splitlines()
                tau=next(s.split("=")[1].strip() for s in headers if "uTau =" in s)
                sources.append(dict(case=c,archive=path.name,zip_sha256=sha,member=key,
                                    sha256=hashlib.sha256(data).hexdigest(),header=tau,
                                    n=len(n),inferred=np.median(n[1:,2]/n[1:,1])))
    return values


def derivative(y,u,width):
    # Local degree width-1, use a one-sided window near the endpoints.
    result=[]
    for j,x in enumerate(y):
        i=min(max(0,j-width//2),len(y)-width)
        index=np.arange(i,i+width)
        d=y[index]-x
        radius=max(abs(d))
        tab=np.vander(d/radius,width,increasing=True)
        result.append(np.linalg.solve(tab,u[index]-u[j])[1]/radius)
    return np.array(result)


def selftest():
    t=np.linspace(0,1,67)**1.4
    for n in (5,7):
        poly=t**4-3*t+1
        assert max(abs(derivative(t,poly,n)-(4*t**3-3)))<1.e-10
    # Recover a manufactured stress from both shear and production channels.
    x=np.arange(1,11)/20
    r=1-x
    R=.25*r
    D=-.75*r
    Prr=-.6*D
    Pzz=-2*R*D
    np.testing.assert_allclose(r+D,R,rtol=0,atol=1.e-14)
    np.testing.assert_allclose(.6*Pzz/(2*Prr),R,rtol=0,atol=1.e-14)
    assert min(abs(r+D+R))>.2


def run(folder,out):
    selftest()
    meta,stats,search,extra=[],[],[],[]
    for (c,rt),rb in zip(CASES.items(),REB):
        p,b,zz,rz,k,se,sm=load(folder,c,meta)
        assert all(len(t)==len(p) for t in (b,zz,rz,k,se,sm))
        assert np.array_equal(p[:,:3],b[:,:3])
        for v in (zz,rz,k,se,sm):
            assert np.array_equal(np.argmin(abs(v[:,0,None]-p[None,:,0]),axis=1),np.arange(len(p)))
        count=len(p)
        dmax=max(abs(v[:,0]-p[:,0]).max() for v in (zz,rz,k))
        win=(p[:,2]>=5)&(p[:,2]<=40)
        production=abs(rz[:,3])>1.e-8
        assert (production[win]).all()
        pace=np.median(p[1:,2]/p[1:,1])
        scale=np.median(zz[1:,2]/zz[1:,1])
        peak=np.flatnonzero(win)[np.argmax(b[win,5])]
        mom=p[:,0]+p[:,6]
        ratio=np.full(len(p),np.nan)
        ratio[production]=b[production,3]*zz[production,3]/(2*rz[production,3])
        d5=derivative(p[:,2],p[:,5],5)
        d7=derivative(p[:,2],p[:,5],7)
        tail=(p[:,2]>=5)&(p[:,0]>=.02)&production
        for label,keep in [("near",win),("resolved",tail),("all_safe",production)]:
            for name,ref in [("momentum",mom),("production",ratio),
                             ("differentiate",p[:,0]-d7)]:
                table=[]
                for col in range(6,9):
                    for sign in (1,-1):
                        y=ref[keep]-sign*b[keep,col]
                        row=dict(case=c,domain=label,method=name,points=int(sum(keep)),
                                 column=col+1,sign=sign,mae=np.mean(abs(y)),max_abs=max(abs(y)),
                                 rmse=np.sqrt(np.mean(y*y)))
                        table.append(row)
                table.sort(key=lambda row:row["mae"])
                for i,row in enumerate(table):
                    search.append(dict(**row,rank=i+1))
        best=[r for r in search if r["case"]==c and r["domain"]=="near" and r["rank"]==1]
        assert len(best)==3 and len({(r["column"],r["sign"]) for r in best})==1
        assert best[0]["column"]==8
        direction=best[0]["sign"]
        tau=direction*b[:,7]
        err=mom-tau
        # Standard-deviation scales are comparisons only, not a significance test.
        idmax=int(np.argmax(abs(err)))
        m=abs(err[win])/(se[win,7]+sm[win,6])
        stats.append(dict(case=c,ReTau=rt,Reb=rb,rows=count,near=int(win.sum()),
                          Tmean=pace,Tbudget=scale,r_delta=dmax,sign=direction,
                          max_total=max(abs(err)),max_at=idmax,
                          max_momentum=max(abs(err[win])),max_production=max(abs((ratio-tau)[win])),
                          max_derivative=max(abs((p[:,0]-d7-tau)[win])),
                          gradient_error=max(abs((d7+p[:,6])[win])),
                          gradient_opposite=max(abs((d7-p[:,6])[win])),
                          stencil=max(abs((d7-d5)[win])),
                          twice_k=max(abs(zz[:,3]-2*k[:,3])),
                          peak_index=int(peak),yp=p[peak,2],rms8=b[peak,7],mom=mom[peak],
                          prod=ratio[peak],largest_ratio_to_sd_sum=max(m),
                          peak_shear=max(tau)))
        diff=b[:,6]-b[:,4]
        extra.append(dict(case=c,positive=int((diff[1:]>0).sum()),
                          negative=int((diff[1:]<0).sum()),n=count-1,
                          near_max_abs=max(abs(diff[win])),full_max_abs=max(abs(diff[1:])),
                          copy_raw=max(abs(diff[1:]-p[1:,4]**2)),
                          raw_subtract_cross=max(abs(diff[1:]-p[1:,4]**2+p[1:,3]*p[1:,4])),
                          neg_mean_square=max(abs(diff[1:]+p[1:,4]**2)),
                          min_diff=min(diff[1:]),max_diff=max(diff[1:])))
    save(out,"sources",meta)
    save(out,"scores",search)
    save(out,"checks",stats)
    save(out,"seventh",extra)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("keep checks enabled")
    run(Path(sys.argv[1]),Path(sys.argv[2]))
