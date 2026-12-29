"""Six separate empirical implications of the second notes. Always use physical order."""
from pathlib import Path
import sys,json
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direction import train,eligible,methods
from supply import save,MONTHS,archive
def fit_peak():
    x=train()
    idx=eligible(x,0,4320)
    assert len(idx)==275
    vals=np.array([x[j:j+15,1:6:3].mean(0) for j in idx])
    t=(idx+7)*np.pi/720.
    f=np.column_stack([np.ones(len(idx)),np.cos(t),np.sin(t)])
    coef=np.linalg.lstsq(f,vals,rcond=None)[0]
    peak=np.arctan2(coef[2],coef[1])*720/np.pi%1440
    assert np.allclose(peak,[29.69,277.39],atol=.01)
    return peak
def shares(b):
    h=b.reshape(15,2,3)[:,:,[0,2]]
    m=h.mean(0);r=np.linalg.norm(m,axis=1)
    if min(r)==0:return [np.nan]*4
    def evaluate(z):
        if np.min(np.linalg.norm(z,axis=2))==0:return [np.nan]*2
        angles=np.arctan2(z[:,:,1],z[:,:,0])
        avg=np.exp(1j*angles).mean(0)
        if np.min(abs(avg))<1.e-12:return [np.nan]*2
        c=np.angle(avg)
        def G(d):
            a=abs(np.arctan2(np.sin(d),np.cos(d)))
            return np.sort(a)[-3:].mean()-a.mean()
        g=G(angles[:,0]-angles[:,1])
        a=G(angles[:,0]-c[1]);d=G(c[0]-angles[:,1])
        return [g,(g+d-a)*.5]
    return evaluate(h)+evaluate(h-m+r.mean()*(m/r[:,None]))
def adjacent(b):
    u=b.reshape(15,2,3)
    u=u/np.linalg.norm(u,axis=2,keepdims=True)
    d=np.diff(u,axis=0)*1000
    c=u[1:-1]
    p,q=d[:-1],d[1:]
    a=np.sum(np.cross(p,q)*c,axis=2)
    z=np.sum(p*q,axis=2)-np.sum(p*c,axis=2)*np.sum(q*c,axis=2)
    theta=np.vstack([np.zeros((1,2)),np.cumsum(np.arctan2(a,z),axis=0)])
    s=np.linalg.norm(d,axis=2)
    ell=s*np.sqrt(np.maximum(0.,1.-s*s/4000000.))
    valid=ell.min(0)>1.e-12
    i,j=np.triu_indices(14,1)
    rad=theta[j]-theta[i]
    x=ell[i]*ell[j]/.25
    h=.25*np.log1p((x*np.sin(rad))**2)-.5*np.log((1+np.hypot(1,x))*.5)
    def diff(z):
        res=z[j==i+1].mean(0)-z.mean(0)
        res[~valid]=np.nan
        return res
    if valid.all():assert np.max(abs((x*np.sin(rad))[j==i+1]*.25-a))<1.e-7
    return [*diff(h),*diff(np.cos(rad))]
def curl(b):
    u=b.reshape(15,2,3)
    u=u/np.linalg.norm(u,axis=2,keepdims=True)
    d=np.diff(u,axis=0)
    v=np.stack([u[:-2],u[1:-1],u[2:]],axis=-2)
    val=2*np.linalg.det(v).sum(0)
    den=(d[1:]**2+d[:-1]**2).sum(axis=(0,2))+.26e-6
    return float(val[0]/den[0]-val[1]/den[1])
def stress(x):
    return (x[:,1]*x[:,2]+x[:,4]*x[:,5])/(800.*np.pi)
def directions(b,earlier):
    w=.5**np.arange(15);w=w/w.sum()
    dz=np.diff(stress(b))*np.cumsum(w-w[::-1])[:-1]
    v=dz@dz
    past=np.nan
    if len(earlier)==30 and earlier[:,6:].all():
        past=np.mean(abs(np.diff(stress(earlier))))
    return [past,dz.sum()**2/v if v>0 else np.nan]
def counter(b):
    x,y=np.diff(b[:,1::3]*b[:,2::3],axis=0).T
    w=np.minimum(abs(x),abs(y))
    return -(w@np.sign(x*y))/w.sum() if w.sum()>0. else np.nan
def fall(b):
    q=np.linalg.norm(b.reshape(15,2,3),axis=2)
    t=np.arange(-7,8,dtype=float)
    clean=q-q.mean(0)-t[:,None]*(t@q)/280
    def both(z):
        a=z[:,None,:]-z[None,:,:]
        return np.triu(np.min(a,axis=2)).max(axis=0).mean()
    return [both(q),both(q[::-1]),both(clean),both(clean[::-1])]
def make(x,idx,minutes,days,fs,peak):
    rows=[]
    for i,m,j in zip(idx,minutes,days,strict=True):
        b=x[i:i+15,:6].copy()
        flag=((m+7-960-peak)%1440>=1080)
        w=int(flag[0])-int(flag[1])
        y=curl(b)
        v=fall(b)
        assert abs(fs[3](b)-y)<3.e-7,(i,fs[3](b),y)
        assert abs(fs[6](b)-v[0])<1.e-10
        a=directions(b,x[max(i-35,0):max(i-5,0)])
        rows.append([i,m,j,*shares(b),*adjacent(b),w,y,*a,counter(b),*v])
    return np.array(rows,dtype=float).reshape(-1,20)
def mval(a):
    z=a[np.isfinite(a)]
    return float(z.mean()) if len(z) else None
def meanraw(r):
    i,m,day,g,s,e,u,d1,d2,c1,c2,w,y,p,q,a,k,l,h,z=r.T
    def ratio(c,d):
        ok=np.isfinite(c+d)
        if d[ok].sum()>0:return float(c[ok].sum()/d[ok].sum())
    ok=np.isfinite(g+s+e+u)
    orig=ratio(s[ok],g[ok]);other=ratio(u[ok],e[ok])
    x1=dict(n=int(sum(ok)),base=orig,equal=other)
    x2=dict(n=[int(np.isfinite(t).sum()) for t in (d1,d2)],D=[mval(d1),mval(d2)],C=[mval(c1),mval(c2)])
    x3={}
    for name,mask in [("plus",w==1),("minus",w==-1),("both",w!=0)]:
        wd=w[mask]*y[mask]
        x3[name]=dict(n=len(wd),negative=int(sum(wd<0)),zero=int(sum(wd==0)),D=mval(y[mask]),WD=mval(wd))
    x3["unused"]=int(sum(w==0))
    x4={}
    for name,mask in [("low",p<.01),("high",p>=.01)]:
        vals=q[mask&np.isfinite(q)]
        x4[name]=dict(n=len(vals),A=mval(vals))
    x5={}
    for name,mask in [("early",(m>=960)&(m<1320)),("late",(m>=1320)|(m<60))]:
        vals=a[mask&np.isfinite(a)]
        x5[name]=dict(n=len(vals),A=mval(vals))
    x6={}
    for name,mask in [("night",(m>=1200)|(m<240)),("day",(m>=480)&(m<960))]:
        x6[name]=dict(n=int(sum(mask)),win=int(sum(k[mask]>l[mask])),tie=int(sum(k[mask]==l[mask])),
                      detrended=int(sum(h[mask]>z[mask])),clean_tie=int(sum(h[mask]==z[mask])))
    return dict(n=len(r),X1=x1,X2=x2,X3=x3,X4=x4,X5=x5,X6=x6)
def report(r,label):
    header="i,utc_min,day,G,C18,G_equal,C18_equal,D19,D18,C19,C18cos,W,turn,activity,ratio,opposition,forward,backward,detrend_forward,detrend_backward"
    with Path("metrics-"+label+".csv").open("w",encoding="ascii",newline="\n") as f:
        np.savetxt(f,r,delimiter=",",header=header,comments="",fmt="%.14g")
    return dict(all_days=meanraw(r),by_day={str(int(j)):meanraw(r[r[:,2]==j]) for j in np.unique(r[:,2])})
def initial():
    x=np.vstack([train(),np.loadtxt("v1.csv",delimiter=",",skiprows=1)])
    i=eligible(x,0,7920)
    peak=fit_peak()
    r=make(x,i,(960+i)%1440,i//1440,methods(),peak)
    assert len(r)==512
    out=report(r,"original")
    out["peak"]=peak.tolist()
    out["train"]=meanraw(r[:465])
    out["late"]=meanraw(r[275:])
    out["extra"]=meanraw(r[465:])
    save("check-notes.json",out)
    for name in ("train","late","extra","all_days"):
        print(name,out[name])
def external():
    peak=fit_peak();fs=methods()
    result={}
    for strict in (False,True):
        values={}
        for ym in MONTHS:
            x=archive(ym,strict)
            idx=eligible(x,480,480+8*1440)
            r=make(x,idx,idx%1440,(idx-480)//1440+20,fs,peak)
            values[ym]=report(r,ym+("-strict" if strict else ""))
            print(strict,ym,len(r))
        result["strict" if strict else "standard"]=values
    save("empirical.json",result)
if __name__=="__main__":
    if sys.argv[1:]==["initial"]:initial()
    elif sys.argv[1:]==["external"]:external()
    else:raise ValueError("initial or external")
