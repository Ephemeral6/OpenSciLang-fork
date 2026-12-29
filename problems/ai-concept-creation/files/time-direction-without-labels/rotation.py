"""Secondary analysis selected after reading the raw cross-month results.
It checks X3's third-round spectral allocation and a trend challenge."""
from pathlib import Path
import sys,json,numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from audit_season import GROUPS,fields,extract,clock

def norm(b):return np.linalg.norm(b,axis=-1)
def flat(b):
    t=np.arange(-7,8.)
    return b-t[None,:,None]*np.einsum("btd,t->bd",b,t)[:,None,:]/(t@t)
def calculate(b):
    u=b.reshape(len(b),15,2,3)
    u=u/norm(u)[:,:,:,None]
    m=u.mean(1)
    m=m/norm(m)[:,:,None]
    d=np.diff(u,axis=1)*1000.
    cross=np.cross(d[:,:-1],d[:,1:])
    weight=2./((norm(d[:,:-1])**2+norm(d[:,1:])**2).sum(1)+.26)
    actual=np.sum(cross*u[:,1:-1],axis=(1,3))*weight
    substitute=np.sum(cross*m[:,None],axis=(1,3))*weight
    # Complex power in two circular senses, using the real three-axis FFT.
    # This avoids choosing one transverse axis in the calculation.
    spectrum=np.fft.rfft(d,n=16,axis=1)[:,1:8]
    mag=np.sum(np.abs(spectrum)**2,axis=-1)-abs(np.sum(spectrum*m[:,None],axis=-1))**2
    diff=-2.*np.sum(np.cross(spectrum.real,spectrum.imag)*m[:,None],axis=-1)
    bias=np.divide(diff,mag,out=np.zeros_like(mag),where=mag>0)
    p=weight[:,None,:]*mag*np.sin(np.arange(1,8)*np.pi/8.)[None,:,None]/8.
    reconstructed=(p*bias).sum(1)
    assert np.max(abs(substitute-reconstructed))<1.e-10
    # Check handed powers another way with a fixed, data-derived basis.
    ref=np.eye(3)[np.argmin(abs(m),axis=-1)]
    a=np.cross(m,ref);a=a/norm(a)[:,:,None]
    b2=np.cross(m,a)
    z=np.sum(d*(a+1j*b2)[:,None],axis=-1)
    power=abs(np.fft.fft(z,n=16,axis=1))**2
    pos,neg=power[:,1:8],power[:,15:8:-1]
    scale=np.max(abs(p),initial=1.)
    alt=weight[:,None,:]*(pos-neg)*np.sin(np.arange(1,8)*np.pi/8.)[None,:,None]/16.
    assert np.max(abs(p*bias-alt))<1.e-9*scale
    eq=(p.mean(2)*(bias[:,:,0]-bias[:,:,1])).sum(1)
    same=(bias.mean(2)*(p[:,:,0]-p[:,:,1])).sum(1)
    proj=substitute[:,0]-substitute[:,1]
    assert np.max(abs(eq+same-proj))<1.e-10
    return np.column_stack((actual[:,0]-actual[:,1],proj,eq,same))
def take(b,mins,days,phases):
    tau=np.remainder(mins[:,None]+7-960-phases[None,:],1440)
    active=tau>=1080
    w=active[:,0].astype(int)-active[:,1].astype(int)
    u=w!=0
    w,minutes,g=w[u],mins[u],days[u]
    out={}
    for key,mat in [("raw",b[u]),("linear_removed",flat(b[u]))]:
        a=calculate(mat)
        v=a*w[:,None]
        r=calculate(mat[:,::-1])
        assert np.max(abs(r+a))<1.e-9
        means=v.mean(0)
        win=(v[:,0]<0)
        groups=[]
        for day in np.unique(g):
            use=g==day
            groups.append(dict(day=int(day),n=int(sum(use)),averages=v[use].mean(0).tolist(),negative=int(sum(win[use]))))
        out[key]=dict(n=len(v),averages=means.tolist(),negative=int(sum(win)),
                    side=[[int(sum(w==s)),float(v[w==s,0].mean()),int(sum(win[w==s]))] for s in [1,-1]],
                    days=groups,negative_days=sum(row["averages"][0]<0 for row in groups),
                    dominant=bool(means[0]<0 and means[2]<0 and abs(means[2])>abs(means[3])),
                    max_reverse=float(np.max(abs(r+a))))
    return out
def evaluate():
    val=np.loadtxt("train.csv",skiprows=1,delimiter=",")
    h,b=extract(val[:,:6],val[:,6:].all(1),0,7200)
    phases=clock(h,b)
    start=take(b,(h+960)%1440,h//1440,phases)
    assert np.allclose(start["raw"]["averages"],[-.18085,-.18087,-.15082,-.03005],rtol=0,atol=5.1e-6)
    obj=dict(header=["observed","mean_normal","turning_at_equal_weights","weights_at_equal_turning"],training=start)
    for date in GROUPS:
        x,good=fields(date,"standard")
        i,b=extract(x,good,480,12000)
        r=take(b,i%1440,(i-480)//1440+20,phases)
        obj[date]=r
        for k,v in r.items():
            print(date,k,v["n"],v["negative"],v["averages"],v["negative_days"],v["dominant"])
    Path("rotation.json").write_text(json.dumps(obj,allow_nan=False,indent=1)+"\n",encoding="ascii")
if __name__=="__main__":evaluate()
