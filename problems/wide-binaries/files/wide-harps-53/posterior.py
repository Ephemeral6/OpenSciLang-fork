"""Draw the thermal posterior directly by eliminating log gravity.
No orbit chain is run. Includes literal forward evaluation of archived parameters.
"""
from pathlib import Path
import sys
import numpy as np
from scipy.stats import qmc
from scipy.special import ndtri,betaincinv

from harps import overlap,sample,write,rows,HERE
from orbit_data import MASS,E_LOW,E_HIGH


def generate(r,batch,power,proposal="uniform",side=0):
    seed=np.random.SeedSequence([5301,r.i,batch]).generate_state(1)[0]
    u=np.clip(qmc.Sobol(7,scramble=True,seed=int(seed)).random_base2(power),1e-14,1-1e-14)
    v=r.y+ndtri(u[:,:3])*r.sigma
    speed=np.linalg.norm(v,axis=1)
    m=MASS*ndtri(u[:,3])
    if proposal=="uniform":
        z=2*u[:,4]-1
    else:
        t=u[:,4]
        z=np.empty(len(t))
        a=t<.5
        z[a]=4*t[a]-1.
        depth=r.ell+r.width*ndtri(np.clip(2*t[~a]-1.,1e-14,1.-1e-14))
        z[~a]=depth/np.hypot(1.,depth)
    p=np.sqrt(1-z*z)
    depth=z/p
    like=np.exp(-.5*((depth-r.ell)/r.width)**2)
    w=like*(r.vc/speed)**3
    if proposal!="uniform":
        w/= .5+like/(np.sqrt(2*np.pi)*r.width*p**3)
    F=2*betaincinv(1.5,2.5,u[:,5])
    sign=np.where(u[:,6]>.5,1.,-1.) if side==0 else np.full(len(p),float(side))
    h=np.column_stack((sign*p*r.sky[0],sign*p*r.sky[1],z))
    unit=v/speed[:,None]
    c=np.sum(h*unit,axis=1)
    e2=1-F*(2-F)*(1-c*c)
    gam=np.log10(speed/r.vc)-.5*(np.log10(p*F)+m)
    valid=(abs(gam)<1)&(abs(m)<1)&(e2>E_LOW**2)&(e2<E_HIGH**2)
    w*=valid
    e=np.sqrt(np.maximum(0.,e2))
    cosi=(h[:,0]*unit[:,1]-h[:,1]*unit[:,0])/np.sqrt(1-c*c)
    # e cos(nu)=(F-1-e^2)/(2-F), e sin(nu)=sqrt(1-e^2) y/(2-F).
    y=c*np.sqrt(F*(2-F))
    nu=np.arctan2(np.sqrt(1-e2)*y,F-1-e2)
    phase=np.rad2deg(nu) % 360.
    a=np.sum(((v-r.y)/r.sigma)**2,axis=1)
    hy=h[:,2]*unit[:,0]-h[:,0]*unit[:,2]
    inclination=np.sign(hy)*np.rad2deg(np.arccos(np.clip(cosi,-1.,1.)))
    return {"inclination":inclination,"gamma_log":gam,"P":p,"depth":depth,"Z":z,"F":F,"e":e,"cos_delta":c,
            "cos_i":cosi,"phase":phase,"mass_log":m,"sky_sign":sign,"speed":speed,
            "chi2_v":a,"chi2_depth":((depth-r.ell)/r.width)**2,"weight":w}


def original_draws(root,r):
    # Same order in all six vectors, assessed below by residuals and repetitions.
    fields=["eccen","inc","phi0","delphi","logfM","Gam"]
    e,i,omega,nu,m,g=[sample(root,r.i,k) for k in fields]
    repeat=[v[200:]==v[:-200] for v in (e,i,omega,nu,m,g)]
    assert all(np.array_equal(y,repeat[0]) for y in repeat)
    assert np.all((E_LOW<e)&(e<E_HIGH)&(abs(i)<180)&(abs(omega)<360)&(abs(nu)<360))
    assert np.all((abs(m)<1)&(abs(g)<1))
    print("lag 200 exact repeats",sum(repeat[0]))
    i,omega,nu=map(np.deg2rad,(i,omega,nu))
    phase=omega+nu
    c=np.cos(i)
    s=np.sin(i)
    # Position and unit velocity before aligning the axial position angle.
    x=np.cos(phase)
    y=np.sin(phase)
    z=-s*y
    p=np.hypot(x,y*c)
    depth=z/p
    tx=-(y+e*np.sin(omega))
    ty=x+e*np.cos(omega)
    den=np.hypot(tx,ty)
    a,b=r.sky
    angle=np.arctan((y*c*a-x*b)/(x*a+y*c*b))
    sign=np.sign(x*a+y*c*b)
    u,v=np.cos(angle),np.sin(angle)
    np.testing.assert_allclose(x*u+y*c*v,sign*p*a,atol=1e-10,rtol=0)
    np.testing.assert_allclose(y*c*u-x*v,sign*p*b,atol=1e-10,rtol=0)
    F=2-(1-e**2)/(1+e*np.cos(nu))
    speed=r.vc*np.sqrt(10**(2*g+m)*p*F)
    vx=(tx*u+ty*c*v)/den*speed
    vy=(-tx*v+ty*c*u)/den*speed
    vz=-ty*s/den*speed
    cosd=(sign*p*(vx*a+vy*b)+z*vz)/speed
    np.testing.assert_allclose(vx*vx+vy*vy+vz*vz,speed**2,rtol=1e-12,atol=1e-9)
    np.testing.assert_allclose(1-F*(2-F)*(1-cosd*cosd),e*e,rtol=0,atol=1e-11)
    np.testing.assert_allclose(sign*p*(a*vy-b*vx)/speed/np.sqrt(1-cosd*cosd),c,
                               atol=1e-10,rtol=0)
    residuals=[(t-y0)/err for t,y0,err in zip((vx,vy,vz),r.y,r.sigma)]
    av=sum(d*d for d in residuals)
    hy=z*vx-sign*p*r.sky[0]*vz
    assert np.all(np.sign(hy)==np.sign(i))
    return {"inclination":np.rad2deg(i),"gamma_log":g,"P":p,"depth":depth,"Z":z,"F":F,"e":e,"cos_delta":cosd,
            "cos_i":c,"phase":np.rad2deg(nu)%360.,"mass_log":m,"sky_sign":sign,
            "speed":speed,"chi2_v":av,"chi2_depth":((depth-r.ell)/r.width)**2,
            "weight":np.ones(len(g))}


def quantiles(v,w=None,levels=(.16,.5,.84)):
    if w is None:
        return np.quantile(v,levels)
    ok=w>0
    idx=np.argsort(v[ok])
    vals=v[ok][idx]
    mass=w[ok][idx]
    x=(np.cumsum(mass)-.5*mass)/np.sum(mass)
    return np.interp(levels,x,vals)


def pooled(r,start=0,power=17,batches=8,proposal="uniform",side=0,full=False):
    keys=["gamma_log","weight"]
    buf=[]
    est=[]
    for j in range(batches):
        d=generate(r,start+j,power,proposal,side)
        w=d["weight"]
        est.append([start+j,*quantiles(d["gamma_log"],w),np.average(d["P"]<=.7,weights=w),
                    w.sum()**2/np.sum(w*w)])
        if full:
            keys=list(d)
        buf.append({k:d[k] for k in keys})
    return {k:np.concatenate([a[k] for a in buf]) for k in keys},np.asarray(est)


def compare(root,dest):
    dest.mkdir(parents=True,exist_ok=True)
    data=overlap(root)
    records=[]
    batches=[]
    blocks=[]
    # Median values transcribed from arXiv:2508.11996v6 Table 2 (two places).
    printed=[.32,.23,.08,.03,-.14,-.30,.34,-.12]
    later={int(t["id"]):t for t in rows(HERE.parent/"wide-thermal-36"/"table2.csv")}
    for i,(j,t,r) in data.items():
        archived=sample(root,i)
        q=quantiles(archived)
        assert abs(q[1]-printed[i-53])<.005
        eight=quantiles(archived,levels=(.023,.5,.977))
        old=float(later[i]["inferred"])-float(later[i]["difference"])
        for number,block in enumerate(archived.reshape(20,-1)):
            blocks.append([i,number,*quantiles(block)])
        probs=[]
        for tag,start in [("uniform",0),("mixture",20)]:
            combined,bat=pooled(r,start=start,proposal=tag)
            u=combined["gamma_log"]
            w=combined["weight"]
            values=quantiles(u,w)
            col=(bat[:,2].std(ddof=1)/np.sqrt(len(bat)),bat[:,2].min(),bat[:,2].max())
            probs.extend([*values,*col,np.average(u>=q[1],weights=w)])
            batches.extend([i,tag,*z] for z in bat)
        print(i,j,"archive, later table, integrated, differences",q[1],old,probs[1],
              q[1]-probs[1],probs[8]-probs[1],flush=True)
        records.append([i,j,t["source_id1"],t["source_id2"],*q,(eight[1]-eight[0])/2,
                        (eight[2]-eight[1])/2,old,float(later[i]["inferred"]),*probs,q[1]-probs[1]])
    write(dest/"comparison.csv","id pilot gaia_a gaia_b archive16 archive50 archive84 half_low "
          "half_high v5_table v5_integral calc16 calc50 calc84 se low high fraction_above_archive "
          "mix16 mix50 mix84 mix_se mix_low mix_high mix_fraction_above_archive difference",records)
    write(dest/"batches.csv","id method index q16 median q84 P_le_07 weight_ess",batches)
    write(dest/"blocks.csv","id block q16 median q84",blocks)


if __name__=="__main__":
    compare(*map(Path,sys.argv[1:]))
