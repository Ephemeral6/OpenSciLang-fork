"""Independent derivative and reversibility checks for the added proposals."""
from pathlib import Path
import sys
import numpy as np

from pilot import problem,target,write,dispersed,DEG
from stretch import sample
from runs import initial
from refresh import propose,mix,logweight


def coordinates(t,d):
    # Smooth chart locally, with signed projection branch fixed at the
    # real inputs. Outputs are dimensionless velocities, Z, F and log mass.
    e,i,w,f,b,g=t.T
    i,w,f=i*DEG,w*DEG,f*DEG
    x=np.cos(w+f)
    y=np.sin(w+f)
    a=np.cos(i)
    z=-np.sin(i)*y
    p=np.sqrt(1-z*z)
    dot=x*d[0]+a*y*d[1]
    sign=np.sign(np.real(dot))
    c=sign*dot/p
    s=sign*(a*y*d[0]-x*d[1])/p
    radial=e*np.sin(f)
    tangential=1+e*np.cos(f)
    norm=np.sqrt(radial**2+tangential**2)
    F=2-(1-e*e)/tangential
    vx=(x*radial-y*tangential)/norm
    vy=(y*radial+x*tangential)/norm
    speed=np.sqrt(F*p*10**(2*g+b))
    return np.column_stack([speed*(c*vx+s*vy*a),speed*(c*vy*a-s*vx),
                            -speed*vy*np.sin(i),z,F,b])


def derivatives(r,d):
    # Compare the Jacobian of the six-dimensional change of variables
    # against the analytic weight. No derivatives of the sign at the cut.
    x=dispersed(r,np.random.default_rng(14031),4096,True)
    a,v,l,side=x
    y=coordinates(a,d)
    np.testing.assert_allclose(y[:,:3]*d[2],v,atol=1e-8,rtol=0)
    np.testing.assert_allclose(y[:,3]/np.sqrt(1-y[:,3]**2),l,atol=1e-8,rtol=0)
    J=np.stack([np.imag(coordinates(a+1e-20j*t,d))/1e-20 for t in np.eye(6)],axis=-1)
    sign,logdet=np.linalg.slogdet(J)
    assert np.all(abs(sign)==1)
    # Absorb Gaussian normalizations, uniform angle constants and 2/pi.
    lp=np.array([target(t,d) for t in a])
    lv=-.5*np.sum(((v-r.y)/r.sigma)**2,axis=1)
    F=y[:,4]
    proposal=lv-.5*(a[:,4]/.021)**2+.5*np.log(F)+1.5*np.log(2-F)+logdet
    ratio=lp-proposal
    weights=np.array([logweight(t,d) for t in a])
    residual=ratio-weights+np.log(np.log(10.)*DEG**3)
    error=max(abs(residual))
    assert error<1e-7
    # Forward probability flux equals reverse probability flux.
    other=np.roll(np.arange(len(a)),113)
    i,j=np.arange(len(a)),other
    fwd=lp[i]+proposal[j]+np.minimum(0,weights[j]-weights[i])
    rev=lp[j]+proposal[i]+np.minimum(0,weights[i]-weights[j])
    flux=max(abs(fwd-rev))
    assert flux<2e-7
    # Deliberately omit either the Jacobian speed factor or all weights.
    bad=weights+3*np.log(np.linalg.norm(y[:,:3],axis=1))
    err=np.median(abs(ratio[i]-ratio[j]-bad[i]+bad[j]))
    unit=np.median(abs(ratio[i]-ratio[j]))
    assert min(err,unit)>.05
    return [["Jacobian_log_gap",len(a),error],["balance_log_gap",len(a),flux],
            ["omit_speed_median_log_gap",len(a),err],["unweighted_median_log_gap",len(a),unit]]


def reject_control(r,g,d):
    x=initial(r,g,"grid",17,200)
    rng=np.random.default_rng(30003)
    offers=propose(r,rng,5000)
    walker=rng.integers(0,200,size=5000)
    a=sample(x,d,333,5000,0,20,1000,False)
    z=mix(x,d,333,1000,offers,walker,np.full(5000,1.e290),1)
    for i in range(6):
        left=a[i][:,:,0] if i==1 else a[i]
        assert np.array_equal(left,z[i])
    assert z[6][:,2].sum()==0
    return [["forced_rejection_mismatches",5000*200,0]]


if __name__=="__main__":
    r,g,d=problem(Path(sys.argv[1]))
    out=Path(sys.argv[2])
    out.mkdir(parents=True,exist_ok=True)
    a=derivatives(r,d)+reject_control(r,g,d)
    print(a)
    write(out/"balance.csv","test n value",a)
