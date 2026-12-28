"""Parameter-free test of wall-based and velocity-based modulation predictions."""
from pathlib import Path
import sys
import numpy as np

BASE = Path(__file__).resolve().parent.parent
sys.path[0:0] = [str(BASE/"pipe-wall-gradient"),str(BASE/"pipe-shell-response")]
from plane import load, save, N, RE
from response import grad_coeff
from archive import check, near_shell, SHELL, read
from model import predict, LENGTHS


def extract(u, W, K, cutoff=0):
    # Smooth high-pass on amplitudes uses sqrt of the energy weight.
    size = len(u)
    a = np.fft.rfft(u-np.mean(u),norm="forward")
    weighted = np.zeros((len(W),len(a)),complex)
    weighted[:,1:] = np.sqrt(W)*a[None,1:]
    weighted[:,:cutoff+1] = 0.
    z = np.fft.irfft(weighted,n=size,axis=1,norm="forward")
    q = np.fft.rfft(z*z,axis=1,norm="forward")
    assert max(abs(q[:,0].real-(np.sum(abs(weighted[:,1:-1])**2,axis=1)*2+
                               abs(weighted[:,-1])**2))) < 1e-10
    return a[1:K+1],q[:,1:K+1],weighted,q[:,0].real


def response(t, h, profile, y, E, r, method, scale, cutoff):
    W,B,(u,du,H,Y,J) = predict(t,y,E,profile,LENGTHS,RE*scale,r,method)
    if cutoff:
        E = E.copy()
        E[:,:cutoff] = 0.
        W,B,(u,du,H,Y,J) = predict(t,y,E,profile,LENGTHS,RE*scale,r,method)
    # h is the ring itself. Predictions below use its low velocity modes only
    # for the alternative velocity proxies and for scoring diagnostics.
    v,Q,weights,M = extract(h,W,16,cutoff)
    return Q,v,weights,M,(u,du,H,Y,J)


def energy(a):
    return float(np.vdot(a,a).real)


def losses(q,v,T,u,du,H,Y,J):
    scale = 2*H+Y+J
    predictors = {
        "zero":np.zeros_like(q),
        "amplitude":np.outer(H,T),
        "height":np.outer(H+Y/2,T),
        "full":np.outer(scale/2,T),
        "reverse":np.outer(H+Y/2-J/2,T),
        "u_proxy":np.outer(scale/(u+du),v),
        "u_only":np.outer(2*H/u,v),
    }
    for name,z in (("stress",T),("velocity",v)):
        oracle = (q @ z.conj()).real/energy(z)
        predictors[name+"_fit"] = np.outer(oracle,z)
    return predictors


def cyclic(q,estimate,n):
    # Positive shift convention on coefficients. Include the identity offset.
    z = np.zeros(n//2+1,complex)
    z[1:q.shape[1]+1] = np.sum(q.conj()*estimate,axis=0)
    s = 1+(energy(estimate)-np.fft.irfft(z,n=n,norm="forward"))/energy(q)
    assert abs(s[0]-energy(q-estimate)/energy(q)) < 1e-12
    return dict(shift_count=int(np.sum(s<=s[0]+1e-12)),
                best_shift=int(np.argmin(s)), best_shift_error=float(s.min()),
                median_shift=float(np.median(s)))


def benchmark(q,fit):
    return {k:energy(v-q)/energy(q) for k,v in fit.items()}


def main(plane, dns, maps, out):
    out.mkdir(exist_ok=True,parents=True)
    t,weights,a,p = load(plane,dns)
    spec = next(z for z in read(SHELL/"reference.csv") if z["case"]=="G")
    check(maps/spec["map"],spec["map_sha256"])
    y,E = near_shell(maps/spec["map"])
    T = {}
    for count in (1,2,3,4):
        stress = grad_coeff(t[:count]) @ a[:count]
        T[count] = np.fft.rfft(stress,norm="forward")[1:17]
    results, byscale, modes, omit, contrasts, alt = [],[],[],[],[],[]
    cases = [(16,"shell"),(20,"peak")]
    for i, lab in cases:
        for K in (4,8,16):
            for r, method, rad, cutoff, name in [
                (4,"triple",1.,0,"main"),(2,"triple",1.,0,"order2"),
                (8,"triple",1.,0,"order8"),(4,"quintet",1.,0,"five"),
                (4,"secant",1.,0,"secant"),(4,"triple",1-t[i]/RE,0,"local"),
                (4,"triple",1.,K,"erase1"),(4,"triple",1.,2*K,"erase2"),
                (4,"triple",1.,4*K,"erase4")]:
                allq,allv,weights,m0,pieces = response(t[i],a[i],p,y,E,r,method,rad,cutoff)
                U,dU,H,Y,J = pieces
                V = allv[:K]
                Q = allq[:,:K]
                s = T[2][:K]
                fit = losses(Q,V,s,U,t[i]*dU,H,Y,J)
                row = dict(ring=i+1,yplus=t[i],K=K,variant=name,cutoff=cutoff,energy=energy(Q),
                           **benchmark(Q,fit),**cyclic(Q,fit["full"],N))
                results.append(row)
                if name != "main":
                    continue
                print(lab, K, " ".join(f"{k}={v:.5f}" for k,v in benchmark(Q,fit).items()),
                      row["shift_count"], row["best_shift_error"])
                for count in (1,2,3,4):
                    fs = losses(Q,V,T[count][:K],U,t[i]*dU,H,Y,J)
                    alt.append(dict(ring=i+1,K=K,nodes=count,**benchmark(Q,fs)))
                for j in range(K):
                    use = np.arange(K)!=j
                    omit.append(dict(ring=i+1,K=K,drop=j+1,
                                     **benchmark(Q[:,use],{k:v[:,use] for k,v in fit.items()})))
                for metric,F in (("short",np.eye(6)[:3]),("long",np.eye(6)[3:]),
                                  ("center",np.eye(6)-1/6),("adjacent",np.diff(np.eye(6),axis=0))):
                    qc = F @ Q
                    fitc = {k:F @ v for k,v in fit.items() if not k.endswith("_fit")}
                    contrasts.append(dict(ring=i+1,K=K,metric=metric,**benchmark(qc,fitc)))
                if K!=4:
                    continue
                for j,L in enumerate(LENGTHS):
                    byscale.append(dict(ring=i+1,L=L,H=H[j],measured=m0[j],Y=Y[j],J=J[j],
                                         pred=H[j]+(Y[j]+J[j])/2, observed=np.vdot(s,Q[j]).real/energy(s),
                                         power=energy(Q[j]),**benchmark(Q[j],{k:x[j] for k,x in fit.items()})))
                    for k in range(16):
                        modes.append(dict(ring=i+1,L=L,mode=k+1,T_re=T[2][k].real,T_im=T[2][k].imag,
                                          v_re=allv[k].real,v_im=allv[k].imag,q_re=allq[j,k].real,
                                          q_im=allq[j,k].imag, response=U+t[i]*dU,
                                          H=H[j],Y=Y[j],J=J[j]))
    for name,rows in (("scores",results),("scales",byscale),("modes",modes),
                      ("omit",omit),("differences",contrasts),("stencils",alt)):
        save(out/(name+".csv"),rows)


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
