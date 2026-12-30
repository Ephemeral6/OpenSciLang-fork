"""Projected Hessian at each saved geometry. Angles in rad, translation in angstrom."""
from pathlib import Path
from time import perf_counter,process_time
import sys
import itertools
import numpy as np
from scipy.linalg import eigvalsh,qr
from energy import rigid,pose
from rings import write_csv

I=np.eye(3)


def hessian(mols,fixed):
    n=len(mols)
    o=mols[:,0]
    rel=np.concatenate((np.zeros((n,1,3)),rigid(mols)),axis=1)
    size=3 if fixed else 6
    H=np.zeros((n,size,n,size))
    diag=np.zeros((n,size,size))
    charges=(0,1,1,-2)
    for a in range(4):
        if a==0 and fixed:
            continue
        r=rel[:,a]
        # Angular columns are the cross products e_k x r.
        J=np.cross(I[None],r[:,None,:]).transpose(0,2,1)
        if not fixed:
            J=np.concatenate((J,np.broadcast_to(I,(n,3,3))),axis=2)
        g=np.zeros((n,3))
        for b in ([0] if a==0 else [1,2,3]):
            v=rel[:,b]
            L=np.cross(I[None],v[:,None,:]).transpose(0,2,1)
            if not fixed:
                L=np.concatenate((L,np.broadcast_to(I,(n,3,3))),axis=2)
            d=(o+r)[:,None,:]-(o+v)[None,:,:]
            r2=np.sum(d*d,axis=2)
            np.fill_diagonal(r2,np.inf)
            inv=1/r2
            pairs=[(1,1389.3526*.52**2*charges[a]*charges[b])] if a else [(12,2510400.),(6,-2552.24)]
            scale=sum(m*c*inv**(1+m/2) for m,c in pairs)
            curve=sum((m+2)*m*c*inv**(2+m/2) for m,c in pairs)
            g-=np.einsum("ij,ijk->ik",scale,d)
            block=curve[:,:,None,None]*d[:,:,:,None]*d[:,:,None,:]-scale[:,:,None,None]*I
            diag+=J.transpose(0,2,1)@block.sum(axis=1)@J
            pair=J.transpose(0,2,1)[:,None]@block@L[None,:]
            H-=pair.transpose(0,2,1,3)
        diag[:,:3,:3]+=.5*(r[:,:,None]*g[:,None,:]+g[:,:,None]*r[:,None,:])
        diag[:,:3,:3]-=np.sum(r*g,axis=1)[:,None,None]*I
    for i,A in enumerate(diag):
        H[i,:,i,:]+=A
    H=H.reshape(n*size,n*size)
    assert np.abs(H-H.T).max()<1.e-8
    return H


def internal(mols,H):
    # Orthogonal complement to the three common translations and rotations.
    o=mols[:,0]
    n=len(o)
    modes=np.zeros((n,6,6))
    modes[:,:3,:3]=I
    modes[:,3:,3:]=I
    modes[:,3:,:3]=np.cross(I[None],(o-o.mean(axis=0))[:,None,:]).transpose(0,2,1)
    Q,R=qr(modes.reshape(-1,6),mode="full")
    assert min(abs(R.diagonal()))>1e-5
    residual=np.abs(H@Q[:,:6]).max()
    T=Q[:,6:]
    return T.T@H@T,residual


def check(mols,H,fixed,rng):
    o=mols[:,0]
    base=rigid(mols)
    n=len(o)
    v=rng.normal(size=H.shape[0])
    v/=np.linalg.norm(v)
    h=1.e-5
    def slope(t):
        dx=t*v
        if not fixed:
            q=dx.reshape(n,6)
            dx=np.r_[q[:,:3].ravel(),q[:,3:].ravel()]
        g=pose(o,base,dx,fixed)[1]
        if fixed:
            return g
        return np.column_stack((g[:3*n].reshape(n,3),g[3*n:].reshape(n,3))).ravel()
    fd=(slope(h)-slope(-h))/(2*h)
    return np.max(np.abs(H@v-fd))


def frames(path):
    with path.open(encoding='ascii') as f:
        while True:
            line=f.readline()
            if not line:
                break
            nat=int(line)
            key=f.readline().split()[1]
            z=np.array([f.readline().split()[1:] for _ in range(nat)],float)
            yield key,z.reshape(-1,3,3)


def run(src,out):
    tic,cpu=perf_counter(),process_time()
    rng=np.random.default_rng(238)
    rows=[]
    seq=itertools.chain(frames(src/"starts.xyz"),frames(src/"end.xyz"))
    for key,x in seq:
        fixed=key.endswith("-fixed")
        H=hessian(x,fixed)
        discrepancy=check(x,H,fixed,rng)
        assert discrepancy<2.e-5,(key,discrepancy)
        if fixed:
            A,residual=H,None
        else:
            A,residual=internal(x,H)
        lo,hi=eigvalsh(A,subset_by_index=(0,1),check_finite=True)
        rows.append(dict(trial=key,dimension=len(A),lowest=lo,second=hi,
                         gradient_difference=discrepancy,rigid_residual=residual))
        if len(rows)%100==0:
            print(len(rows),key,"min",min(r["lowest"] for r in rows),
                  "time",perf_counter()-tic,flush=True)
    assert len(rows)==642
    write_csv(out/"modes.csv",rows)
    print("complete",min(r["lowest"] for r in rows),max(r["gradient_difference"] for r in rows),
          "wall",perf_counter()-tic,"CPU",process_time()-cpu)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    run(*map(Path,sys.argv[1:3]))
