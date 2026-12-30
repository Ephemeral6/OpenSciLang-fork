"""Post-hoc search for a uniform 64-byte variant. Original predictions never edited.
The sampled support and floating LP only supply coefficients, never a proof."""
from cycles import *
from models import digest
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix,csr_matrix,hstack,vstack
def propose():
    # All binary primitive t necklaces up to length ten, no sign quotient.
    orbits=[]
    for n in range(1,11):
        for i in range(1<<n):
            t=[i>>j&1 for j in range(n)]
            if any(t>=t[j:]+t[:j] for j in range(1,n)):continue
            orbits.append([sum((t[(a+b)%n]<<b) for b in range(10)) for a in range(n)])
    base=read('fits.json')['J']
    F=edge_coefficients(read('uniform.json'),base,1)
    obs=np.array([[np.mean([1-2*((mask&i).bit_count()%2) for i in cycle]) for mask in [0,1,3,7,5,9]] for cycle in orbits])
    vals=np.array([np.mean([F[i] for i in cycle],axis=0) for cycle in orbits])/1e10
    mats=[];rights=[];den=16
    for j in range(-den,den+1):
        c=j/den
        A=np.insert(obs,4,c*c,axis=1)
        y=vals@(c**np.arange(7))
        mats.append(np.vstack([np.c_[ A,-np.ones(len(obs))],np.c_[-A,-np.ones(len(obs))]]))
        rights.append(np.r_[y,-y])
    block=len(obs)
    row=np.arange((2*den+1)*2*block);h=row//block;cn=h//2
    dm=coo_matrix((obs[row%block,1]-(cn-den)/den,(row,h)),shape=(len(row),2*(2*den+1)))
    mat=hstack((csr_matrix(np.vstack(mats)),dm))
    sol=linprog([0]*7+[1]+[0]*dm.shape[1],mat,np.concatenate(rights),bounds=(None,None),method='highs')
    assert sol.success
    print('sampled proxy fit only',len(orbits),sol.x[:8])
    w=np.array(base['weights'])+np.rint(sol.x[:7]).astype(np.int64)
    return dict(R=digest(w))
if __name__=='__main__':
    r=propose()
    Path('proposal.json').write_text(json.dumps(r,indent=2))
    print(r,flush=True)
    generate(['R'],read('uniform.json'),r)
