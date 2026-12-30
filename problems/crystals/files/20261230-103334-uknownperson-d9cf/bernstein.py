"""Independent per-edge verification: direct parity, exact Bernstein basis instead of the curvature bound."""
import json,gzip,math
from pathlib import Path
def get(f):return json.loads(Path(f).read_text())
def check():
    p=get('uniform.json');fits=get('fits.json')|get('proposal.json')
    z=json.load(gzip.open('dual.json.gz','rt'))
    # x, c powers 0..6, polynomial integer coefficients in 1e-22.
    table=[[0]*7 for i in range(1024)]
    for j,m,x in p['energy']:
        for i,a in enumerate(table):a[j]+=x*(-1)**((i&m).bit_count())
    grid=64;N=60*grid**6
    result={}
    for key in ('J','H','R'):
        pol=[]
        for i,t in enumerate(table):
            w=t[:]
            for y,(j,m) in zip(fits[key]['weights'],[(0,0),(1,0),(0,3),(0,7),(2,0),(0,5),(0,9)]):
                w[j]-=y*10**10*(-1)**((i&m).bit_count())
            pol.append(w)
        limits=[-10**45]*2
        for k in range(-grid,grid):
            dual=[z[key+sign][k+grid:k+grid+2] for sign in ('1','-1')]
            for b in range(7):
                # Coefficients of P((k+x)/grid) and the linear potential in B_(b,6).
                c=[sum(math.comb(j,l)*k**(j-l)*math.comb(b,l)*(60//math.comb(6,l)) for l in range(min(b,j)+1))*grid**(6-j) for j in range(7)]
                prob=[]
                for A,B in dual:
                    v=[N//6*((6-b)*x+b*y) for x,y in zip(A,B)]
                    correction=(v[0]*k+N//6*b*A[0]+N//30*(b*(b-1))*(B[0]-A[0]))//grid
                    prob.append((v,correction))
                (v,v0),(w,w0)=prob
                plus,minus=limits
                for i,row in enumerate(pol):
                    val=sum(a*x for a,x in zip(row,c))
                    left,right,spin=(i&511)+1,(i>>1)+1,1-2*(i&1)
                    plus=max(plus,val+v[0]*spin-v0+v[left]-v[right])
                    minus=max(minus,-val+w[0]*spin-w0+w[left]-w[right])
                limits=[plus,minus]
        result[key]=[-(-lim//N)+p['tail']+p['rounding']+i*p['optimization'] for i,lim in enumerate(limits)]
        print(key,result[key],flush=True)
    Path('bernstein.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__': check()
