"""Certify finite-domain max errors on the relaxed near-ideal stacking branch."""
from certify import *
from time import perf_counter
import argparse
DEN=10**12
def exact(v):return R(v.numerator)/v.denominator

def independent(n):
    # Integer bit rotations. Exclude every shorter period, then sign/reversal duplicates.
    mask=(1<<n)-1
    used=set()
    for w in range(1<<n):
        if w in used:continue
        rot={(w>>i)|((w&((1<<i)-1))<<(n-i)) for i in range(n)}
        if len(rot)!=n:continue
        rot.update(int(format(i,'0%db'%n)[::-1],2) for i in tuple(rot))
        rot.update(i^mask for i in tuple(rot))
        used.update(rot)
        yield format(min(rot),'0%db'%n).translate(str.maketrans('01','+-'))

def predictors(s):
    n=len(s)
    cnt=lambda offsets:sum((-1)**sum(s[(i+j)%n]=='-' for j in offsets) for i in range(n))
    a,b,q=cnt((0,1)),cnt((0,2)),cnt((0,1,2,3))
    d=F(-8610634925058*n*n+435150992*a*n-309672*b*n-73290*a*a,n*n*DEN)
    e=F(-8610634925622*n*n+435150992*a*n-310869*b*n-69672*a*a-1880*q*n,n*n*DEN)
    return d,e

def polys(T):
    # h=(d/d0)^2-1. All omitted powers included via a geometric majorant.
    H=R('0.0004')
    assert (hi/Z)**2-1<H and 1-(lo/Z)**2<H
    result={}
    for m,t,p in itertools.product(range(1,M+1),(0,1),(3,4,6,7)):
        a=[(-1)**k*math.comb(p+k-1,k)*(m*Z)**(2*k)*T[m,t,p+k] for k in range(K+1)]
        a[0]+=rad(T[m,t,p]*math.comb(p+K,K+1)*H**(K+1)/(1-p*H))
        result[m,t,p]=a
    return result
def val(c,h):
    return c[0]+h*(c[1]+h*(c[2]+h*(c[3]+h*(c[4]+h*(c[5]+h*c[6])))))
def tail(p,bar,D):
    # All m>M. Exact uniform zero mode, centered offsets cancel to first order.
    b=2*p-2
    center=c(p)*bar**(-b)*R(b).zeta(M+1)
    curvature=c(p)*b*(b+1)*lo**(-b-2)
    bound=curvature*D**2*sumtail(b+2)/2+tiny*c(p)*lo**(-b)*sumtail(b)
    # n times derivative in a single gap: m contributions, even for m>n
    grad=curvature*D*sumtail(b+1)+tiny*b*c(p)*lo**(-b-1)*sumtail(b)
    return center+rad(bound),-b*center/bar+rad(grad)

def certify_word(s,ui,zi,C):
    n=len(s)
    assert len(zi)==n and n in (17,18)
    u=R(ui)/DEN
    z=[R(a)/DEN for a in zi]
    bar=R(sum(zi))/(n*DEN)
    margin=min([lower(u-Ulo),lower(Uhi-u)]+[lower(min(x-lo,hi-x)/R(n).sqrt()) for x in z])
    assert margin>R('0.00001')
    # Bound any residual cyclic offset after removing complete periods.
    D=R(n)/2*max(upper(abs(x-bar)) for x in z)
    A,da=tail(6,bar,D); B,db=tail(3,bar,D)
    A+=PL[6];B+=PL[3]
    grad=[u*u*da-2*u*db for j in range(n)]
    jumps=[1 if c=='+' else -1 for c in s]
    seg=[0]*n;shift=[0]*n
    u2=u*u
    for m in range(1,M+1):
        nominal=(m*Z)**-2
        L=R(0);W=R(0);f=[]
        for i in range(n):
            j=(i+m-1)%n
            seg[i]+=zi[j];shift[i]+=jumps[j]
            d=R(seg[i])/DEN; h=d*d*nominal-1
            t=int(shift[i]%3!=0)
            L+=val(C[m,t,6],h)
            W+=val(C[m,t,3],h)
            f.append(12*d*(u*val(C[m,t,4],h)-u2*val(C[m,t,7],h)))
        A+=L/n; B+=W/n
        q,r=divmod(m,n)
        roll=sum(f)*q+sum(f[-j] for j in range(r))
        grad[0]+=roll
        for j in range(1,n):
            roll=roll+f[j]-f[(j-m)%n]
            grad[j]+=roll
    energy=u2*A-2*u*B
    gu=2*(u*A-B)
    # Metric du^2+mean(dz^2). Hessian >=1 in this metric.
    G2=upper(abs(gu))**2+sum(upper(abs(x))**2 for x in grad)/n
    assert 2*G2.sqrt()<margin
    # Taylor lower bound at the true minimizer; upper bound by the feasible center.
    return energy-G2/2,energy,G2,margin

def low(x):return int((x.lower()*10**18).floor().unique_fmpz())
def high(x):return int((x.upper()*10**18).ceil().unique_fmpz())

def main():
    start=perf_counter()
    txt=Path('centers.txt').read_text(encoding='ascii').splitlines()
    cen={row.split()[0]:list(map(int,row.split()[1:])) for row in txt}
    assert len(cen)==len(txt)==1751
    assert set(cen)=={s for n in (15,16) for s in independent(n)}
    preds={r['hagg']:r['pred'] for r in json.loads(Path('predictions.json').read_bytes())['all']}
    for s in cen:
        assert predictors(s)==tuple(F(preds[s][k]) for k in ['D','E'])
    T=precompute(); meta=stiffness(T); C=polys(T)
    print(meta,round(perf_counter()-start,2),flush=True)
    summary={}
    with open('intervals.csv','w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['hagg','Elo','Ehi','grad_bound','opt_loss_bound','margin_lower','Derr_lo','Derr_hi','Eerr_lo','Eerr_hi'])
        for i,(s,center) in enumerate(cen.items()):
            el,eh,G2,margin=certify_word(s,center[0],center[1:],C)
            ebox=el.union(eh)
            dlo,dhi,elo,ehi=[v for a in predictors(s) for v in (max(0,low(abs(exact(a)-ebox))),high(abs(exact(a)-ebox)))]
            record=[s,low(el),high(eh),high(G2.sqrt()),high(G2/2),low(margin),dlo,dhi,elo,ehi]
            writer.writerow(record)
            block=summary.setdefault(len(s),[])
            block.append(record)
            if i%200==0:print(i,record,round(perf_counter()-start,2),flush=True)
    result={'unit':'1e-18 for every numeric enclosure in intervals.csv and periods below',
            'flint':flint.__version__,'hessian':meta,'periods':{}}
    for n,rr in summary.items():
        best=max(rr,key=lambda r:r[8])
        item=dict(count=len(rr),max_D_error=[max(r[6] for r in rr),max(r[7] for r in rr)],
                  max_E_error=[max(r[8] for r in rr),max(r[9] for r in rr)],
                  worst=best[0],unique=all(r==best or r[9]<best[8] for r in rr),
                  grad=max(r[3] for r in rr),margin=min(r[5] for r in rr),loss=max(r[4] for r in rr),
                  max_energy_width=max(r[2]-r[1] for r in rr),
                  E_better=sum(r[9]<r[6] for r in rr),D_better=sum(r[7]<r[8] for r in rr))
        result['periods'][n]=item
        print(n,item,flush=True)
    Path('certificate.json').write_text(json.dumps(result,indent=2),encoding='ascii')
if __name__=='__main__':main()
