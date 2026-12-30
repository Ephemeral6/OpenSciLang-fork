"""Certify near-ideal branch minima, in integer units of 1e-18."""
from bound import certify_word,precompute,stiffness,independent,polys,low,high
from models import *
from time import perf_counter
def main():
    start=perf_counter()
    centers=[line.split() for line in Path('centers.txt').read_text().splitlines()]
    table=read('predictions.json')['all']
    assert len({r[0] for r in centers})==len(table)==len(centers)==5940
    assert {r[0] for r in centers}=={s for n in (17,18) for s in independent(n)}
    T=precompute();meta=stiffness(T);c=polys(T)
    out=[]
    print(meta,flush=True)
    with open('intervals.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['hagg','Elo','Ehi','grad_bound','loss_bound','margin'])
        for i,(r,pr) in enumerate(zip(centers,table)):
            s=r[0];assert s==pr['hagg']
            el,eh,g2,m=certify_word(s,int(r[1]),list(map(int,r[2:])),c)
            z=[low(el),high(eh),high(g2.sqrt()),high(g2/2),low(m)]
            w.writerow([s,*z]);out.append(z)
            if i%300==0:f.flush();print(i,s,z,round(perf_counter()-start,2),flush=True)
    result=dict(unit='1e-18',hessian=meta,max_width=max(x[1]-x[0] for x in out),
          max_grad=max(x[2] for x in out),max_loss=max(x[3] for x in out),min_margin=min(x[4] for x in out))
    print(result)
    Path('finite.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':main()
