"""Per-system tail counts, independent integral checks and one-at-a-time influence."""
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import cumulative_trapezoid

from pilot32 import ALL,HERE,catalog,write,rows,groups
from empirical import numeric,multiply,summary
from posterior import generate

LEVELS=(-.02,0.,.02,.05,.10)


def curves(model,sample):
    archive=rows(sample/"archive_pdf.csv")
    calc=rows(model/"marginals.csv")
    read=lambda a,k:np.array([float(row[k]) for row in a])
    x=read(archive,"Gamma")
    y=read(calc,"Gamma")
    ar=np.array([read(archive,f"id{i}") for i in ALL])
    m=np.array([read(calc,f"id{i}") for i in ALL])
    s=np.array([np.interp(x,y,row) for row in m])
    return x,y,ar,m,s


def tails(root,model,sample,out):
    x,y,ar,m,th=curves(model,sample)
    meta=rows(HERE/"members.csv")
    result=[]
    densities=cumulative_trapezoid(m,y,axis=-1,initial=0)
    for i,r in enumerate(catalog(root)):
        v=numeric(root,meta[i])
        blocks=v.reshape(20,-1)
        pairs=[]
        for j in range(8):
            d=generate(r,j+730,16,proposal="uniform")
            w=d["weight"]
            pairs.append([*(w[d["gamma_log"]>=t].sum() for t in LEVELS),w.sum()])
        a=np.asarray(pairs)
        for j,k in enumerate(LEVELS):
            count=(blocks>=k).sum(axis=1)
            true=1-np.interp(k,y,densities[i])
            alt=a[:,j].sum()/a[:,-1].sum()
            se=np.std(a[:,j]/a[:,-1],ddof=1)/np.sqrt(len(pairs))
            result.append([r.i,k,len(v),count.sum(),count.sum()/len(v),
                           np.count_nonzero(count),count.min(),count.max(),true,alt,se])
    write(out/"tails.csv","pilot threshold draws at_least fraction nonempty_blocks min_block_count "
          "max_block_count model proposal proposal_se",result)
    print("max absolute tail probability difference",max(abs(r[-2]-r[-3]) for r in result))
    for r in result:
        if r[0] in (1,17,22,24) and r[1]==0:
            print(r)


def influence(model,sample,out):
    x,y,ar,m,th=curves(model,sample)
    step=.001
    record=[]
    effects=[]
    curves_out=[]
    def mid(a,ids):
        product=multiply(a,ids)
        assert product is not None
        return summary(x,step,product)[0]
    keys=["low","low_no24","high","all"]
    for key in keys:
        ids=groups()[key]
        saved=mid(ar,ids)
        integrated=mid(th,ids)
        for i in ids:
            one=ar.copy()
            one[i-1]=th[i-1]
            other=th.copy()
            other[i-1]=ar[i-1]
            omit=tuple(j for j in ids if j!=i)
            record.append([key,i,saved,integrated,mid(one,ids)-saved,integrated-mid(other,ids),
                           mid(ar,omit)-saved,mid(th,omit)-integrated])
        # Chosen after seeing the individual contrasts. Always give both orders.
        top=(1,24) if key=="low" else ((1,3) if key=="low_no24" else (17,22))
        a,b=top
        estimates=[]
        for subset in [(),(a,),(b,),top]:
            q=ar.copy()
            for i in subset:
                q[i-1]=th[i-1]
            prod=multiply(q,ids)
            z=summary(x,step,prod)
            estimates.append(z[0])
            effects.append([key," ".join(map(str,subset)) or "none",*z[:5],z[-1]])
            if key=="high":
                curves_out.append(prod/(prod.sum()*step))
        u,v,w,z=estimates
        print(key,"replacing",top,"from archive, first, second, both, full",*estimates,integrated)
        assert abs((v-u)+(z-v)-(w-u)-(z-w))<1e-11
    write(out/"influence.csv","group pilot archive integrated replace_first replace_last "
          "delete_archive delete_integrated",record)
    write(out/"two.csv","group replaced median lower_half upper_half q16 q84 gamma50",effects)
    write(out/"high_curves.csv","Gamma archive only17 only22 both",
          ([u,*v] for u,v in zip(x,np.array(curves_out).T)))


if __name__=="__main__":
    root,model,sample,out=map(Path,sys.argv[1:])
    out.mkdir(parents=True,exist_ok=True)
    influence(model,sample,out)
    tails(root,model,sample,out)
