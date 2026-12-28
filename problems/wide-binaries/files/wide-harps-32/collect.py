"""Product and difference controls, sensitivity ranges and all comparison rows."""
from pathlib import Path
import sys
import shutil
import numpy as np
from scipy.special import ndtr

from pilot32 import groups,rows,write,contrast,summaries
from empirical import summary,multiply


def arr(q,key):
    return np.array([float(v[key]) for v in q])


def tests():
    # For independent normals, product weights add in precision and
    # differences add in variance. An average of PDFs fails this control.
    t=np.arange(-1999,2000)*.0005
    u=np.exp(-.5*((t-.1)/.06)**2)
    v=np.exp(-.5*((t+.1)/.08)**2)
    u/=np.trapz(u,t)
    v/=np.trapz(v,t)
    q=summary(t,.0005,multiply(np.array([u,v]),(1,2)))
    expected=.028
    neg=summary(t,.0005,u+v)
    diff=contrast(u,v,t)
    print("Gaussian product, incorrect mixture, difference",q[0],neg[0],diff[0])
    assert abs(q[0]-expected)<1e-6 and abs(neg[0]-expected)>.01
    assert abs(diff[0]-.2)<1e-6 and abs(diff[-2]-ndtr(-2.))<1e-5
    assert multiply(np.array([[1.,1.,0.],[0.,0.,1.]]),(1,2)) is None
    return [["gaussian_product",q[0],expected],["wrong_mixture",neg[0],expected],
            ["gaussian_difference",diff[0],.2],["probability",diff[-2],ndtr(-2.)]]


def main(model,sample,verify,checks,out):
    out.mkdir(parents=True,exist_ok=True)
    write(out/"controls.csv","test measured target",tests())
    joint=[r for r in rows(model/"joint.csv") if r["method"]=="axis"]
    sel={r["group"]:r for r in joint}
    other={r["group"]:r for r in rows(verify/"verify.csv")}
    arc=rows(sample/"variants.csv")
    blocks=rows(sample/"segments.csv")
    est={r["group"]:r for r in arc if float(r["step"])==.001 and r["shifted"]=="0"
         and float(r["width"])==.0025}
    assert len(arc)==len(groups())*60 and len(est)==len(groups())
    results=[]
    stats=[]
    for k,idx in groups().items():
        z,b,c=est[k],sel[k],other[k]
        fields="median lower_half upper_half q16 q84".split()
        results.append([k,len(idx),*[v[h] for v in (z,b) for h in fields],
                        float(b["median"])-float(z["median"]),c["median"],
                        float(c["median"])-float(b["median"])])
        for kind,table in [("grids",arc),("fine_grids",arc),("single",blocks),("delete",blocks)]:
            q=[r for r in table if r["group"]==k and r.get("part",kind)==kind]
            if kind=="fine_grids":
                q=[r for r in q if float(r["step"])<=.005 and float(r["width"])<=.005]
            med=arr([r for r in q if r["median"]],"median")
            stats.append([k,kind,len(q),len(med),len(q)-len(med),*np.percentile(med,[0,50,100])])
    print("max absolute difference independent grid medians",max(abs(r[-1]) for r in results))
    write(out/"summary.csv","group n archive50 archive_minus archive_plus archive16 archive84 "
          "integral50 integral_minus integral_plus integral16 integral84 shift other50 check_diff",results)
    write(out/"stability.csv","group type total defined empty min median max",stats)
    archived={r["group"]:r for r in rows(sample/"differences.csv")}
    summary_diff=[]
    for k,a in archived.items():
        m=sel[k+"_minus_high"]
        summary_diff.append([k,*[r[t] for r in (a,m) for t in ("q16","median","q84","prob_below_zero")]])
    write(out/"contrasts.csv","low_subset archive16 archive50 archive84 archive_le0 "
          "integrated16 integrated50 integrated84 integrated_le0",summary_diff)
    archive=rows(sample/"archive_individual.csv")
    direct=rows(verify/"accelerations.csv")
    units=[q for q in rows(model/"single.csv") if q["method"]=="axis"]
    assert len(archive)==len(units)==len(direct)==32
    single=[]
    for a,m,c in zip(archive,units,direct):
        assert a["pilot"]==m["id"]==c["pilot"]
        delta=float(m["median"])-float(a["median"])
        single.append([a["pilot"],a["low"],a["median"],m["median"],c["median"],delta,
                       float(m["median"])-float(c["median"])])
    d=np.abs([r[-2] for r in single])
    print("archive gaps median and max",np.median(d),d.max(),"over .05",np.flatnonzero(d>.05)+1,
          "independent check",max(abs(r[-1]) for r in single))
    write(out/"per_pair.csv","pilot low archive50 model50 alternative50 model_minus_archive "
          "model_minus_alternative",single)
    # Reconstruct products directly from the rounded output columns.
    m=rows(model/"marginals.csv")
    x=arr(m,"Gamma")
    b=rows(sample/"archive_pdf.csv")
    y=arr(b,"Gamma")
    for k,ids in groups().items():
        p=np.prod([arr(m,f"id{j}") for j in ids],axis=0)
        p/=np.trapz(p,x)
        assert abs(summaries(p,x)[0]-float(sel[k]["median"]))<1e-9
        q=np.prod([arr(b,f"id{j}") for j in ids],axis=0)
        assert abs(summary(y,.001,q)[0]-float(est[k]["median"]))<1e-9
    for folder,tags in [(model,"single joint systems nets marginals combined"),
                        (sample,"archive_pdf archive_curves archive_individual variants segments"),
                        (verify,"verify accelerations verify_curves"),
                        (checks,"tails influence two high_curves bounds")]:
        for name in tags.split():
            shutil.copyfile(folder/(name+".csv"),out/(name+".csv"))


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
