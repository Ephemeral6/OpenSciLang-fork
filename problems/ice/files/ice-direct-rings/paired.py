"""Compare paired relaxations; the previous endpoints are used only here."""
from pathlib import Path
import sys,csv
import numpy as np
from rings import inputs,edges,load,write_csv
from modes import frames
from statistics import median


def rms(a,b):
    p=a[:,0]-a[:,0].mean(axis=0)
    q=b[:,0]-b[:,0].mean(axis=0)
    U,D,Vt=np.linalg.svd(p.T@q)
    R=U @ np.diag([1.,1.,np.sign(np.linalg.det(U@Vt))]) @ Vt
    shift=np.sum((p @ R - q)**2,axis=1)
    return float(np.sqrt(shift.mean())),float(np.sqrt(shift.max()))


def read(p):
    with p.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def compare(root,source,details,out):
    inputs0={name:load(path) for name,path in inputs(root).items()}
    previous=root/'20261226-174410-ephemeral6-4ec5'
    starts={r["tag"]:r for r in read(source/"inputs.csv")}
    geometries=dict(frames(source/"end.xyz"))
    v={r['trial']:r for r in read(details/'verified.csv')}
    data={r['trial']:r for r in read(source/'trials.csv')}
    modes={r['trial']:r for r in read(source/"modes.csv")}
    assert len(geometries)==len(v)==len(data)
    rows=[]
    for key,t in v.items():
        if t['mode']!="direct":
            continue
        tag=t["tag"]
        name=key[:-7]
        fixed=name+"-fixed"
        free=name+"-released"
        delta=float(t["delta"])
        payment=float(v[fixed]["delta"])
        x=geometries[key]
        move,peak=rms(x,inputs0[tag])
        gain=payment-delta
        if free in v:
            diff=float(v[free]["delta"])-delta
            same=int(set(edges(x))==set(edges(geometries[free])))
            match=int(v[free]["final"]==t["final"])
        else:
            diff=same=match=""
        former={"90i":"tip4p-n90-ice.xyz","140d":"tip4p-n140-noice.xyz"}
        target_equal=0
        prior_rms=""
        if tag in former:
            old=load(previous/former[tag])
            target_equal=int(set(edges(x))==set(edges(old)))
            if target_equal:
                prior_rms=rms(x,old)[0]
        rows.append(dict(trial=key,tag=tag,k=t["k"],changed=delta,
                         fixed=payment,difference=gain,oxygen_rms=move,oxygen_peak=peak,
                         core_sites=t["core_sites"],new_core=t["final"],exact=t['exact'],
                         accepted=int(t['lower']=="1" and t["category_retained"]=="1"),
                         released_minus_direct=diff,same_edges=same,same_core_size=match,
                         previous_O_rms=prior_rms,min_eigenvalue=modes[key]["lowest"]))
    write_csv(out/"paired.csv",rows)
    paired=[r for r in rows if r["k"]=="6"]
    print("paired",len(paired),"max difference",max(abs(r["released_minus_direct"]) for r in paired),
          "graphs",sum(r["same_edges"] for r in paired),"core sizes",sum(r["same_core_size"] for r in paired))
    print("matched to previous",[(r["trial"],r["previous_O_rms"]) for r in rows if r["previous_O_rms"]!=""])
    for tag in starts:
        group=[r for r in rows if r["tag"]==tag]
        good=[r for r in group if r["accepted"]]
        print(tag,len(good),min([0]+[r["changed"] for r in good]),
              "six sites",sum(r["k"]=="6" and r["core_sites"]=="6" for r in group))
    print("worst mode",min(float(r['lowest']) for r in modes.values()))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    compare(*map(Path,sys.argv[1:5]))
