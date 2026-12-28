"""Pool results after checking update counts, bounds, pairing and block consistency."""
import sys
import shutil
from pathlib import Path
import numpy as np
from pilot import write,rows,BASE
from runs import CONFIGS,seeds
from refresh import proposal_seed


def vals(items,key):
    return np.array([float(v[key]) for v in items])


def target():
    # Outward envelopes from the prior audit. Allow only their shown precision.
    root=BASE/"wide-harps-53"
    s=rows(root/"sector.csv")[-1]
    u=[float(s[k])*1.e-8 for k in ("lower_times_1e8","upper_times_1e8")]
    assert .0411<=u[0]<=u[1]<=.0525
    probs=[v for v in rows(root/"bounds.csv") if v["scale"]=="8" and v["event"]=="Gamma_ge"]
    assert any(float(v["threshold"])==.088 and int(v["lower_times_1e8"])>50000000 for v in probs)
    assert any(float(v["threshold"])==.100 and int(v["upper_times_1e8"])<50000000 for v in probs)
    return (.088,.100),(.0411,.0525)


def main(base,extra,alts,tests,out):
    out.mkdir(parents=True,exist_ok=True)
    for name in ["runs","initial","transitions","trajectory"]:
        shutil.copyfile(base/(name+".csv"),out/(name+".csv"))
    for name in ["controls","balance"]:
        shutil.copyfile(tests/(name+".csv"),out/(name+".csv"))
    for name in ["extra","extra_trajectory","extra_flow"]:
        data=rows(extra/(name+".csv"))+rows(alts/(name+".csv"))
        write(out/(name+".csv")," ".join(data[0]),(v.values() for v in data))
    ctl=rows(out/"runs.csv")
    add=rows(out/"extra.csv")
    traj=rows(out/"trajectory.csv")
    addtraj=rows(out/"extra_trajectory.csv")
    assert len(ctl)==48 and len(add)==32
    seeddata=rows(out/"initial.csv")
    assert len(seeddata)==48
    for z in seeddata:
        expected=seeds(z["start"],int(z["replicate"]))
        actual=[int(z[k+"_seed"]) for k in ("initial","pilot","restart","main")]
        assert actual==expected
    table=[]
    summary=[]
    g,p=target()
    for name in CONFIGS:
        for protocol in ("continue","restart","weighted","omitted"):
            if name!="grid" and protocol=="omitted":
                continue
            more=protocol in ("weighted","omitted")
            field="corrected" if more else "restart"
            flag=str(int(protocol in ("weighted","restart")))
            use=lambda r:r["start"]==name and r[field]==flag
            group=[r for r in (add if more else ctl) if use(r)]
            assert sorted(int(x["replicate"]) for x in group)==list(range(8))
            for result in group:
                rep=int(result["replicate"])
                if more:
                    assert int(result["proposal_seed"])==proposal_seed(name,rep)
                path=[v for v in (addtraj if more else traj)
                      if use(v) and int(v["replicate"])==rep]
                assert len(path)==40 and np.array_equal(vals(path,"sweep"),np.arange(1,41)*10000)
                sample=[v for v in path if v["retained"]=="1"]
                assert sample==path[20:]
                for f in ("acceptance","acute_fraction","positive_obtuse","negative_acute",
                          "negative_obtuse","P_le_07","positive_sign","log_density_mean"):
                    assert abs(vals(sample,f).mean()-float(result[f]))<1.e-8
                for f in ["sector_changes"]+(["offered","eligible","accepted_jump","jump_changes"] if more else []):
                    assert vals(sample,f).sum()==float(result[f])
                assert abs(sum(float(result[f]) for f in
                               ("acute_fraction","positive_obtuse","negative_acute","negative_obtuse"))-1)<1.e-10
                if more:
                    assert int(result["offered"])==200000
                val=float(result["median"])
                sharp=float(result["acute_fraction"])
                table.append([name,protocol,rep,val,sharp,int(g[0]<val<g[1]),
                              int(p[0]<sharp<p[1]),float(result["P_le_07"]),int(result["sector_changes"]),
                              int(result["jump_changes"]) if more else 0])
            sel=[q for q in table if q[:2]==[name,protocol]]
            a=np.array([q[3:] for q in sel])
            core=[np.min(a[:,0]),np.median(a[:,0]),np.max(a[:,0]),
                  np.min(a[:,1]),np.median(a[:,1]),np.max(a[:,1]),
                  sum(a[:,2]),sum(a[:,3]),sum(a[:,2]*a[:,3])]
            print(name,protocol,np.round(core,6),flush=True)
            for f in ["median","acute_fraction","P_le_07","acceptance","sector_changes","walkers_moving",
                      "positive_obtuse","negative_acute","negative_obtuse"]+(
                          ["accepted_jump","jump_changes","jump_walkers"] if more else []):
                q=vals(group,f)
                summary.append([name,protocol,f,len(q),q.min(),np.median(q),q.max(),q.mean(),q.std(ddof=1)])
    # Paired differences in the retained Gamma medians and acute fractions.
    index={(r[0],r[1],r[2]):r for r in table}
    pairs=[]
    for name in CONFIGS:
        for m in range(8):
            for protocol in ("continue","weighted","omitted"):
                if (name,protocol,m) in index:
                    a=index[name,"restart",m]
                    b=index[name,protocol,m]
                    pairs.append([name,m,protocol,b[3]-a[3],b[4]-a[4]])
    write(out/"check.csv","start protocol replicate median acute_fraction median_inside acute_inside "
          "P_le_07 stretch_changes jump_changes",table)
    write(out/"summary.csv","start protocol metric n min median max mean sd",summary)
    write(out/"paired.csv","start replicate comparison median_minus_restart acute_minus_restart",pairs)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
