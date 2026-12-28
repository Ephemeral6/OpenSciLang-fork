"""Assemble only derived summaries. No source arrays or large caches are copied."""
from pathlib import Path
import argparse
import csv
import shutil
import numpy as np
from scipy.integrate import cumulative_trapezoid

from latent import save
from density import CASES
from published import read,check
from blocks import main as block_check


def gather(primary,drawn,lower,focus,focus_low,direct,samples,out):
    out.mkdir(parents=True,exist_ok=False)
    first=read(primary/"summary.csv")
    names=[r["case"] for r in first]
    assert tuple(names)==CASES
    reference={r["case"]:float(r["median"]) for r in first}
    records=[]
    batch_records=[]
    widths=[]
    models=[("main",primary),("sampled_mass",drawn),("smaller",lower),
            ("targeted",focus),("targeted_small",focus_low)]
    for tag,folder in models:
        s=read(folder/"summary.csv")
        raw=read(folder/"batches.csv")
        for r in s:
            code=r["case"]
            main=float(r["median"])
            vals=[x for x in raw if x["case"]==code]
            assert len(vals)==8
            estimates=[float(x["median"]) for x in vals]
            deletes=np.array([float(x["delete_median"]) for x in vals])
            err=np.sqrt(len(deletes)-1)*np.std(deletes)
            assert abs(err-float(r["se50"]))<1e-9
            records.append([tag,code,r["q16"],main,r["q84"],err,
                            min(estimates),max(estimates),np.ptp(estimates),
                            main-reference[code],r["halves_delta"]])
            batch_records.extend([tag,code,t["seed_offset"],t["q16"],t["median"],
                                  t["q84"],t["delete_median"]] for t in vals)
        widths.extend([tag,r["case"],r["log_bandwidth"],r["q16"],r["median"],r["q84"]]
                      for r in read(folder/"widths.csv"))
        dens=read(folder/"densities.csv")
        x=np.array([float(r["log_gamma"]) for r in dens])
        for r in s:
            p=np.array([float(z[r["case"]]) for z in dens])
            assert p.min()>=0
            cdf=cumulative_trapezoid(p,x,initial=0)
            assert abs(cdf[-1]-1)<1e-9
            assert abs(np.exp(np.interp(.5,cdf,x))-float(r["median"]))<1e-9
    save(out,"convergence","run case q16 median q84 median_se batch_min batch_max "
         "batch_span minus_main width2_minus_width1",records)
    save(out,"scrambles","run case seed_index q16 median q84 delete_median",batch_records)
    save(out,"kernels","run case log_width q16 median q84",widths)
    print("pooled variants and case-by-batch outcomes",len(records),len(batch_records))
    for label,path in [("densities",primary),("shifts",primary),("omissions",primary),
                       ("nuisance",primary),("direct",direct)]:
        shutil.copyfile(path/(label+".csv"),out/(label+".csv"))
    check(samples,primary,out)
    block_check(samples,out)
    # Prior sensitivity at fixed sample and the single-pair influence range.
    subset=read(out/"omissions.csv")
    for code in names:
        y=[s for s in subset if s["case"]==code]
        assert len(y)==len({x["omitted"] for x in y})==36
        ordered=sorted((float(v["median"]),v["omitted"]) for v in y)
        print(code,"range after deletion",ordered[0],ordered[-1])


if __name__=="__main__":
    p=argparse.ArgumentParser()
    for label in ("primary","drawn","lower","focus","focus_low","direct","samples","out"):
        p.add_argument(label,type=Path)
    gather(**vars(p.parse_args()))
