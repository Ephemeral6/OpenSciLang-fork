"""Compare own marginal densities with the three pinned public sample vectors.
Read archive members as numerical arrays only. Do not refit from saved draws.
"""
from pathlib import Path
import csv
from hashlib import sha256
import sys

import numpy as np
from scipy.integrate import cumulative_trapezoid

from latent import save

ARCHIVE="ac9cafe9005cef951a89e4211d64184b3667318455921c0feb00db5dea03cc68"
MAPPING={"baseline":"bpl_code","geometric_deprojection":"geo_z_code",
         "geometric_rperp_exact":"geo_z"}


def read(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f))


def check(file,results,output):
    assert sha256(file.read_bytes()).hexdigest()==ARCHIVE
    a=read(results/"densities.csv")
    x=np.array([float(t["log_gamma"]) for t in a])
    assert np.all(np.diff(x)>0)
    rows=[]
    with np.load(file,allow_pickle=False) as data:
        assert set(data.files)==set(MAPPING)
        for key,case in MAPPING.items():
            draw=np.sort(data[key])
            assert draw.shape==(12000,) and np.all(np.isfinite(draw)) and draw.min()>0
            pdf=np.array([float(t[case]) for t in a])
            cdf=cumulative_trapezoid(pdf,x,initial=0.)
            assert abs(cdf[-1]-1)<1e-9
            # Both sides of each jump of the empirical CDF. This is not
            # a two-sample test as the posterior draws can be correlated.
            z=np.interp(np.log(draw),x,cdf)
            empirical=np.arange(len(draw))/len(draw)
            sup=max(np.max(abs(z-empirical)),np.max(abs(z-empirical-1/len(draw))))
            p=[.16,.50,.84]
            first=np.quantile(draw,p)
            second=np.exp(np.interp(p,cdf,x))
            rows.append([key,case,len(draw),*first,*second,*(second-first),sup])
            print(case,"published",first,"new",second,"sup",sup)
    save(output,"archive","array case n archived16 archived50 archived84 new16 new50 new84 "
         "delta16 delta50 delta84 max_cdf_difference",rows)


if __name__=="__main__":
    check(*map(Path,sys.argv[1:]))
