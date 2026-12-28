"""Verify selected moving windows and the complete single-ring scores independently."""
from pathlib import Path
import sys
import numpy as np
from lines import basis, save, ORDER, SIZES, LENGTHS, read, BASE


def direct(v,q,alpha):
    # Use scalar inner products rather than differences of the arrays.
    s = np.sum(abs(v)**2)
    observed = np.sum(abs(q)**2,axis=(0,2))
    projection = np.einsum("ik,ijk->j",v.conjugate(),q).real
    return sum(observed-2*alpha*projection+s*alpha**2)/sum(observed)


def main(cache, parts, out):
    reference = read(out/"scores.csv")
    checks, filters, arc = [], [], []
    for c,n in zip(ORDER,SIZES):
        _,B,_ = basis(cache,c)
        with np.load(parts/(c+".npz"),allow_pickle=False) as f:
            V,Q = f["v"], f["q"]
        for k in (4,8,16):
            v,q = V[:,:k],Q[:,:,:k]
            r = next(row for row in reference if row["case"]==c and int(row["K"])==k)
            for model in ("height","full","amp_only","reverse"):
                b = B[model]
                v1 = direct(v,q,b)
                gap = abs(v1-float(r[model]))
                assert gap < 1e-12
                checks.append(dict(case=c,K=k,model=model,direct=v1,gap=gap))
            for i,L in enumerate(LENGTHS):
                f = q[:,i:i+1]
                filt = {m:direct(v,f,B[m][i:i+1]) for m in ("height","full","amp_only","reverse")}
                filters.append(dict(case=c,K=k,L=L,**filt))
            if k==4:
                # Disjoint blocks, evaluated in physical space with
                # a separate sum per component. Distinguish local and pooled rates.
                m = n//128
                for width in (m, n//8, n//2):
                    means = [z.reshape(n//width,width,*z.shape[1:]).mean(axis=1) for z in (v,q)]
                    value = direct(*means,B["full"])
                    arc.append(dict(case=c, length_R=15*width/n, blocks=n//width,
                                    nonoverlap=value))
    save(out/"checks.csv",checks)
    save(out/"filters.csv",filters)
    save(out/"nonoverlap.csv",arc)
    print("maximum discrepancy", max(x["gap"] for x in checks))


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
