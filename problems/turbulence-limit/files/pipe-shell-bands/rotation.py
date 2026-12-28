"""Conditional rotations acting on groups of transverse Fourier modes."""
from pathlib import Path
import sys

import numpy as np
from split import ORDER, SIZES, grouping, holm, power, save, theory


def simulate(x, n, reps, seed):
    # Fix the zero band. An overall shift leaves both power sums unchanged.
    lut = np.exp(-2j*np.pi/n*np.outer(np.arange(n),np.arange(1,len(x[0])+1)))
    generator = np.random.Generator(np.random.PCG64(seed))
    block = min(512, max(8, (1 << 17)//len(x)))
    sims = np.empty((reps,2))
    for i in range(0, reps, block):
        j = min(i+block, reps)
        index = generator.integers(n, size=(j-i,len(x)-1),dtype=np.int32)
        waves = lut[index]
        waves *= x[None,1:,:]
        pooled = np.sum(waves, axis=1)
        sims[i:j,0] = np.sum(abs(pooled)**2,axis=1)
        sims[i:j,1] = np.sum(abs(pooled+x[0])**2,axis=1)
    return sims


def main(out):
    rows = []
    with np.load(out/"primary.npz", allow_pickle=False) as data:
        for i, (case,n) in enumerate(zip(ORDER,SIZES)):
            for j, axis in enumerate(("theta","z")):
                for h, (kind, reps) in enumerate((("dyadic",16383),("individual",8191))):
                    seed = 230701+100*i+10*j+h
                    d = data[case+"_"+axis]
                    pool = grouping(d,kind)
                    samples = simulate(pool,n,reps,seed)
                    for include in (0,1):
                        values = samples[:,include]
                        x = pool if include else pool[1:]
                        m, v = theory(x)
                        obs = power(x.sum(axis=0))
                        tail = int(np.sum(values >= obs-1e-12*m))
                        rows.append(dict(case=case, axis=axis, kind=kind, include_zero=include,
                                         groups=len(x), seed=seed, reps=reps,
                                         power=obs, expected=m, variance=v, ratio=obs/m,
                                         sample_mean=values.mean(), sample_var=values.var(ddof=1),
                                         mean_se=(values.mean()-m)/np.sqrt(v/reps),
                                         q05=np.quantile(values,.05), q95=np.quantile(values,.95),
                                         above=tail, p=(tail+1)/(reps+1)))
                    print(case, axis, kind, [(round(r["ratio"],3), r["above"]) for r in rows[-2:]], flush=True)
    adj = holm([r["p"] for r in rows])
    for p, r in zip(adj, rows):
        r["holm48"] = p
    print("max absolute MC mean discrepancy in MC standard errors", max(abs(r["mean_se"]) for r in rows))
    save(out/"shifts.csv", rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
