"""Post hoc robustness of the sector split and foreground coefficient."""
from collections import defaultdict
from pathlib import Path
import sys

import numpy as np

from board import inputs, responses, stimuli
from compare import dec, save
from fit import design, errors, fit, leave_language, tv_pair


def split(pairs, shift, symmetric=False):
    # Five sectors, four study columns each. An oriented edge is assigned
    # by its first endpoint, or in a symmetric control by the midpoint.
    groups = defaultdict(list)
    for i, (v,w,_) in enumerate(pairs):
        j = int(v[1:])-1
        if symmetric:
            d = (int(w[1:])-1-j+10)%20-10
            j = j + d/2
        groups[int((j-shift)%20//4)].append(i)
    assert len(groups)==5
    for s, indices in sorted(groups.items()):
        avoid = {v for i in indices for v in pairs[i][:2]}
        train = [i for i, (x,y,_) in enumerate(pairs) if x not in avoid and y not in avoid]
        assert len(train)>0
        yield s, np.array(train), np.array(indices)


def main(archive, root, out):
    chips, lab = inputs(root, archive)
    langs = list(responses(archive))
    values, breakdown, coeff = [], [], []
    for mode in ["exact", "listed", "expanded"]:
        pairs, ref, x, z, _, ab = stimuli(chips,lab,mode)
        target = np.array([[tv_pair(row[ref[i]],row[ref[j]])[0] for i,j,_ in pairs]
                           for idx,name,row in langs])
        for extra, xx in [("base",x), ("with_ab",np.column_stack([x,ab]))]:
            design_full = design(np.column_stack((xx,z)),np.arange(len(x)))
            slopes = np.linalg.solve(design_full.T @ design_full+np.eye(design_full.shape[1]),
                                     design_full.T @ leave_language(target).T)[-1]
            print(mode,extra,"mean, min, max slopes",slopes.mean(),min(slopes),max(slopes))
            coeff.extend([mode, extra, lang, dec(t)] for (lang,_,_),t in zip(langs,slopes))
            for sym in [False,True]:
                gains=[]
                for origin in range(4):
                    blocks = list(split(pairs,origin,sym))
                    a,b = fit(xx,z,target,[(r,h) for _,r,h in blocks])
                    e1,e2 = errors(a,b,target)
                    gain = (e1-e2).mean()
                    gains.append(gain)
                    values.append([mode,extra,int(sym),origin,dec(e1.mean()),dec(e2.mean()),
                                   dec(gain),int((e1>e2).sum())])
                    for sector, train, test in blocks:
                        m,n = errors(a[:,test],b[:,test],target[:,test])
                        breakdown.append([mode,extra,int(sym),origin,sector,len(train),len(test),
                                          dec(m.mean()),dec(n.mean()),dec((m-n).mean())])
                print("midpoint",sym,"gains",np.round(gains,7),"mean",round(np.mean(gains),7))
    save(out,"slopes.csv",["map","controls","language","foreground_per_sd"],coeff)
    save(out,"offsets.csv",["map","controls","midpoint","offset","visual","augmented","gain",
                             "improved"],values)
    save(out,"sectors.csv",["map","controls","midpoint","offset","sector","train_pairs",
                             "test_pairs","visual","augmented","gain"],breakdown)


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
