"""Compare visual-only and foreground-augmented models with fixed splits."""
import argparse
import csv
from pathlib import Path

import numpy as np

from board import inputs, responses, stimuli, topology
from fit import (errors, fit, jackknife, masks, refits, samples, score,
                 training_error, tv_pair)


def save(out,name,head,rows):
    with (out/name).open("x",encoding="utf-8",newline="") as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)


def dec(v):
    return f"{v:.10f}"


def main(archive, root, out):
    chips, lab = inputs(root,archive)
    langs = list(responses(archive))
    assert len(langs)==79
    out.mkdir(parents=True,exist_ok=False)
    save(out,"crosswalk.csv",["study_key","listed_WCS","exact_WCS","status"],
         [[key,v.archive,v.matched,v.issue] for key,v in sorted(chips.items())])
    save(out,"coverage.csv",["left","right","type","left_status","right_status"],
         [[i,j,k,chips[i].issue,chips[j].issue] for i,j,k in topology(chips)])
    all_scores, per_language, permutations, nulls = [], [], [], []
    for mode in ("exact","listed","expanded"):
        pairs,refs,x,z,de76,ab = stimuli(chips,lab,mode)
        both = np.array([[tv_pair(data[refs[a]],data[refs[b]]) for a,b,_ in pairs]
                         for i,name,data in langs])
        y,y10 = both[:,:,0],both[:,:,1]
        print(mode,len(refs),len(pairs),np.round([x[:,0].min(),x[:,0].max()],5))
        tests = [("main",x,y,None),
                 ("omit_chips",x,y,list(masks(pairs,False))),
                 ("omit_sector",x,y,list(masks(pairs,True))),
                 ("de76",np.column_stack([de76,de76**2,x[:,2:]]),y,None),
                 ("ab",np.column_stack([x,ab]),y,None),
                 ("D10",x,y10,None)]
        for variant, xx, yy, folds in tests:
            a,b = fit(xx,z,yy,folds)
            va,vb = errors(a,b,yy)
            diff = va-vb
            if folds is None:
                tr1,tr2 = training_error(a,yy),training_error(b,yy)
                se,small,big = jackknife(xx,z,yy)
                values = list(map(dec,[tr1,tr2,se,small,big]))
            else:
                values = [""]*5
            all_scores.append([mode,variant,len(pairs),len(langs),dec(va.mean()),dec(vb.mean()),
                               dec(diff.mean()),int((diff>0).sum()),*values])
            print(mode,variant,dec(diff.mean()),int((diff>0).sum()),values[2])
            for j,(lang,name,data) in enumerate(langs):
                per_language.append([mode,variant,lang,name,len(next(iter(data.values()))),
                                     dec(va[j]),dec(vb[j]),dec(diff[j])])
            if variant!="main":
                continue
            save(out,"edges_"+mode+".csv",["left","right","type","distance_stratum","mean_D",
                                           "mean_D10","mean_error_gain"],
                 [[u,v,kind,int(xx[j,0]//5),dec(y[:,j].mean()),dec(y10[:,j].mean()),
                   dec((np.abs(y[:,j]-a[:,j])-np.abs(y[:,j]-b[:,j])).mean())]
                  for j,(u,v,kind) in enumerate(pairs)])
            for kind,seed in [("distance",179),("row",2026)]:
                vals,blocks,movable = samples(x,pairs,z,chips,4999,seed,kind)
                gains = refits(x,vals,y)
                for j in [0,1,10,100,2222,4998]:
                    assert abs(gains[j]-score(x,vals[j],y))<1.e-12
                hits = int(np.sum(gains >= diff.mean()-1.e-12))
                permutations.append([mode,kind,seed,blocks,movable,hits,4999,
                                     dec((1+hits)/5000),dec(gains.mean()),
                                     *map(dec,np.quantile(gains,[.025,.975]))])
                print("permutation",permutations[-1])
                nulls.extend([mode,kind,j,dec(t)] for j,t in enumerate(gains))
    save(out,"errors.csv",["map","test","edges","languages","visual","augmented","gain",
         "improved","train_visual","train_augmented","jack_se","delete_min","delete_max"],all_scores)
    save(out,"languages.csv",["map","test","language","name","m","visual","augmented","gain"],per_language)
    save(out,"permutations.csv",["map","permutation","seed","blocks","movable","as_good","trials",
         "tail","null_mean","q025","q975"],permutations)
    save(out,"draws.csv",["map","permutation","index","gain"],nulls)


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    for k in ["archive","sources","out"]:
        p.add_argument(k,type=Path)
    args=p.parse_args()
    main(args.archive,args.sources,args.out)
