"""Finite-speaker correction for the eight-edge WCS contrasts.

Uses only the existing screened reader and perimeter transform. Public
outputs aggregate windows and languages, with no speaker-level codes.
"""
from dataclasses import dataclass
from pathlib import Path
import csv
import sys
import numpy as np
from reallocation import exhaustive,shuffle

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"color-perimeter"))
from frame import (Board,prepare,donor_groups,AREAS,save,balanced,averaged,risk,
                   sources,maps,pair_predictions)
from inputs import screen
from moments import incident,overlap


@dataclass
class Stats:
    item:object
    mean:np.ndarray
    q0:np.ndarray
    s5:np.ndarray
    values:dict


def compute(people,V,board):
    groups=donor_groups(people)
    store=[]
    for g,targets in groups.items():
        data=board.inputs(V,sources(people,g))
        back,plus=board.design(data)
        op=[list(maps(x,board.blocks())) for x in (back,plus)]
        for p in targets:
            B=board.items(p).B
            H=incident(p.n)
            BH=B@H
            bb=overlap(B,B,H,BH,BH)
            s5=averaged(bb,5)
            assert np.all(s5-B.mean(axis=1)**2>=-1.e-13)
            fields={}
            for k,U in zip(("F","P"),op):
                pred=pair_predictions(U,B)
                aa,_,ab=balanced(pred,B,p.n)
                raw=risk(aa,bb,ab,5,5)
                corrected=averaged(aa,5)-2*ab[0]+bb[0]
                for t in (2,5,p.n-5):
                    v=risk(aa,bb,ab,5,t)-(averaged(bb,t)-bb[0])
                    assert abs(v-corrected).max()<1.e-13
                fields[k]=raw
            store.append(Stats(p,B.mean(axis=1),bb[0],s5,fields))
    return store


def donor_weights(labels):
    g=sorted(set(labels))
    return np.array([[0. if a==b else 1/((len(g)-1)*labels.count(b))
                      for b in labels] for a in labels])


def energy(stats,mask):
    labels=[s.item.area for s in stats]
    M=np.array([s.mean[mask] for s in stats])
    S=np.array([s.q0[mask].mean() for s in stats])
    raw=np.array([s.s5[mask].mean() for s in stats])
    F=np.array([s.values["F"][mask].mean() for s in stats])
    P=np.array([s.values["P"][mask].mean() for s in stats])
    empirical=M @ M.T/M.shape[1]
    K=(empirical+empirical.T)/2
    donor_error=K.diagonal().copy()-S
    np.fill_diagonal(K,S)
    n=len(K)
    E=S.mean()
    common=K.mean()
    between,ref,sd=shuffle(K,labels)
    within=E-common-between
    W=donor_weights(labels)
    assert max(abs(W.sum(axis=1)-1))<2.e-15
    Z=W@M
    unadjusted=raw+np.mean(Z**2-2*Z*M,axis=1)
    test_noise=raw-S
    corrected=unadjusted-test_noise
    pop=corrected-(W**2)@donor_error
    contrast=np.eye(n)-W
    want=np.einsum("ij,ij->i",contrast@K,contrast)
    np.testing.assert_allclose(pop,want,rtol=0,atol=3.e-14)
    gap=raw-unadjusted
    if E==0 or unadjusted.mean()==0:
        raise ArithmeticError("denominator vanishes")
    out=dict(languages=n,windows=int(mask.sum()),signal=E,common=common,
             regional=between,within=within,common_fraction=common/E,
             regional_fraction=between/E,within_fraction=within/E,
             ref_mean=ref,ref_sd=sd,standardized=(between-ref)/sd if sd>1.e-18 else "",
             test_noise=test_noise.mean(),zero=raw.mean(),F=F.mean(),P=P.mean(),
             direct=unadjusted.mean(),direct_noise_share=test_noise.mean()/unadjusted.mean(),
             F_corrected=(F-test_noise).mean(),P_corrected=(P-test_noise).mean(),
             target_corrected=corrected.mean(),both_corrected=pop.mean(),
             direct_gain=gap.mean(),fraction_gain=gap.mean()/E,
             full_panel_gain=(S-pop).mean()/E,
             negative_signal=int((S<0).sum()),negative_loss=int((corrected<0).sum()))
    detail=[dict(code=s.item.code,language=s.item.name,area=s.item.area,n=s.item.n,
                 s5=raw[i],q0=S[i],noise=test_noise[i],panel_noise=donor_error[i],
                 direct=unadjusted[i],target_corrected=corrected[i],both_corrected=pop[i],
                 F=F[i],P=P[i],F_corrected=F[i]-test_noise[i],P_corrected=P[i]-test_noise[i])
            for i,s in enumerate(stats)]
    return out,detail,K


def previous(here,detail):
    with (here/"languages.csv").open(encoding="utf8") as f:
        rows={int(r["code"]):r for r in csv.DictReader(f)}
    maximum=0.
    for r in detail:
        for x,y in (("s5","zero"),("direct","direct"),("F","base"),("P","plus")):
            maximum=max(maximum,abs(r[x]-float(rows[r["code"]][y])))
    print("max discrepancy with earlier predictions",maximum)
    assert maximum<5.e-14


def run(files,prior,out):
    save(out,"permutations",exhaustive())
    people,V=prepare(*files)
    b=Board()
    masks={"full":b.row>=0,"middle":(b.row>=1)&(b.row<=4),
           "light":b.row==0,"dark":b.row==5}
    data=compute(people,V,b)
    records=[]
    details=[]
    separate=[]
    for name,mask in masks.items():
        a,detail,K=energy(data,mask)
        print(name,a,flush=True)
        if name=="full":
            previous(prior,detail)
        records.append(dict(domain=name,**a))
        details.extend([dict(domain=name,**r) for r in detail])
        areas=[s.item.area for s in data]
        for g in AREAS:
            row=np.array([v==g for v in areas])
            for h in AREAS:
                col=np.array([v==h for v in areas])
                separate.append(dict(domain=name,first=g,second=h,
                                     product=K[np.ix_(row,col)].mean()))
    save(out,"signal",records)
    save(out,"language",details)
    save(out,"blocks",separate)
    # Do not reuse regressions in a screen. Refit both and change the donors.
    kept=screen(people)
    filtered=compute(kept,V,b)
    alt=[]
    for name,mask in masks.items():
        r,_,_=energy(filtered,mask)
        alt.append(dict(domain=name,**r))
    save(out,"screen",alt)
    # In deletions recompute all weights and the donor fields. No F or P
    # results are reported from these runs because they would require refitting.
    drops=[]
    for drop in data:
        rest=[s for s in data if s.item.code!=drop.item.code]
        for name in masks:
            r,_,_=energy(rest,masks[name])
            cols=("common_fraction","regional_fraction","fraction_gain",
                  "direct_noise_share","direct_gain","standardized","signal")
            drops.append(dict(omitted=drop.item.code,domain=name,
                              **{k:r[k] for k in cols}))
    save(out,"omissions",drops)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertion checks")
    run([Path(k) for k in sys.argv[1:4]],Path(sys.argv[4]),Path(sys.argv[5]))
