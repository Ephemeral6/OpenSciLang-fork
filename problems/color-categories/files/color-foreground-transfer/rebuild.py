"""Recheck distances, matching, language folds and permutation gains independently."""
from collections import Counter, defaultdict
from itertools import combinations
from math import atan2, cos, degrees, exp, hypot, radians, sin, sqrt
from pathlib import Path
import csv
import sys

import numpy as np
from skimage.color import deltaE_ciede2000

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"color-grid-coupling"))
from audit import independent
from fit import samples, tv_pair
from board import inputs


def de00(one,two):
    # Scalar CIEDE2000 implementation, unit weights, following Sharma et al.
    l1,a1,b1 = one
    l2,a2,b2 = two
    c = (hypot(a1,b1)+hypot(a2,b2))/2
    adjust = 1.5-.5*sqrt(c**7/(c**7+25**7))
    a1 *= adjust
    a2 *= adjust
    c1,c2 = hypot(a1,b1),hypot(a2,b2)
    h1,h2 = (degrees(atan2(b,a))%360 for a,b in ((a1,b1),(a2,b2)))
    dh = h2-h1
    hm = (h1+h2)/2
    if c1*c2==0:
        dh,hm = 0,h1+h2
    elif abs(dh)>180:
        dh += 360 if dh<0 else -360
        hm = (hm+180)%360
    c = (c1+c2)/2
    t = (1-.17*cos(radians(hm-30))+.24*cos(radians(2*hm))+
         .32*cos(radians(3*hm+6))-.20*cos(radians(4*hm-63)))
    r = -2*sqrt(c**7/(c**7+25**7))*sin(radians(60*exp(-((hm-275)/25)**2)))
    z = ((l1+l2)/2-50)**2
    L = (l2-l1)/(1+.015*z/sqrt(20+z))
    C = (c2-c1)/(1+.045*c)
    H = 2*sqrt(c1*c2)*sin(radians(dh/2))/(1+.015*c*t)
    return sqrt(L**2+C**2+H**2+r*C*H)


def controls():
    # First reference pair from Sharma, Wu & Dalal, Color Res Appl 30 (2005).
    a,b = (50.,2.6772,-79.7751),(50.,0.,-82.7485)
    assert abs(de00(a,b)-2.0425)<.00005 and de00(a,a)==0
    for left, right in [("AAABBBCCCDE","ABBBABCCCDD"),("A"*12, "B"*12),
                        ("BA"*6,"AB"*6),("ABAABBCBACDA","DACABCBBBBAB")]:
        raw, balanced = tv_pair(left,right)
        def gap(ids):
            m=Counter(left[j] for j in ids)
            n=Counter(right[j] for j in ids)
            return 1-sum((m&n).values())/len(ids)
        assert abs(gap(range(len(left)))-raw)<1e-12
        assert abs(np.mean([gap(t) for t in combinations(range(len(left)),10)])-balanced)<1e-12
    xx = np.arange(36.).reshape(12,3)
    yy = np.array([[.1,.7]*6]*4)
    constant, z = np.zeros((12,2)), np.array([0.,1.]*6)
    assert np.allclose(direct(xx,yy),direct(np.column_stack((xx,np.ones(12))),yy))
    assert abs(direct(constant,yy).mean()-.3)<1e-12
    assert direct(np.column_stack((constant,z)), yy).mean() < .04


def direct(x, y, blocks=None):
    # Explicit deletion, ridge as appended pseudo-observations. No intercept penalty.
    n,p = y.shape
    if blocks is None:
        blocks=[(np.arange(p),np.arange(p))]
    preds = np.full(y.shape,np.nan)
    train = np.vstack([np.delete(y,j,axis=0).mean(axis=0) for j in range(n)])
    for take, test in blocks:
        a = x[take]
        mean = a.mean(axis=0)
        ss = a.std(axis=0)
        ss[ss<1.e-12]=np.inf
        X = np.column_stack([np.ones(p),(x-mean)/ss])
        mat = np.vstack([X[take],np.eye(X.shape[1])[1:]])
        truth = np.vstack([train[:,take].T,np.zeros((x.shape[1],n))])
        coeff = np.linalg.lstsq(mat,truth,rcond=None)[0]
        preds[:,test]=(X[test] @ coeff).T
    return np.mean(abs(y-np.clip(preds,0,1)),axis=1)


def read(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def check(archive, root, out):
    controls()
    chips,lab = inputs(root,archive)
    # Independent full-name join by formatted string (no coordinate imputation).
    with (root/"cnum-vhcm-lab-new.txt").open(encoding="utf-8") as f:
        table = list(csv.DictReader(f,delimiter="\t"))
    names = defaultdict(list)
    for r in table:
        if r["H"]!="0":
            names[r["MunH"].replace(".00","")+r["MunV"]+"/"+r["C"]].append(r["V"]+r["H"])
    raw = {t["Our code"]:t for t in read(root/"Munsell_WCS_codes.csv")}
    fg = {}
    for r in read(root/"foreground_background_pixels.csv"):
        k = r["grid_location"]
        n = names[raw[k]["OtHer code"]]
        assert chips[k].matched==(n[0] if len(n)==1 else "")
        f,b=int(r["foreground"]),int(r["background"])
        if b+f>0:
            fg[k]=(f+1)/(f+b+2)
    cohort={}
    for lang,relax,_,_,answers in independent(archive):
        if relax or len(answers)<10:
            continue
        cohort[lang]={chr(66+i//40)+str(i%40+1):Counter(col)
                      for i,col in enumerate(zip(*answers))}
    assert len(cohort)==79
    saved = {(r["map"],r["test"],int(r["language"])):r for r in read(out/"languages.csv")}
    all_pairs = set()
    for a,b in combinations(chips,2):
        d = abs(int(a[1:])-int(b[1:]))
        if (abs(ord(a[0])-ord(b[0])),min(d,20-d)) in [(0,2),(1,1)]:
            all_pairs.add(frozenset([a,b]))
    assert len(all_pairs)==220
    for mode in ("exact","listed","expanded"):
        rows = read(out/("edges_"+mode+".csv"))
        pairs = [(r["left"],r["right"],r["type"]) for r in rows]
        keep = {k for k in fg if mode=="expanded" or chips[k].matched}
        assert {frozenset(p[:2]) for p in pairs}=={p for p in all_pairs if p<=keep}
        pairs2 = [(chips[i].matched,chips[j].matched) if mode=="exact" else
                  (raw[i]["WCS"],raw[j]["WCS"]) for i,j,_ in pairs]
        features, z = [], []
        for (i,j,_),(p,q) in zip(pairs,pairs2):
            l,r = lab[p],lab[q]
            d = de00(l,r)
            assert abs(d-deltaE_ciede2000(np.array(l),np.array(r)))<1e-10
            assert abs(d-de00(r,l))<1e-11
            cl,cr = hypot(*l[1:]),hypot(*r[1:])
            features.append([d,d*d,(l[0]+r[0])/2,abs(l[0]-r[0]),(cl+cr)/2,abs(cl-cr)])
            z.append((fg[i]+fg[j])/2)
        xx, zz = np.array(features), np.array(z)
        # Check fractional agreement by maximal equal counts instead of net flows.
        y = np.array([[1-sum((t[p]&t[q]).values())/sum(t[p].values()) for p,q in pairs2]
                      for _,t in sorted(cohort.items())])
        assert np.allclose(y.mean(axis=0),[float(r["mean_D"]) for r in rows],rtol=0,atol=5.01e-11)
        for variant in ["main","omit_chips","omit_sector"]:
            groups = defaultdict(list)
            for i,(u,_,_) in enumerate(pairs):
                groups[i if variant=="omit_chips" else (int(u[1:])-1)//4].append(i)
            split = []
            for g in groups.values():
                touched = {a for i in g for a in pairs[i][:2]}
                train = [i for i,t in enumerate(pairs) if not set(t[:2]) & touched]
                split.append((train,g))
            folds = None if variant=="main" else split
            base = direct(xx,y,folds)
            full = direct(np.column_stack([xx,zz]),y,folds)
            for i,k in enumerate(sorted(cohort)):
                s=saved[mode,variant,k]
                assert max(abs(base[i]-float(s["visual"])),abs(full[i]-float(s["augmented"]))) <5.01e-11
            if variant=="main":
                reference = base.mean()
        xab = np.array([[(lab[p][1]+lab[q][1])/2,(lab[p][2]+lab[q][2])/2] for p,q in pairs2])
        for version in (xx,np.column_stack((xx,xab))):
            A = np.column_stack((np.ones(len(z)),version))
            pred = A @ np.linalg.lstsq(A,zz,rcond=None)[0]
            print(mode,version.shape[1],"foreground R2",1-np.var(pred-zz)/np.var(zz))
        for kind,seed in [("distance",179),("row",2026)]:
            vals,_,_=samples(xx,pairs,zz,chips,4999,seed,kind)
            saved_gains = [float(r["gain"]) for r in read(out/"draws.csv")
                           if (r["map"],r["permutation"])==(mode,kind)]
            assert len(saved_gains)==len(vals)
            for i in [4,13,44,125,231,811,1685,3551,4890]:
                score=reference-direct(np.column_stack((xx,vals[i])),y).mean()
                assert abs(score-saved_gains[i])<5.01e-11
    print("CIEDE2000, TV means, 711 held-out language comparisons and 54 permutation refits OK")


if __name__=="__main__":
    check(*map(Path,sys.argv[1:]))
