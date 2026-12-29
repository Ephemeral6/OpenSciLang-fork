"""Summaries of finite disjoint panel censuses. All rate comparisons use rationals."""
import csv
from collections import Counter
from fractions import Fraction as F
from itertools import groupby
from math import comb
from pathlib import Path
from statistics import mean,median
import sys

LABELS=("edge","ring","both")
REGIONS=("AF","AP","NC","SA")


def read(path):
    with path.open(encoding="utf-8") as file:
        return list(csv.DictReader(file))


def save(folder,name,data):
    assert data
    folder.mkdir(exist_ok=True,parents=True)
    with (folder/(name+".csv")).open("w",encoding="utf8",newline="") as file:
        w=csv.DictWriter(file,list(data[0]),lineterminator="\n")
        w.writeheader()
        for row in data:
            assert row.keys()==data[0].keys()
            w.writerow({k:(format(float(v),".14g") if isinstance(v,(float,F)) else v)
                        for k,v in row.items()})


def source(folder,t):
    data={}
    for row in read(folder/f"t{t}.csv"):
        r={k:(v if k in ("language","area") else int(v)) for k,v in row.items()}
        n,m=r["n"],r["m"]
        z=(r["id"],m)
        assert r["t"]==t and z not in data and 2<=m<=n-t
        assert r["tests"]==comb(n,t)
        assert r["splits"]==comb(n,m)*comb(n-m,t)
        assert 0<=r["both"]<=min(r["edge"],r["ring"]) and r["edge"]+r["ring"]-r["both"]<=r["splits"]
        if m==2:
            assert all(r[k]==0 for k in ("retained","trials","lost","new"))
        else:
            p=data[(r["id"],m-1)]
            assert r["trials"]==r["splits"]*m==p["splits"]*(n-t-m+1)
            assert r["lost"]+r["retained"]==p["both"]*(n-t-m+1)
            assert r["new"]+r["retained"]==r["both"]*m
            assert r["trials"]>=r["new"]+r["lost"]+r["retained"]
        data[z]=r
    keys={k for k,m in data}
    assert len(keys)==79
    for k in keys:
        high=data[k,2]["n"]-t
        assert all((k,m) in data for m in range(2,high+1))
    return data


def probability(r,key="both"):
    return F(r[key],r["splits"])


def band(r):
    return F(r["near_edge"]+r["near_ring"],r["splits"])


def keydata(r):
    return {k:r[k] for k in ("id","language","area","n","t")}


def single_language(data,expected):
    for i,base in [(i,r) for (i,m),r in data.items() if m==2]:
        runs=[data[i,m] for m in range(2,base["n"]-base["t"]+1)]
        edge=ring=neg=robust=any_lost=pos_neg=0
        details=[]
        worst=F(1)
        for before,r in zip(runs,runs[1:]):
            k=r["m"]
            lo,hi=expected[i,k-1],expected[i,k]
            assert all(hi[f]>lo[f] for f in LABELS[:2])
            edge+=int(probability(r,"edge")<probability(before,"edge"))
            ring+=int(probability(r,"ring")<probability(before,"ring"))
            decrease=probability(r)-probability(before)
            assert decrease==F(r["new"]-r["lost"],r["trials"])
            worst=min(worst,decrease)
            any_lost+=int(r["lost"]>0)
            if decrease>=0:
                continue
            neg+=1
            bounds=band(r)+band(before)
            robust+=int(-decrease>bounds)
            start=lo["signs"]
            end=hi["signs"]
            pos_neg+=int(start==end=="++")
            details.append(dict(**keydata(r),m0=k-1,m1=k,
                      previous=probability(before),current=probability(r),difference=decrease,
                      lost=F(r["lost"],r["trials"]),new=F(r["new"],r["trials"]),
                      uncertainty=bounds,clear=int(-decrease>bounds),start=start,end=end,
                      edge0=lo["edge"],edge1=hi["edge"],ring0=lo["ring"],ring1=hi["ring"]))
        brief=dict(**keydata(base),steps=len(runs)-1,edge_down=edge,ring_down=ring,both_down=neg,
                   clear_down=robust,with_gain=pos_neg,with_loss=any_lost,
                   minimum_change=worst,start=probability(runs[0]),end=probability(runs[-1]))
        yield brief,details


def summarize(data,t,group,cutoff,area="all"):
    byid=[x for (i,m),x in data.items() if m==2 and x["n"]>=cutoff and
          (area=="all" or x["area"]==area)]
    for m in range(2,cutoff-t+1):
        part=[data[x["id"],m] for x in byid]
        res=dict(t=t,group=group,cutoff=cutoff,area=area,m=m,languages=len(part))
        for label in LABELS:
            res[label]=mean(probability(x,label) for x in part)
        res["median"]=median(probability(x) for x in part)
        res["majority"]=sum(probability(x)>F(1,2) for x in part)
        res["ambiguity"]=mean(band(x) for x in part)
        res["split_weighted"]=F(sum(x["both"] for x in part),sum(x["splits"] for x in part))
        defaults=dict(lost="",new="",change="",turnover="",win_cases="",loss_if_win="",
                      loss_pooled="",nonwin_cases="",new_if_not="",new_pooled="",
                      down="",unchanged="",up="",with_loss="",with_new="",certain_loss="")
        res.update(defaults)
        if m>2:
            rate=lambda k:mean(F(x[k],x["trials"]) for x in part)
            lost,gain=rate("lost"),rate("new")
            retained=rate("retained")
            s=[F(x["lost"],x["lost"]+x["retained"]) for x in part if x["lost"]+x["retained"]]
            y=[F(x["new"],x["trials"]-x["retained"]-x["lost"]) for x in part
               if x["retained"]+x["lost"]<x["trials"]]
            assert retained+lost==last and retained+gain==res["both"]
            changes=[x["new"]-x["lost"] for x in part]
            possible=[F(x["lost"],x["trials"])-band(x)-band(data[x["id"],m-1]) for x in part]
            res.update(lost=lost,new=gain,change=gain-lost,turnover=lost+gain,
                       win_cases=len(s),loss_if_win=mean(s) if s else "",
                       loss_pooled=lost/last if last else "",
                       nonwin_cases=len(y),new_if_not=mean(y) if y else "",
                       new_pooled=gain/(1-last) if last<1 else "",
                       down=sum(x<0 for x in changes),unchanged=changes.count(0),up=sum(x>0 for x in changes),
                       with_loss=sum(x["lost"]>0 for x in part),with_new=sum(x["new"]>0 for x in part),
                       certain_loss=sum(v>0 for v in possible))
        yield res
        last=res["both"]


def main(raw,prior,out,reverse=None):
    expected={}
    for d in read(prior/"color-training-sizes/curves.csv"):
        expected[int(d["id"]),int(d["m"])]=dict(edge=float(d["edge"]),ring=float(d["ring"]),signs=d["signs"])
    check5={int(x["id"]):x for x in read(prior/"color-one-split/census.csv")}
    case=[]
    declines=[]
    aggregate=[]
    checks=[]
    for t in (5,2):
        data=source(raw,t)
        assert {i for i,m in data}==set(check5)
        if t==5:
            for i,ref in check5.items():
                assert all(data[i,5][k]==int(ref[k]) for k in ("splits","both","edge","ring"))
        if reverse is not None:
            alt=source(reverse,t)
            assert data.keys()==alt.keys()
            for z in data:
                assert all(data[z][k]==alt[z][k] for k in data[z] if k not in ("near_edge","near_ring"))
            nr=sum(x!=alt[z] for z,x in data.items())
            checks.append(dict(test=t,rows=len(data),count_discrepancies=0,different_near_tallies=nr))
        for brief,details in single_language(data,expected):
            case.append(brief)
            declines.extend(details)
        for cut in (10,15,20):
            aggregate.extend(summarize(data,t,"fixed",cut))
        for g in REGIONS:
            aggregate.extend(summarize(data,t,"region",10,g))
        print(t,len(data),sum(x["splits"] for x in data.values()),
              sum(x["trials"] for x in data.values()),
              sum(x["near_edge"] for x in data.values()),sum(x["near_ring"] for x in data.values()))
    save(out,"language",case)
    save(out,"declines",declines)
    save(out,"averages",aggregate)
    if checks:
        save(out,"reverse",checks)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    main(*map(Path,sys.argv[1:]))
