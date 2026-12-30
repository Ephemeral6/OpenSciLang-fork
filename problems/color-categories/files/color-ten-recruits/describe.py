"""Reduce conditional and marginal counts, keeping languages equally weighted."""
import csv
from fractions import Fraction as F
from math import comb
from pathlib import Path
from statistics import mean,median
import sys

REGIONS=("AF","AP","NC","SA")
ROLENUM=range(2,9)


def read(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def write(out,name,rows):
    with (out/(name+".csv")).open("w",encoding="utf8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        for v in rows:
            writer.writerow({k:format(float(x),".14g") if isinstance(x,(float,F)) else x for k,x in v.items()})


def validate(records,files,origin):
    old={int(r["id"]):r for r in read(files/"color-one-split/census.csv")}
    which="primary" if origin==1 else "start"+str(origin)
    expect={int(a["id"]):a for a in read(files/"color-training-sizes/coefficients.csv")
            if a["case"]==which}
    keys=sorted(old)
    assert len(keys)==79 and set(expect)==set(keys)
    assert set(records)=={(i,m) for i in keys for m in ROLENUM}
    for i in keys:
        for m in ROLENUM:
            r=records[i,m]
            n=r["n"]
            assert r["origin"]==origin and r["m"]+r["t"]==10
            assert r["sets"]==comb(n,10) and r["assignments"]==comb(10,m)
            assert r["splits"]==comb(n,m)*comb(n-m,r["t"])
            assert r["area"]==old[i]["area"] and r["language"]==old[i]["language"]
            if origin==1 and m==5:
                assert all(r[k]==int(old[i][k]) for k in ("splits","edge","ring","both"))
            for key in ("edge","ring"):
                a,b,c=[float(expect[i][key+"_"+j]) for j in ("a","b","c")]
                assert abs(a+b/m+c/(m*(m-1))-r["mean_"+key])<1e-13
            if m>2:
                prev=records[i,m-1]
                assert r["trials"]==prev["splits"]*(11-m)==m*r["splits"]
                assert r["lost"]+r["kept"]==prev["both"]*(11-m)
                assert r["new"]+r["kept"]==r["both"]*m
                assert (r["new"]-r["lost"])*r["splits"]*prev["splits"]==(
                     r["both"]*prev["splits"]-prev["both"]*r["splits"])*r["trials"]
    return keys


def enrich(r):
    g,d=r["sets"],r["assignments"]
    p=F(r["both"],r["splits"])
    f2=F(r["squares"],g*d*d)
    within=p-f2
    between=f2-p*p
    assert min(within,between)>=0 and within+between==p*(1-p)
    for label in ("edge","ring","both"):
        r["p_"+label]=F(r[label],r["splits"])
    for label in ("none","all","majority","beat5","tie5","beat8","tie8","best","sole"):
        r["r_"+label]=F(r[label],g)
    r["within"]=within
    r["between"]=between
    r["rerole_flip"]=2*within
    r["independent_flip"]=2*p*(1-p)
    r["alert"]=F(r["near_edge"]+r["near_ring"],r["splits"])
    r["risk"]=F(r["lost"],r["trials"]) if r["trials"] else ""
    r["gain"]=F(r["new"],r["trials"]) if r["trials"] else ""
    return r


def summary(records,m,persons,origin,label):
    part=[records[i,m] for i in persons]
    avg=lambda k:mean(r[k] for r in part)
    ans=dict(origin=origin,group=label,languages=len(part),m=m,t=10-m)
    for k in ("p_edge","p_ring","p_both","r_none","r_all","r_majority",
              "r_beat5","r_tie5","r_beat8","r_tie8","r_best","r_sole",
              "within","between","rerole_flip","independent_flip","alert","mean_edge","mean_ring"):
        ans[k]=avg(k)
    ans["within_fraction"]=ans["within"]/(ans["within"]+ans["between"])
    ans["median"]=median(r["p_both"] for r in part)
    ans["roster_weighted"]=F(sum(v["both"] for v in part),sum(v["splits"] for v in part))
    ans["more_5"]=sum(r["p_both"]>records[r["id"],5]["p_both"] for r in part)
    ans["more_8"]=sum(r["p_both"]>records[r["id"],8]["p_both"] for r in part)
    ans["most"]=sum(r["p_both"]==max(records[r["id"],j]["p_both"] for j in ROLENUM) for r in part)
    ans.update(risk="",gain="",net="",up="",same="",down="",lost_languages="",new_languages="")
    if m>2:
        a,b=avg("risk"),avg("gain")
        assert b-a==ans["p_both"]-mean(records[i,m-1]["p_both"] for i in persons)
        ans.update(risk=a,gain=b,net=b-a,up=sum(r["new"]>r["lost"] for r in part),
                   same=sum(r["new"]==r["lost"] for r in part),
                   down=sum(r["new"]<r["lost"] for r in part),
                   lost_languages=sum(r["lost"]>0 for r in part),
                   new_languages=sum(r["new"]>0 for r in part))
    return ans


def analyze(folder,files,out,origins):
    out.mkdir(exist_ok=True,parents=True)
    details=[]
    summaries=[]
    opt=[]
    bounds=[]
    for origin in origins:
        records={}
        for line in read(folder/f"origin{origin}.csv"):
            r={k:(v if k in ("language","area") else float(v) if
                  k.startswith(("mean_","error_","radius")) else int(v)) for k,v in line.items()}
            assert (r["id"],r["m"]) not in records
            records[r["id"],r["m"]]=enrich(r)
        keys=validate(records,files,origin)
        details.extend(records.values())
        groups={"all":keys}
        for g in REGIONS:
            groups[g]=[i for i in keys if records[i,2]["area"]==g]
            groups["except_"+g]=[i for i in keys if i not in groups[g]]
        for n in (15,20):
            groups[f"at_least_{n}"]=[i for i in keys if records[i,2]["n"]>=n]
        for label,persons in groups.items():
            s=[summary(records,m,persons,origin,label) for m in ROLENUM]
            summaries+=s
            metrics=("p_both","p_edge","p_ring","r_majority","r_all","median",
                     "roster_weighted","mean_edge","mean_ring")
            best={k:max(r[k] for r in s) for k in metrics}
            opt.append(dict(origin=origin,group=label,languages=len(persons),
                            **{k:" ".join(str(r["m"]) for r in s if r[k]==best[k]) for k in metrics}))
        # Sensitivity of the equal-language winner to any one language,
        # and to changing *any* label in either numerical alert set.
        for m in ROLENUM:
            for j in range(m+1,9):
                diff=[records[i,m]["p_both"]-records[i,j]["p_both"] for i in keys]
                near=[records[i,m]["alert"]+records[i,j]["alert"] for i in keys]
                n=len(keys)
                bounds.append(dict(origin=origin,m=m,other=j,contrast=mean(diff),
                                   min_leave_one=(sum(diff)-max(diff))/(n-1),
                                   max_leave_one=(sum(diff)-min(diff))/(n-1),
                                   possible_shift=mean(near),clear=int(abs(mean(diff))>mean(near)),
                                   higher=sum(x>0 for x in diff),tie=diff.count(0),lower=sum(x<0 for x in diff)))
        print(origin,"sets",sum(records[i,2]["sets"] for i in keys),
              "assignments",sum(r["splits"] for r in records.values()),
              "trials",sum(r["trials"] for r in records.values()),
              "alerts",sum(r["near_edge"]+r["near_ring"] for r in records.values()))
    rates=[{k:v for k,v in r.items() if k in ("id","language","origin","area","m","t","n")
            or k.startswith(("p_","r_")) or k in ("within","between","rerole_flip",
                                                    "independent_flip","alert","risk","gain")} for r in details]
    write(out,"rates",rates)
    write(out,"averages",summaries)
    write(out,"optimal",opt)
    write(out,"contrasts",bounds)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    analyze(*map(Path,sys.argv[1:4]),list(map(int,sys.argv[4:])) or [1,2,3,4])
