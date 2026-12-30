"""Recount the three public commitments from row-level outputs. No participant code is imported."""
from pathlib import Path
from datetime import datetime, timedelta, timezone
from statistics import mean
from itertools import combinations, product
import csv, hashlib, json, math, sys

ROOT = Path(__file__).resolve().parent
X = ["X"+str(i) for i in range(1,7)]
Z = ["Z"+str(i) for i in range(1,7)]
EPOCH = datetime(2026,12,22,16,tzinfo=timezone.utc)
steps=0

def eq(a,b,tol=5e-11):
    global steps
    steps+=1
    assert math.isclose(a,b,abs_tol=tol,rel_tol=tol),(a,b)

def read(path):
    return json.loads(path.read_bytes())

def when(s):
    return datetime.fromisoformat(s.replace("Z","+00:00"))

def availability(r,x):
    barriers={1620:10320,1623:10440,1624:10440}
    timing={}
    for record in read(ROOT/"times.json"):
        pr=record["number"]
        boundary=EPOCH+timedelta(minutes=barriers[pr])
        lead=[int((boundary-when(record[k])).total_seconds()) for k in ("created","merged")]
        assert record["commits"]==1 and min(lead)>=300
        timing[str(pr)]=lead
    receipt=read(r/"live-receipt.json")
    sources={}
    joint=set(range(10320,10620))
    for name,sat in [("primary",19),("secondary",18)]:
        p=r/(name+"-live.json")
        rows=read(p)
        assert hashlib.sha256(p.read_bytes()).hexdigest()==receipt["files"][name]["digest"]
        lookup={row["time_tag"]:row for row in rows}
        assert len(lookup)==len(rows)==receipt["files"][name]["rows"]
        used=read(x/(name+"-final.json"))
        assert all(lookup[v["time_tag"]]==v for v in used if when(v["time_tag"])>=EPOCH+timedelta(minutes=10320))
        earlier=read(x/(name+"-bridge.json"))
        assert earlier==[v for v in used if when(v["time_tag"])<EPOCH+timedelta(minutes=10320)]
        revisions=[row["time_tag"] for row in earlier if row["time_tag"] in lookup and lookup[row["time_tag"]]!=row]
        assert len(revisions)==read(x/"capture-final.json")["sources"][name]["revisions"]
        good=set()
        for t,v in lookup.items():
            diff=(when(t)-EPOCH).total_seconds()
            if diff%60 or not 10320<=diff//60<10620:continue
            try:
                ok=(v.get("satellite")==sat and v.get("arcjet_flag") is False
                    and all(abs(float(v[k]))<1000 for k in ("He","Hp","Hn")))
            except (TypeError,KeyError,ValueError):
                ok=False
            if ok:good.add(int(diff//60))
        sources[name]=dict(available=len(good),revisions=revisions,
                    overlap=len(set(v["time_tag"] for v in earlier)&set(lookup)))
        joint.intersection_update(good)
    hit=[i for i in range(10320,10620,15) if set(range(i,i+15))<=joint]
    assert hit==read(r/"measures-U.json")["eligible"]
    assert [i for i in hit if i>=10440]==read(x/"capture-final.json")["eligible"]
    return dict(seconds_to_start=timing,sources=sources,common=sorted(joint),usable=hit)

def recount_z(r,period):
    data=read(r/("measures-"+period+".json"))
    blocks=data["eligible"]
    with (r/("paths-"+period+".csv")).open(encoding="ascii",newline="") as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==12*len(blocks)
    fixed=[]
    a={}
    for k in ("q","r"):
        a[k]={}
        for t in Z:
            ref=data["groups"][t][k]
            subset=[d for d in rows if d["Z"]==t and d["question"]==k]
            assert [int(d["start"]) for d in subset]==blocks
            assert all(when(d["utc"])==EPOCH+timedelta(minutes=int(d["start"])) for d in subset)
            loss={}
            for m in ref["scores"]:
                loss[m]=mean(abs(float(d[m])-float(d["true"]))/float(d["sd"]) for d in subset)
                eq(loss[m],ref["scores"][m]["standard"])
            if period=="U":
                packet=read(r/"packet.json")
                csv_text=packet["files"][t+"_fixed.csv"].splitlines()
                locked=[row for row in csv.reader(csv_text) if row][1:]
                assert len(locked)==20
                for d in subset:
                    i=(int(d["start"])-10320)//15
                    assert float(locked[i][int(k=="r")])==float(d["fixed"])
                fixed.append([t,k,loss["fixed"],loss["fixedClock"]])
            a[k][t]=loss
    tests={}
    for k,panel in a.items():
        d=panel.values()
        con={m:mean(v[m+"3"] for v in d) for m in ("G","T")}
        ratios=[(v["G3"]-v["T3"])/(v["G3"]+v["T3"]) if v["G3"]+v["T3"] else 0 for v in d]
        tail=sum(sum(s*u for s,u in zip(sign,ratios))>=sum(ratios)-1e-12 for sign in product((-1,1),repeat=6))
        wins=sum(v["T3"]<v["G3"] for v in d)
        for name,num in dict(con,tail=tail,wins=wins).items():eq(num,data[k][name])
        tests[k]=dict(con,wins=wins,tail=tail)
    criterion={z:all(min(d[z]["Zalt"],d[z]["selected"])>0 and
                  d[z]["Z3"]<=.9*min(d[z]["Zalt"],d[z]["selected"]) for d in a.values()) for z in Z}
    out=dict(n=len(blocks),tests=tests,author_period=criterion)
    if fixed:
        out["fixed"]=dict(n=len(blocks)*len(fixed),wins=sum(v[2]<v[3] for v in fixed),
           main=mean(v[2] for v in fixed),clock=mean(v[3] for v in fixed),rows=fixed)
    return out

def tags(stat,treat):
    return mean(v for k,v in stat.items() if k in treat)-mean(v for k,v in stat.items() if k not in treat)

def recount_x(x,h,o,period):
    scores=read(x/("results-"+period+".json"))
    novelty=read(x/("later-"+period+".json"))["periods"][period]
    base=read(x/("baseline-"+period+".json"))
    swap=read(x/("swap-"+period+".json"))["table"]
    full=read(h/("all-"+period+".json"))["pairs"]
    changed=read(h/("change-"+period+".json"))["tasks"]
    panel=read(h/("panel-"+period+".json"))
    assigned=[t for t in X if scores["roles"][t]=="T"]
    assert len(assigned)==3
    n=panel["n"]
    valid=read(x/("capture-"+("final" if period=="U2" else "bridge")+".json"))["eligible"]
    assert n==len(valid)
    # Version counts, peer transfer, solver controls and forecast contrasts
    solvers={}
    for k in X:
        primary=read(x/(period+"-"+k+".json"))
        lateral=read(x/("later-"+period+"-"+k+".json"))
        versions={}
        for label,row in primary.items():
            assert [z["start"] for z in row["rows"]]==valid
            rep=scores["reports"][k][period][label]
            assert rep["pr"]==rep["n"]==n
            rec={}
            for c in ("seen","blind") if label!="1" else ("seen",):
                count=sum(bool(z[c]["success"]) for z in row["rows"])
                eq(count,rep[c])
                rec[c]=count
            for c in ("main","alternative","recent","last","median","clock"):
                loss=mean([abs(z[c]-z["true"])/rep["sd"] for z in row["rows"]])
                eq(loss,rep[c])
                rec[c]=loss
            versions[label]=rec
        f=versions["4"]
        best=min(f[c] for c in ("alternative","recent","last","median","clock"))
        hit=best>0 and f["main"]<=.9*best and f["seen"]>=.75*n
        own=full[k]
        b=[]
        for q in X:
            record=lateral[q]["records"]
            assert [z["i"] for z in record]==valid
            s=novelty[k][q]
            counts=[sum(z[rule]["success"] for z in record) for rule in ("full","trim")]
            assert counts==[s["full"],s["trim"]]
            cnt=base[q]["M2"]["full"]["counts"][-1]
            if k!=q:assert cnt==s["generic"]
            assert sum(own[q])==n
            b.append(dict(target=q,early=counts[0],trim=counts[1],base=cnt,pre=sum(own[q][2:]),post=own[q][1]+own[q][3]))
        mirror=[sum(v[z] for v in b if not peer or v["target"]!=k) for peer in (False,True) for z in ("pre","post")]
        assert mirror==panel["authors"][k]
        solvers[k]=dict(versions=versions,empirical=hit,first=sum(v["early"] for v in b if v["target"]!=k),
               trimmed=sum(v["trim"] for v in b if v["target"]!=k),mirror=mirror,table=b)
    swap_totals={c:sum(len(m[c]["hits"]) for m in swap.values()) for c in ("original","current")}
    assert sum(m["prior"] for m in swap.values())==solvers["X6"]["first"]
    x2={k:{v:sum(r[v] for r in changed[k]["decisions"]) for v in ("x2before","x2after","x2skip")} for k in X}
    for v in solvers["X2"]["table"]:
        a=x2[v["target"]]
        assert [a["x2before"],a["x2after"]]==[v["pre"],v["post"]]
    stats=[sum(z[m] for k,z in x2.items() if k!="X2") for m in ("x2before","x2after","x2skip")]
    present=sum(b["x2after"]>0 for k,b in x2.items() if k!="X2")
    assert stats[:2]==solvers["X2"]["mirror"][2:]
    ongoing=(present>=3 and 3*stats[1]>=5*n and 10*max(stats[0],stats[2])<=5*n) if n>=8 else None
    observer=read(o/("read-"+period+".json"))
    third=observer["means"]["w2"]["3"]
    tasks=[observer["tasks"][k+"_w2"]["3"]["loss"] for k in X]
    for tag in ("M","H","L","raw","last"):
        eq(mean(v[tag] for v in tasks),third["means"][tag])
    wins=sum(t["H"]<t["M"] for t in tasks)
    eq(wins,third["won"])
    m=third["means"]
    good=m["H"]<=.95*min(m["M"],m["L"]) and wins>=4 and min(m["M"],m["L"])>0
    assert good==third["meets"]
    delta={k:(v["versions"]["4"]["blind"]-v["versions"]["3"]["blind"])/n for k,v in solvers.items()}
    return dict(n=n,tutored=assigned,delta=delta,difference=tags(delta,assigned),solvers=solvers,
               swap=swap_totals,x2=x2,x2peers=stats,x2targets=present,x2persists=ongoing,
               observer=third,ordinary=sum(base[q]["M2"]["full"]["counts"][-1] for q in X))

def combine(r,x,a,b):
    rz=a["U"]["tests"]["r"]
    historic=a["D"]["tests"]["r"]
    doc=read(r/"measures-U.json")
    assert len(doc["groups"])==6
    usable=all(not v["relation"]["equivalent"] for v in doc["groups"].values())
    passes=usable and a["U"]["n"]>=12 and rz["tail"]<=3 and rz["G"]>0 and rz["T"]<=.9*rz["G"] and historic["T"]<historic["G"]
    assert doc["teaching_numeric"]==passes
    zs=[k for k in Z if all(w["author_period"][k] for w in a.values())]
    assert zs==[k for k in Z if doc["author_tests"][k]]
    denom=min(z["n"] for z in b.values())
    mean_change={k:mean(t["delta"][k] for t in b.values()) for k in X}
    assigned=b["D2"]["tutored"]
    assert b["U2"]["tutored"]==assigned
    d=tags(mean_change,assigned)
    tail=sum(tags(mean_change,c)>=d-1e-12 for c in combinations(X,3))
    recovered=0
    for k in assigned:
        if all(4*t["solvers"][k]["versions"]["3"]["blind"]<=t["n"] and
               4*t["solvers"][k]["versions"]["4"]["blind"]>=3*t["n"] for t in b.values()):
            recovered+=1
    y=read(x/"results-U2.json")
    passed=(d>=.2 and tail<=1 and min(t["difference"] for t in b.values())>0 and recovered>=2) if denom>=8 else None
    p=y["primary"]
    eq(p["average"],d)
    assert p["tail"]==tail and p["pass_numeric"]==passed and recovered==p["large_T"]
    extra=[k for k in X if all(v["solvers"][k]["empirical"] for v in b.values())]
    assert extra==[k for k in X if y["empirical"][k]]
    stable={}
    for k in X:
        def enough(j,field):
            return all(4*t["solvers"][k]["table"][j][field]>=3*t["n"] for t in b.values())
        hit=[v for j,v in enumerate(X) if v!=k and enough(j,"early")]
        lost=[v for v in hit if all(4*t["solvers"][k]["table"][X.index(v)]["trim"]<=t["n"] for t in b.values())]
        stable[k]=dict(hit=hit,lost=lost,passes=len(hit)>=4 if denom>=8 else None)
    return dict(z_teaching=passes,z_authors=zs,x_teaching=passed,x_advantage=d,x_tail=tail,
                large_turns=recovered,w2=extra,early=stable,observer=all(t["observer"]["meets"] for t in b.values()) if denom>=8 else None)

def run(mode,r,x,h,o):
    assert mode in ("history","complete")
    paths=[Path(p) for p in (r,x,h,o)]
    r,x,h,o=paths
    result={}
    a={"D":recount_z(r,"D")}
    b={"D2":recount_x(x,h,o,"D2")}
    if mode=="complete":
        result["timing"]=availability(r,x)
        a["U"]=recount_z(r,"U")
        b["U2"]=recount_x(x,h,o,"U2")
        result["joint"]=combine(r,x,a,b)
        print(result["joint"])
    result.update(lessons=a,interventions=b,comparisons=steps)
    dest=ROOT/("recount-"+mode+".json")
    raw=(json.dumps(result,indent=1,allow_nan=False)+"\n").encode("ascii")
    if not dest.exists():
        with dest.open("xb") as f:f.write(raw)
    assert dest.read_bytes()==raw
    print(mode,steps,"numerical checks, plus counts, thresholds and file identities")
if __name__=="__main__":run(*sys.argv[1:])
