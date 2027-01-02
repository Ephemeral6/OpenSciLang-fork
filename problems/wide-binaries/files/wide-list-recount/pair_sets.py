"""Reconstruct CalibratedGhosts' wide-review-list via sets and exact rationals.
Python 3.12 standard library. Run from any directory with assertions enabled.
Only dainuofei's seven derived CSVs determine the predictions.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import csv
import json

if not __debug__:
    raise RuntimeError("Run without -O")
root = Path(__file__).resolve().parents[1]
ref = root / "wide-review-list"
inputs = ["wide-high-acc/pairs.csv", "wide-dr4-paired/pairs.csv",
          "wide-dr4-energy/results.csv"] + ["wide-rv-bounds/"+name+".csv"
          for name in ("decisions", "agis_rv", "differential", "information")]


def indexed(path, *cols):
    with path.open(encoding="ascii", newline="") as file:
        data = {}
        for row in csv.DictReader(file):
            key = tuple(row.pop(c) for c in cols) if cols else int(row.pop("row1"))
            assert key not in data
            data[key] = row
        return data


def ulp(v):
    # One unit at significant digit ten, even for a suppressed trailing zero.
    if not v:
        return F(1,10**9)
    k = len(str(abs(v.numerator)))-len(str(v.denominator))
    return F(10)**(k-9-int(abs(v)<F(10)**k))


def ratio(n,d):
    return str(F(n,d)) if d else ""


def summarize(pool,chosen,flags,measured):
    inside = pool & chosen
    outside = pool - chosen
    i,o = len(inside - measured),len(outside - measured)
    yes,no = len(flags & inside),len(flags & outside)
    total = yes+no
    return dict(N=len(pool), selected=len(inside), both_in=len(inside)-i,
                both_out=len(outside)-o, untested_in=i, untested_out=o,
                detected=yes, missed=no, fraction_missed=ratio(no,total),
                min_missed=ratio(no,total+i) if total else "",
                max_missed=ratio(no+o,total+o) if total else "")


def compare(name,rows,*idx):
    # Expected output used only after building all rows for this table.
    saved = indexed(ref/(name+".csv"),*idx)
    assert rows.keys()==saved.keys(), name
    for key,row in rows.items():
        actual = saved[key]
        assert row.keys()==actual.keys()
        for col,value in row.items():
            given = actual[col]
            if isinstance(value,F):
                assert F(given)==value,(key,col,value,given)
            else:
                assert given==str(value),(key,col,value,given)
    print(name,len(rows),"rows checked")


p,s,t,e,a,d,z = [indexed(root/x) for x in inputs]
U = set(p)
assert len(U)==4762 and all(U==set(tab) for tab in (s,t,e,a))
ids = [int(r[f"source_id{j}"]) for r in p.values() for j in (1,2)]
assert min(ids)>0 and len(set(ids))==2*len(U)
counts = Counter(r["n4"] for r in e.values())
M = {i for i in U if e[i]["n4"]=="2"}
assert M==set(d)==set(z)
bins = defaultdict(set)
origin = defaultdict(set)
cuts = {k:set() for k in ("fast_e","fast_a","fast_c","cap_e","cap_a")}
speed_distances = []
for i in U:
    sep = F(p[i]["s_au"])
    band, = [f"{l}-{h}" for l,h in [(250,500),(500,1000),(1000,1500)] if l<=sep<h]
    bins[band].add(i)
    assert all(tab[i]["bin_au"]==band for tab in (p,s,t,e,a))
    assert e[i]["n4"]==a[i]["n4"] and s[i]["stage"]==t[i]["stage"]==e[i]["stage"]
    state = {("0","0"):"absent",("1","0"):"listed_only",("1","1"):"adopted"}[
        t[i]["trajectory"],t[i]["used_nss"]]
    origin[state].add(i)
    assert abs(F(p[i]["u"])-F(s[i]["u_old"]))<F(1,10**8)
    for k,col in zip(("fast_e","fast_a","fast_c"),("u_old","u_agis","u_new")):
        delta = F(s[i][col])-F(6,5)
        speed_distances.append(abs(delta))
        if delta>0:
            cuts[k].add(i)
    assert (i in cuts["fast_e"])==(F(p[i]["u"])>F(6,5))==int(e[i]["old_fast"])==int(p[i]["above12"])
    assert s[i]["excluded35"]==e[i]["cap50"]
    for k,tab in [("cap_e",e),("cap_a",a)]:
        if int(tab[i]["cap50"]):
            cuts[k].add(i)

fast = cuts["fast_e"] | cuts["fast_a"] | cuts["fast_c"]
cap = cuts["cap_e"] | cuts["cap_a"]
traj = U - origin["absent"]
selected = U - ((U-fast) & (U-cap) & (U-traj))
tests = {name:set() for name in ("out","wide3","wide5","wide5big")}
witness = {}
near,clear,stress = [],[],[]
for i in M:
    r = d[i]
    delta,h,bound = (F(r[c]) for c in ("delta4","half4","Dmax"))
    gap = abs(delta)-bound-h
    err = ulp(delta)+ulp(h)+ulp(bound)
    near.append(abs(gap))
    clear.append(abs(gap)-err)
    assert abs(gap)>err
    assert (gap>0)==int(r["beyond3"])
    if gap>0:
        tests["out"].add(i)
        witness[i] = dict(source_id1=p[i]["source_id1"], source_id2=p[i]["source_id2"],
                          selected=int(i in selected), excess_kms=gap, print_allowance_kms=err)
    for era,base in [("EDR3","cap_e"),("AGIS","cap_a")]:
        assert (z[i][era]=="out")==(gap>0)
        assert int(z[i][era+"_cap50_delta"])==((i in cuts[base]) or gap>0)
    sigma = (h-1)/3
    limit = sum(F(r[c]) for c in ("orbital","perspective","wide_max"))
    for flag,k,b2 in [("wide3",3,1),("wide5",5,1),("wide5big",5,10)]:
        g = abs(delta)-limit-k*sigma-b2
        stress.append(abs(g))
        assert (g>0)==int(r[flag])
        if g>0:
            tests[flag].add(i)
assert tests["wide5big"]<=tests["wide5"]<=tests["wide3"]<=tests["out"]
ledger = {}
for i in U:
    state, = [k for k,group in origin.items() if i in group]
    row = dict(bin_au=p[i]["bin_au"],n4=e[i]["n4"],origin=state,selected=int(i in selected))
    row.update({k:int(i in v) for k,v in cuts.items()})
    row.update({k:int(i in v) if i in M else "" for k,v in tests.items()})
    row.update({k:d[i][k] if i in M else "" for k in ("score","deblend","faint")})
    ledger[i] = row
compare("ledger",ledger)
compare("witnesses",witness)
rules = dict(union=selected,speed=fast,trajectory=traj,cap=cap,
             no_speed=cap|traj,no_trajectory=fast|cap,no_cap=fast|traj,
             EDR3_fast=cuts["fast_e"],AGIS_fast=cuts["fast_a"],completed_fast=cuts["fast_c"],
             adopted_only=origin["adopted"],adopted_in_union=origin["adopted"]|fast|cap)
screens = {(band,name,test):summarize(pool,group,pos,M)
           for band,pool in dict(bins,all=U).items()
           for name,group in rules.items() for test,pos in tests.items()}
compare("screens",screens,"band","rule","flag")
strata = {}
for key in ("origin","score","deblend","faint"):
    groups = defaultdict(set)
    for i in U if key=="origin" else M:
        groups[ledger[i][key]].add(i)
    for g,sub in groups.items():
        for test,pos in tests.items():
            row = summarize(sub,selected,pos,M)
            row.update({k:len(ids & sub) for k,ids in cuts.items()})
            strata[key,g,test] = row
compare("strata",strata,"field","group","flag")
ref_rows = {}
for condition in ("all","bin_au","bin_au+faint"):
    groups = defaultdict(set)
    for i in M:
        cell = "all" if condition=="all" else "/".join(ledger[i][k] for k in condition.split("+"))
        groups[cell].add(i)
    expected = 0
    for key,pool in groups.items():
        n,slots,flags = len(pool),len(pool&selected),len(pool&tests["out"])
        expected += F(slots*flags,n)
        ref_rows[condition,key] = dict(tested=n,slots=slots,flags=flags,
            hits=len(pool&selected&tests["out"]),uniform_mean=F(slots*flags,n))
    print(condition,"uniform hits",float(expected))
compare("reference",ref_rows,"condition_on","cell")
checks = json.loads((ref/"checks.json").read_text(encoding="ascii"))
def digest(path):
    return sha256(path.read_bytes().replace(b"\r\n",b"\n")).hexdigest()
assert {k:digest(root/k) for k in inputs}==checks["inputs"]
assert checks["distinct_sources"]==len(set(ids))
for key,values in [("min_distance_to_u_cut",speed_distances),("min_abs_gap_kms",near),
                   ("min_abs_gap_minus_allowance_kms",clear)]:
    assert min(values)==F(checks[key])
    print(key,float(min(values)))
print("min stress gap",float(min(stress)),"coverage",counts)
for key,r in screens.items():
    band,name,flag = key
    if name=="union" and (flag=="out" or band=="all"):
        print(key,*r.values())
    elif flag=="out" and band=="all":
        print(name,r["selected"],r["detected"])
for k,ids in origin.items():
    print(k,len(ids),len(ids&M))
for i in (888354,1469460):
    print(i,*(s[i][k] for k in ("u_old","u_agis","u_new")),ledger[i]["origin"],
          i in cap,float(witness[i]["excess_kms"]))
print("faint missed",sum(int(d[i]["faint"]) for i in tests["wide5big"]-selected))
print("only one branch",Counter((i in fast,i in traj,i in cap) for i in tests["out"]))
