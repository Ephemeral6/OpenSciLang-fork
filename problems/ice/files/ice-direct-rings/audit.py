"""Reconstruct cycles from water.py, compare all frames and run the official CLI."""
from pathlib import Path
from time import perf_counter,process_time
import csv
import sys
import subprocess
import importlib.util
from collections import Counter,defaultdict
from statistics import median,mean
import re
import math
import networkx as nx


def records(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def table(out,name,data):
    with (out/name).open("w",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def checks(program,source,out):
    root=program.resolve()
    args=[sys.executable,"-B",str(root),"check","starts.xyz","end.xyz"]
    tic=perf_counter()
    log=subprocess.run(args,cwd=source,capture_output=True,check=True).stdout
    body=log.decode("utf8").replace("\r\n","\n")
    assert "NOT VALID" not in body
    (out/'water-check.txt').write_bytes(body.encode('utf8'))
    lines=[]
    for row in body.splitlines():
        if ".xyz: " in row:
            m=re.search(r"n = (\d+)  E = ([-0-9.]+).*hydrogen bonds (\d+) .*largest group (\d+)",row)
            assert m,row
            lines.append(dict(n=int(m[1]),energy=float(m[2]),hb=int(m[3]),core=int(m[4]),
                              flagged=0))
        else:
            assert "not relaxed:" in row,row
            lines[-1]["flagged"]=1
    print("official",len(lines),"frames",sum(x['flagged'] for x in lines),
          "not relaxed, wall",perf_counter()-tic,flush=True)
    return lines


def canonical(nodes):
    k=nodes.index(min(nodes))
    return tuple(nodes[k:]+nodes[:k])


def main(program,source,out):
    out.mkdir(exist_ok=True,parents=True)
    definition=importlib.util.spec_from_file_location("water",program)
    water=importlib.util.module_from_spec(definition)
    definition.loader.exec_module(water)
    inputs=records(source/'inputs.csv')
    trials=records(source/'trials.csv')
    assert len(inputs)==8 and len(trials)==634
    before,cores,original,keys={},{},{},set()
    for record,(model,mols) in zip(inputs,water.read(source/'starts.xyz'),strict=True):
        assert model=="tip4p"
        tag=record["tag"]
        original[tag]=mols
        before[tag]=set(water.bonds(mols))
        cores[tag]=set(water.ice(mols)[1])
        independent={canonical(x) for x in nx.simple_cycles(nx.DiGraph(list(before[tag])),length_bound=6)}
        for ring in independent:
            for mode in ("fixed","direct","released"):
                if mode!="released" or len(ring)==6:
                    keys.add((tag,ring,mode))
    observed=[(x["tag"],tuple(map(int,x["vertices"].split())),x["mode"]) for x in trials]
    assert set(observed)==keys and len(observed)==len(keys)
    print("paths",len(keys),"core sizes",{k:len(v) for k,v in cores.items()},flush=True)
    check=checks(program,source,out)
    assert len(check)==len(inputs)+len(trials)
    for x,y in zip(inputs+trials,check):
        assert abs(float(x['energy'])-y['energy'])<.000051,(x,y)
        assert y['flagged']==int(x.get("mode")=="fixed" and float(x['max_force'])>.01)
    for x,y in zip(inputs,check):
        assert y['core']==len(cores[x['tag']])
        assert int(x['bonds'])==y['hb']
    tic,cpu=perf_counter(),process_time()
    examples=[]
    for row,ref,(model,mols) in zip(trials,check[len(inputs):],water.read(source/'end.xyz'),strict=True):
        assert model=="tip4p" and len(mols)==ref["n"]
        tag=row["tag"]
        ring=tuple(map(int,row['vertices'].split()))
        fixed=row["mode"]=="fixed"
        assert int(row['converged'])==1 and float(row['max_torque'])<1.e-4
        assert fixed or float(row['max_force'])<1.e-4
        assert not fixed or all(a[0]==b[0] for a,b in zip(original[tag],mols))
        assert not fixed or len(cores[tag])==ref['core']
        old={(i,ring[(k+1)%len(ring)]) for k,i in enumerate(ring)}
        new={(j,i) for i,j in old}
        assert old<=before[tag]
        bonds=water.bonds(mols)
        assert len(bonds)==ref['hb'] and len(set(bonds))==int(row["final_bonds"])
        assert int(row['exact'])==int(set(bonds)==(before[tag]-old)|new)
        assert int(row['reversed'])==len(set(bonds)&new)
        assert int(row['changed'])==len(set(bonds)^before[tag])
        assert int(row['lower'])==int(float(row['delta'])<-.001)
        core=cores[tag]
        c=sum(i in core for i in ring)
        examples.append(dict(trial=row['trial'],tag=tag,k=len(ring),index=row["index"],
                             mode=row['mode'],delta=row['delta'],lower=int(row["lower"]),
                             core_sites=c,initial=len(core),final=ref['core'],not_relaxed=ref["flagged"],
                             category_retained=int((len(core)>=10)==(ref['core']>=10)),
                             exact=int(row['exact']),all_reversed=int(len(ring)==int(row['reversed']))))
    table(out,"verified.csv",examples)
    print("bonds wall",perf_counter()-tic,"CPU",process_time()-cpu)
    print("lower",Counter((r["tag"],r["mode"],r["k"]) for r in examples if r["lower"]))
    print("retained",sum(r["category_retained"] for r in examples))

    groups=defaultdict(list)
    for r in examples:
        for level in ("all",str(r["k"])):
            groups[r["tag"],level,r["mode"]].append(r)
    summary=[]
    for (tag,k,mode),g in sorted(groups.items()):
        y=[float(t['delta']) for t in g]
        summary.append(dict(tag=tag,k=k,mode=mode,n=len(g),beneficial=sum(t["lower"] for t in g),
                            retained=sum(t["category_retained"] for t in g),exact=sum(t["exact"] for t in g),
                            six_core=sum(t["core_sites"]==6 for t in g),
                            minimum=min(y),median=median(y),mean=mean(y),maximum=max(y)))
    table(out,"summary.csv",summary)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main(*map(Path,sys.argv[1:4]))
