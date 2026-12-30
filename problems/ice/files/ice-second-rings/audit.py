"""Check every saved frame and every continuation against the community checker."""
from pathlib import Path
from time import perf_counter,process_time
from collections import Counter
import csv,sys,subprocess,re,importlib.util
import networkx as nx
from second import read,prior,TAGS
from rings import write_csv

def canonical(v):
    j=v.index(min(v))
    return tuple(v[j:]+v[:j])


def audit(program,prior_dir,source,out):
    tic,cpu=perf_counter(),process_time()
    out.mkdir(exist_ok=True,parents=True)
    loader=importlib.util.spec_from_file_location("water",program)
    water=importlib.util.module_from_spec(loader)
    loader.loader.exec_module(water)
    data=read(source/"second.csv")
    assert len(data)==586
    start,chosen,first=prior(prior_dir)
    p=subprocess.run([sys.executable,"-B",str(program.resolve()),"check","paths.xyz"],
                     cwd=source,capture_output=True,check=True)
    log=p.stdout.decode("utf8").replace("\r\n","\n")
    (out/"water-check.txt").write_bytes(log.encode("utf8"))
    assert "NOT VALID" not in log and "not relaxed" not in log
    counts=log.splitlines()
    print(len(counts),"official checks",perf_counter()-tic,flush=True)
    assert len(counts)==606
    graph,core={},{}
    ds={r["trial"]:r for r in data}
    names=[]
    for i,row in enumerate((source/"paths.xyz").read_text("ascii").splitlines()):
        if row.startswith("model="):
            names.append(row.split()[1])
    assert len(set(names))==len(names) and names[20:]==[r["trial"] for r in data]
    diffs=[]
    for key,line,(model,mols) in zip(names,counts,water.read(source/"paths.xyz"),strict=True):
        match=re.search(r"E = ([-0-9.]+).*hydrogen bonds (\d+) .*largest group (\d+)",line)
        assert model=="tip4p" and match
        expected=start[key] if key in start else float((chosen[key] if key in chosen else ds[key])["energy"])
        diffs.append(abs(float(match[1])-expected))
        g=water.bonds(mols)
        assert len(g)==int(match[2])
        core[key]=int(match[3])
        graph[key]=set(g)
    assert max(diffs)<.000051
    for key,fst in chosen.items():
        rings={canonical(v) for v in nx.simple_cycles(nx.DiGraph(list(graph[key])),length_bound=6)}
        actual=[tuple(map(int,t["vertices"].split())) for t in data if t["via"]==key]
        assert len(actual)==len(rings) and set(actual)==rings
        assert (core[key]>=10)==(core[fst["tag"]]>=10)
    rows=[]
    for r in data:
        key,tag,via=r["trial"],r["tag"],r["via"]
        same=(core[key]>=10)==(core[tag]>=10)
        a=list(map(int,r["vertices"].split()))
        old=set(zip(a,a[1:]+a[:1]))
        new={(j,i) for i,j in old}
        assert old<=graph[via] and not new&graph[via]
        assert int(r["target"])==int(graph[key]==(graph[via]-old)|new)
        assert abs(float(r["total"])-float(r["first_delta"])-float(r["second_delta"]))<1e-7
        ok=int(r["converged"])==1 and max(float(r["max_force"]),float(r["max_torque"]))<1.e-4
        rows.append(dict(trial=key,tag=tag,via=via,initial_core=core[tag],
                         first_core=core[via],last_core=core[key],retained=int(same),
                         accepted=int(same and ok),graph_return=int(graph[key]==graph[tag]),
                         net_drop=int(float(r['total'])<-.001),last_drop=int(float(r['second_delta'])<-.001)))
    write_csv(out/"eligibility.csv",rows)
    print("class changes",sum(not x["retained"] for x in rows),
          "converged",sum(int(r['converged']) for r in data),"max diff",max(diffs),
          "wall",perf_counter()-tic,"CPU without child",process_time()-cpu)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    audit(*map(Path,sys.argv[1:5]))
