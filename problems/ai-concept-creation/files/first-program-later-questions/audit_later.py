"""Check all saved secondary cross-solver witnesses without repeating their search."""
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
import audit_x as A

def audit(section):
    grid=A.series(section)
    dates=A.valid(grid)
    F=A.reader()
    vals,_,sd=A.tabulate(grid,dates,F)
    out=dict(twins=0,errors=0,roundoff=[],max_recomputed_change=0.)
    left,right,_=A.PANELS[section]
    test=[i for i in dates if left<=i<right]
    results=A.js(f"later-{section}.json")
    for solver in A.TAGS[::-1]:
        source=A.js(f"later-{section}-{solver}.json")
        for col,tag in enumerate(A.TAGS):
            row=source[tag]
            assert [a["i"] for a in row["records"]]==test
            stats=results["periods"][section][solver][tag]
            for kind in ("full","trim"):
                count=0
                for item in row["records"]:
                    start=item["i"]
                    present=A.decision(item[kind],grid[start:start+15,:6],start,col,
                                     3 if solver==tag else 2,F,sd,vals[dates.index(start)],
                                     [solver,tag,kind],out)
                    count+=present
                assert count==stats[kind]==row["counts"][kind]
    assert out["twins"]+out["errors"]==len(test)*72
    if "joint" in results:
        for solver in A.TAGS:
            peer=[t for t in A.TAGS if t!=solver and all(
                z[solver][t]["full"]/z[solver][t]["n"]>=.75 for z in results["periods"].values())]
            assert peer==results["joint"][solver]["peer"]
            assert (len(peer)>=4)==results["joint"][solver]["stable"]
    print(out)
    Path(f"later-audit-{section}.json").write_text(json.dumps(out,allow_nan=False,indent=1)+"\n",encoding="ascii")

if __name__=="__main__":audit(sys.argv[1])
