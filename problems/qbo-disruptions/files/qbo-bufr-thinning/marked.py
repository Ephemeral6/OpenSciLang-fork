"""Post hoc check of a different thinning rule using wind significance flags."""
from pathlib import Path
from statistics import fmean
from collections import defaultdict
import sys
from verify import stream,observation,coarse,wind
from stations import save


def run(station,zipfile,out):
    reference=coarse(zipfile)
    rows=[]
    for slot,(launch,raw) in sorted(station.items()):
        ig=reference[slot]
        if not {3000,5000}.issubset(ig):
            continue
        high=defaultdict(list)
        significant=defaultdict(list)
        for z in filter(None,map(observation,raw)):
            p,u,t,sig,h=z
            if 3000<=p<=5000:
                high[p].append(u)
                if sig!=262143 and sig&(65536|16384|2048):
                    significant[p].append(u)
        g={p:fmean(us) for p,us in high.items()}
        w={p:fmean(us) for p,us in significant.items()}
        for p in (4500,4000):
            left=max(t for t in ig if t<=p)
            right=min(t for t in ig if t>=p)
            assert left in g and right in g
            thin=wind({left:g[left],right:g[right]},p)
            at_flags=wind({t:g[t] for t in w},p)
            tag=wind(w,p)
            values=dict(day=slot.day,hour=slot.hour,level=p//100,igra_count=len(ig),
                        distinct_high=len(g),marked_count=len(w),in_both=len(set(ig)&set(w)),
                        full=g[p],thin=thin,flag_levels=at_flags,flag_rows=tag,
                        gap=(right-left)/100,igra=wind(ig,p))
            rows.append(values)
    save(out,"flags",rows)
    checks=[]
    for p in (45,40):
        allrows=[t for t in rows if t["level"]==p]
        assert len(allrows)==46
        matched=[t for t in allrows if t["flag_rows"] is not None]
        print(p,len(matched),[(z["day"],z["hour"]) for z in allrows if z not in matched])
        for name,part in [("all",matched),("without_02_00",[r for r in matched
                                    if (r["day"],r["hour"])!=(2,0)])]:
            groups=defaultdict(list)
            for t in part:
                groups[t["day"]].append(t)
            for rule in ["day","flight"]:
                if rule=="day":
                    def avg(f):
                        return fmean(fmean(f(t) for t in block) for block in groups.values())
                else:
                    def avg(f):
                        return fmean(f(t) for t in part)
                for variable in ["full","thin","flag_levels","flag_rows","igra"]:
                    checks.append(dict(level=p,setting=name,unit=rule,target=variable,
                                       flights=len(part),days=len(groups),
                                       value=avg(lambda t:t[variable]),
                                       change=avg(lambda t:t[variable]-t["full"]),
                                       absolute=avg(lambda t:abs(t[variable]-t["full"])),
                                       reversals=sum((z[variable]<0)!=(z["full"]<0) for z in part)))
    save(out,"flag_summary",checks)
    for r in checks:
        if r["level"]==45 and r["unit"]=="day":
            print(r)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    a,z,out=map(Path,sys.argv[1:4])
    run(stream(a),z,out)
