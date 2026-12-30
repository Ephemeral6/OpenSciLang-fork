"""Only change whether inner ballots reuse the ten-person list."""
from pathlib import Path
from fractions import Fraction as F
from time import perf_counter
import sys
from panels import panels,hist,exact,certificate,sweep,write,SIZES


def run(root,out,bits):
    start=perf_counter()
    out.mkdir(exist_ok=True,parents=True)
    tails,groups,intervals=[],[],[]
    for r in (3,5):
        data=panels(root,3,1)
        for t in data:
            for field in ('low','high','value'):
                p=t[field]
                t[field]=F(exact(p.numerator,p.denominator,r),p.denominator**r)
        z=hist(data)
        cuts=certificate(z)
        tails.extend(dict(inner=r,**t) for t in cuts)
        end=max(t['index'] for t in cuts)
        wins,grid,base=sweep(z,end,bits)
        assert wins[-1][0]==cuts[0]['winner']
        at=0
        for b in range(1,end+1):
            if b==end or wins[b][0]!=wins[b-1][0]:
                w=wins[at][0]
                worst=min(range(at,b),key=lambda i:wins[i][1])
                groups.append(dict(inner=r,start=2*at+1,finish=2*b-1,winner=w,worst_at=2*worst+1,
                                   gap=wins[worst][1],other=wins[worst][2],scale=base))
                for i in sorted({at,b-1,worst}):
                    intervals.append(dict(inner=r,outer=2*i+1,
                        low=grid[6,'low'][i]-grid[5,'high'][i],high=grid[6,'high'][i]-grid[5,'low'][i],
                        scale=base))
                print(r,2*at+1,2*b-1,w,2*worst+1,wins[worst][1]/base,flush=True)
                at=b
    for key,rows in [('redraw',groups),('boundary',intervals),('later',tails)]:
        write(out/(key+'.csv'),rows)
    print('elapsed',perf_counter()-start)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    run(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else 112)
