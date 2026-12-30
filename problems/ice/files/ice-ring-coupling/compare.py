"""Compute all paired contrasts; main and selected exceptions stay separate."""
import math,sys
from statistics import median,mean
from pathlib import Path
from collections import Counter
from coupling import read,write_csv,mixed,POLICIES,STATES


def summary(rows):
    errors=[abs(t['error']) for t in rows]
    signs=[r['value']*r['ref']>0 for r in rows if min(abs(r['value']),abs(r['ref']))>.001]
    return dict(n=len(rows),median=median(errors),mae=mean(errors),rms=math.sqrt(mean(e*e for e in errors)),
                maximum=max(errors),over_point1=sum(e>.1 for e in errors),
                same=sum(signs),nonzero=len(signs),
                exact=sum(r['exact'] for r in rows),abnormal=sum(r['abnormal'] for r in rows))


def run(out):
    pick=read(out/'selection.csv')
    data=read(out/'states.csv')
    assert len(pick)==38 and len(data)==608
    lookup={(r['trial'],r['policy'],r['state']):r for r in data}
    assert len(lookup)==len(data)
    rows=[]
    drifts=[]
    control=[]
    for r in pick:
        key=r['trial']
        prev=0.
        ref=float(r['ref'])
        assert abs(ref-(float(r['later'])-float(r['single'])))<1.e-8
        for level in ['zero',*POLICIES]:
            if level=='zero':
                x=a=b=ab=0.
                size=0
                exact=abnormal=0
            else:
                g=[lookup[key,level,k] for k in STATES]
                assert all(t['passed']=='1' for t in g)
                x,a,b,ab=[float(t['energy']) for t in g]
                size=int(g[0]['moving'])
                exact=int(all(t['exact']=='1' for t in g))
                abnormal=int(any('2' in t['status'] for t in g))
            j=mixed([x,a,b,ab])
            rows.append(dict(trial=key,sample=r['sample'],tag=r['tag'],policy=level,moving=size,
                             value=j,ref=ref,error=j-ref,prior=prev,change=j-prev,
                             alone=b-x,later=ab-a,exact=exact,abnormal=abnormal))
            if level=='full':
                drifts.append((abs(ab-float(r['target_energy'])),key))
            if level=='frozen':
                control.append(abs(j-float(g[-1]['cross'])))
            prev=j
    write_csv(out/'contrasts.csv',rows)
    main=[r for r in rows if r['sample']=='main']
    stats=[]
    for policy in ['zero',*POLICIES]:
        group=[r for r in main if r['policy']==policy]
        stats.append(dict(policy=policy,**summary(group),
                          better=sum(abs(r['error'])<abs(r['ref']-r['prior'])-1.e-8 for r in group),
                          worse=sum(abs(r['error'])>abs(r['ref']-r['prior'])+1.e-8 for r in group)))
    write_csv(out/'stats.csv',stats)
    for x in stats:
        print(x)
    for r in rows:
        if r['sample']=='switch' and r['policy']!='zero':
            print(r['trial'],r['policy'],r['value'],r['alone'],r['later'],r['exact'])
    print('status',Counter((r['policy'],r['status']) for r in data),'calls',sum(int(r['calls']) for r in data))
    print('max cross error',max(control),'max shifted',max(float(r['shift_error'] or '0') for r in data))
    print('AB discrepancy',max(drifts),sum(d>.001 for d,k in drifts))
    print('max free',max(float(t['free_grad']) for t in data))
    for level in POLICIES:
        print('largest',max((abs(r['error']),r['trial']) for r in main if r['policy']==level))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    run(Path(sys.argv[1]))
