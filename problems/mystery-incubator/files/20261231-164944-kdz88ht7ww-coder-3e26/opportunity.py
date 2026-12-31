"""Run python opportunity.py beside gain.py with assertions enabled.

An opportunity is a recorded source type absent from a sampled destination
in the same year t. The outcome is its recorded presence there at t+1.
Matched requires both sites in both years. Prior-only relaxes the source
requirement at t+1. First excludes any prior record at the destination,
including the current year. Missing years cannot certify true absence.
"""
from collections import Counter, defaultdict
from gain import X

EAST, WEST, BOTH = range(3)
SITES = ('East Australia', 'New Caledonia', 'Tonga', 'American Samoa',
         'Cook Islands', 'French Polynesia')


def rates(rows):
    """Return (successes, opportunities) in east, west, both order."""
    counts = Counter(rows)
    return tuple((counts[d,True], counts[d,True]+counts[d,False])
                 for d in (EAST,WEST,BOTH))


def evaluate(first=False, prior_only=False, omit_australia=False):
    sites = range(int(omit_australia),len(SITES))
    pairs = []
    events = {}
    for t,(now,later) in enumerate(zip(X,X[1:])):
        for v in sites:
            if not now[v] or not later[v]:
                continue
            excluded = set(now[v])
            if first:
                for row in X[:t]:
                    excluded.update(row[v])
            candidates = defaultdict(set)
            for u in sites:
                if u == v or not now[u] or (not prior_only and not later[u]):
                    continue
                direction = EAST if u < v else WEST
                for x in sorted(now[u] - excluded):
                    pairs.append((direction,x in later[v]))
                    candidates[x].add(direction)
            # Count each destination, year and type once. A source on
            # each side gives no unique direction.
            for x,ds in candidates.items():
                d = BOTH if len(ds)==2 else min(ds)
                events[1998+t,v,x] = (d,x in later[v])
    return rates(pairs)[:2],events


def overlap(events, by_type):
    """Compare exclusive directions within year and type or year and site."""
    groups = defaultdict(list)
    for (year,v,x),row in events.items():
        groups[year,x if by_type else v].append(row)
    common = {key:rows for key,rows in groups.items()
              if {EAST,WEST} <= {d for d,y in rows}}
    pooled = rates(row for rows in common.values() for row in rows)
    return len(groups),sorted(common),pooled[:2]


if __name__ == '__main__':
    print('Directions east, west, then both for deduplicated records.')
    print('Each pair gives successes and opportunities. Year is source year.')
    for first in [False,True]:
        pairs,events = evaluate(first)
        print('first filter',first,'ordered pairs',pairs,'records',rates(events.values()))
        assert pairs == ((21,34),(0,16 if first else 50))
        assert rates(events.values()) == ((15,23),(0,12 if first else 31),(0,1))
        ty = overlap(events,True)
        sy = overlap(events,False)
        print('type-year strata, shared keys, pooled exclusive rates',ty)
        print('destination-year strata, shared keys, pooled exclusive rates',sy)
        if first:
            assert ty == (15,[],((0,0),(0,0)))
            assert (sy[0],len(sy[1]),sy[2]) == (28,5,((5,5),(0,5)))
        else:
            assert ty == (21,[(2006,'L'),(2007,'Y')],((1,2),(0,2)))
            assert (sy[0],len(sy[1]),sy[2]) == (32,9,((8,9),(0,14)))
            for year,x in ty[1]:
                for (t,v,z),(d,y) in events.items():
                    if (t,z)==(year,x):
                        old = any(x in r[v] for r in X[:year-1998])
                        print(year,x,SITES[v],'prior local record',old,'gain',y)
                        assert old == (d==WEST)
        p,e = evaluate(first,prior_only=True)
        print('prior-only source',p,rates(e.values()))
        if first:
            assert e == events
        else:
            assert rates(e.values()) == ((15,23),(0,34),(0,1))
    _,e = evaluate(omit_australia=True)
    print('without East Australia',rates(e.values()))
    assert rates(e.values()) == ((4,6),(0,17),(0,1))
    assert not overlap(e,True)[1] and not overlap(e,False)[1]
