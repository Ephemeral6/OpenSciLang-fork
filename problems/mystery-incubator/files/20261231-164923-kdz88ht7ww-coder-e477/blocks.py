"""Minimum deletions of whole reporting blocks. Input = list of extracted rows."""
from collections import Counter, defaultdict
from itertools import product

def block_check(rows, fields, keys=('tagger','place','date','prefix')):
    def key(row, cols):
        return tuple(row[c] for c in cols)
    groups=defaultdict(list)
    for row in rows:
        groups[key(row,keys)].append(row)
    edges={}
    for g in groups.values():
        for a,b in product(g,g):
            if a['site'].startswith('El Rosario,') and b['site'].startswith('Sierra Chincua,'):
                edges[frozenset([key(a,fields),key(b,fields)])]=(a['code'],b['code'])
    # Branch on a block. Either remove it or remove all its neighbors.
    # Loops force removal. At a leaf, its neighbor can replace the leaf.
    def cover(es):
        if not es:return set()
        def take(vs):
            return vs|cover([e for e in es if e.isdisjoint(vs)])
        deg=Counter(u for e in es for u in e)
        for e in es:
            if len(e)==1:return take(set(e))
        for e in es:
            for u in sorted(e):
                if deg[u]==1:return take(set(e)-{u})
        v=min(deg,key=lambda u:(-deg[u],u))
        return min(take({v}),take({u for e in es if v in e for u in e if u!=v}),key=len)
    chosen=cover(list(edges))
    assert all(e&chosen for e in edges)
    # Pair each chosen block with a distinct outside neighbor, or itself.
    # This certifies the lower bound without trusting the cover search.
    matched={}
    def assign(u,seen):
        for e in edges:
            if u not in e or len(e&chosen)>1:continue
            v=next(iter(e-{u}),u)
            if v in seen:continue
            seen.add(v)
            if v not in matched or assign(matched[v],seen):
                matched[v]=u
                return True
        return False
    for u in sorted(chosen):
        assign(u,set())
    witness=[frozenset([u,v]) for v,u in matched.items()]
    assert len(set().union(*witness))==sum(map(len,witness))
    assert len(witness)==len(chosen), "No matching certificate for these inputs"
    print(fields,'distinct blocks',len({key(r,fields) for r in rows}),
          'edges',len(edges),'loops',sum(len(e)==1 for e in edges),
          'disjoint witnesses',len(witness),'minimum deletions',len(chosen))
    print(' '.join('/'.join(edges[e]) for e in witness))
    return len(chosen),len(witness)

def audit_blocks(rows):
    return [block_check(rows,fields) for fields in [('reporter',),('reportDate',),('reporter','reportDate')]]

