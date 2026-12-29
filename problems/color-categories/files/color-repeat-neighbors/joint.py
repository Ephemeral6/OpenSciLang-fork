"""Try a joint ordering, then check all edge scores in integer arithmetic."""
from collections import defaultdict,Counter
from itertools import permutations
from math import lcm
from pathlib import Path
import sys

from neighbors import read,connections,save,probs,tv


def components(edges):
    adj=defaultdict(set)
    for x,y in edges:
        adj[x].add(y)
        adj[y].add(x)
    rem=set(adj)
    while rem:
        init=min(rem)
        rem.remove(init)
        stack=[init]
        group={init}
        while stack:
            v=stack.pop()
            for k in sorted(adj[v]&rem):
                rem.remove(k)
                group.add(k)
                stack.append(k)
        yield {k:adj[k] for k in sorted(group)}


def witness(adj,cells):
    # Common number of slots, no sampling or rounding.
    m=lcm(*(len(seq) for seq in cells.values()))
    freq={k:{word:n*(m//len(seq)) for word,n in Counter(seq).items()} for k,seq in cells.items()}
    sizes={k:len(freq[k]) for k in cells}
    def target(i,j):
        return sum(min(q,freq[j].get(word,0)) for word,q in freq[i].items())
    def score(a,b):
        return sum(x==y for x,y in zip(a,b))
    chosen={}
    def step():
        if len(chosen)==len(adj):
            return True
        k=min(set(adj)-set(chosen),
              key=lambda x:(-len(adj[x]&set(chosen)),sizes[x],-len(adj[x]),x))
        for perm in permutations(sorted(freq[k])):
            seq=tuple(t for t in perm for _ in range(freq[k][t]))
            if all(score(seq,chosen[j])==target(k,j) for j in adj[k] if j in chosen):
                chosen[k]=seq
                if step():
                    return True
                del chosen[k]
        return False
    if not step():
        return 0
    for i in adj:
        assert Counter(chosen[i])==freq[i]
        for j in adj[i]:
            diff=m-score(chosen[i],chosen[j])
            assert diff==m*tv(probs(cells[i]),probs(cells[j]))
    return m


def run(src,out):
    keys,coords,distance,rank,data,report=read(src)
    table=[]
    for k in (5,10,20,40):
        edges=connections(data,rank,k)
        links=defaultdict(list)
        for e,users in edges.items():
            for uid in users:
                links[uid].append(e)
        blocks=0
        largest=0
        cycles=0
        slots=[]
        for uid,es in links.items():
            for block in components(es):
                blocks+=1
                cycles+=sum(map(len,block.values()))//2-len(block)+1
                largest=max(largest,len(block))
                cells={c:data[c][uid] for c in block}
                slots.append(witness(block,cells))
        print("joint",k,blocks,cycles,largest,max(slots),slots.count(0))
        table.append(dict(neighbours=k,edges=len(edges),ids=len(links),
                          comparisons=sum(map(len,links.values())),components=blocks,
                          cycle_rank=cycles,max_component=largest,max_slots=max(slots),
                          unresolved=slots.count(0)))
    save(out,"joint",table)
    # Negative control: in each of the three one-word overlaps the shared
    # word would need probability one half. These events are disjoint.
    tri={0:{1,2},1:{0,2},2:{0,1}}
    assert witness(tri,{0:"AB",1:"AC",2:"BC"})==0
    assert witness(tri,{0:"AB",1:"AB",2:"BC"})==2


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run(Path(sys.argv[1]),Path(sys.argv[2]))
