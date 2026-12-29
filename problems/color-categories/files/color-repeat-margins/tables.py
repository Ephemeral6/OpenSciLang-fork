"""A three-way integer table with two-way margins fixed.

Cells with prefix P are scored. E denotes other cells at the very same
stimuli or at other stimuli. The P and E stimulus margins are kept separate.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb, factorial, lcm, prod
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"color-repeat-pairing"))
from source import load,save
from analyze import select


MODES = ("primary","two","triple","multi","one","all")


def subset(data,mode):
    assert mode in MODES
    sizes=Counter()
    for group in data.values():
        for uid,seq in group.items():
            sizes[uid]+=len(seq)
    main=select(data,sizes,"primary")
    cells={}
    for c,group in data.items():
        for u,seq in group.items():
            test=u in main.get(c,{})
            size=len(seq)
            include={"primary":False,"two":size==2,"triple":size>2,
                     "multi":size>=2,"one":size==1,"all":True}[mode]
            if test or include:
                cells[(("P" if test else "E")+c,u)]=tuple(sorted(t for t,_ in seq))
    return cells


def identities(c,u,t):
    return (0,c,u),(1,c,t),(2,u,t)


def margins(cells):
    counts=Counter()
    for (c,u),words in cells.items():
        for t in words:
            counts.update(identities(c,u,t))
    return counts


def primary(cell):
    return cell[0][0]=="P"


def different(words):
    assert len(words)==2
    return int(words[0]!=words[1])


class Table:
    def __init__(self,cells):
        self.cells=cells
        self.main=[cell for cell in cells if primary(cell)]
        self.margins=margins(cells)
        self.sizes=Counter(c for c,u in self.main)
        self.den=lcm(*(2*n*(n-1) for n in self.sizes.values()))
        self.coeff={c:self.den*(2*n-1)//(2*n*(n-1)) for c,n in self.sizes.items()}
        self.constant=sum(comb(2*n,2)*(self.den//(2*n*(n-1))) for n in self.sizes.values())
        for (k,c,t),amount in self.margins.items():
            if k==1 and c in self.sizes:
                n=self.sizes[c]
                self.constant-=comb(amount,2)*(self.den//(2*n*(n-1)))
        self.norm=self.den*len(self.sizes)
        self.observed=self.cost(cells)
        self.initial=self.constant-self.observed
        assert F(self.initial,self.norm)==self.direct(cells)
        by_word=defaultdict(set)
        for k,c,t in self.margins:
            if k in (1,2):
                by_word[k,c].add(t)
        self.eq=defaultdict(list)
        self.start={}
        lo,hi={},{}
        for (c,u),words in sorted(self.cells.items()):
            for t in sorted(by_word[1,c]&by_word[2,u]):
                v=c,u,t
                keys=identities(*v)
                self.start[v]=words.count(t)
                lo[v]=0
                hi[v]=min(self.margins[k] for k in keys)
                for k in keys:
                    self.eq[k].append(v)
        assert self.eq.keys()==self.margins.keys()
        self.lo,self.hi=lo,hi
        assert propagate(self.margins,self.eq,lo,hi)
        assert all(lo[v]<=s<=hi[v] for v,s in self.start.items())
        self.free={v for v in lo if lo[v]<hi[v]}
        self.mutable={v[:2] for v in self.free}
        self.active=sorted(set(self.main)&self.mutable)
        self.blocks=components(self.eq,self.free)
        self.fixed=self.cost({k:v for k,v in self.cells.items() if k not in self.mutable})

    def cost(self,table):
        return sum(self.coeff[c]*different(s) for (c,u),s in table.items()
                   if primary((c,u)))

    def direct(self,assignment):
        """Directly count changes with and without the ID pairing."""
        per=defaultdict(list)
        for k,v in assignment.items():
            if primary(k):
                per[k[0]].append(v)
        total=F(0)
        for values in per.values():
            n=len(values)
            out=sum(x!=y for i,pair in enumerate(values) for q in values[:i]
                    for x in pair for y in q)
            total+=F(out,2*n*(n-1))-F(sum(map(different,values)),n)
        return total/len(per)

    def check(self,assignment,cost):
        assert sorted(assignment)==sorted(self.cells)
        assert margins(assignment)==self.margins
        assert self.cost(assignment)==cost
        assert self.direct(assignment)==F(self.constant-cost,self.norm)

    def possible(self,cell):
        """Every surviving unordered pair at a scored cell."""
        vs=self.eq[(0,*cell)]
        for a,b in combinations_with_replacement([v for v in vs if self.hi[v]],2):
            if all(self.lo[v]<=int(a==v)+int(b==v)<=self.hi[v] for v in vs):
                yield (a[2],b[2])

    def unary(self):
        lo=hi=self.fixed
        for cell in self.active:
            values=[self.coeff[cell[0]]*different(pair) for pair in self.possible(cell)]
            lo+=min(values)
            hi+=max(values)
        return lo,hi


def propagate(rhs,eq,lo,hi):
    changed=True
    while changed:
        changed=False
        for k,s in eq.items():
            lower=sum(lo[v] for v in s)
            upper=sum(hi[v] for v in s)
            if not lower<=rhs[k]<=upper:
                return False
            for v in s:
                a=max(lo[v],rhs[k]-upper+hi[v])
                b=min(hi[v],rhs[k]-lower+lo[v])
                if a>b:
                    return False
                if a!=lo[v] or b!=hi[v]:
                    lo[v],hi[v]=a,b
                    changed=True
    return True


def components(eq,free):
    links=defaultdict(list)
    for vals in eq.values():
        active=[k for k in vals if k in free]
        for k in active[1:]:
            links[k].append(active[0])
            links[active[0]].append(k)
    left=set(free)
    blocks=[]
    while left:
        k=min(left)
        left.remove(k)
        part={k}
        todo=[k]
        while todo:
            v=todo.pop()
            for u in links[v]:
                if u in left:
                    left.remove(u)
                    part.add(u)
                    todo.append(u)
        blocks.append(sorted(part))
    return sorted(blocks,key=len,reverse=True)


def enumerate_block(tab,block):
    """Use equality propagation on this connected component only."""
    selected=set(block)
    keys={key for v in block for key in identities(*v)}
    eq={key:[v for v in tab.eq[key] if v in selected] for key in sorted(keys)}
    rhs={key:tab.margins[key]-sum(tab.lo[v] for v in tab.eq[key] if v not in selected)
         for key in eq}
    local=sorted({v[:2] for v in block})
    def search(lo,hi):
        if not propagate(rhs,eq,lo,hi):
            return
        v=next((k for k in block if lo[k]!=hi[k]),None)
        if v is None:
            yield lo
        else:
            for x in range(lo[v],hi[v]+1):
                yield from search({**lo,v:x},{**hi,v:x})
    stats=Counter()
    slots=Counter()
    solutions=[]
    for part in search({v:tab.lo[v] for v in block},{v:tab.hi[v] for v in block}):
        patch={}
        multiplicity=1
        for cell in local:
            vals=tab.eq[(0,*cell)]
            counts=[part.get(v,tab.lo[v]) for v in vals]
            multiplicity*=factorial(sum(counts))//prod(factorial(c) for c in counts)
            patch[cell]=tuple(v[2] for v,k in zip(vals,counts) for _ in range(k))
        cost=tab.cost(patch)
        stats[cost]+=1
        slots[cost]+=multiplicity
        solutions.append(patch)
    assert solutions
    return stats,slots,solutions


def mix(a,b):
    c=Counter()
    for x,m in a.items():
        for y,n in b.items():
            c[x+y]+=m*n
    return c


def enumerate_small(tab):
    freq=Counter({tab.fixed:1})
    labeled=Counter({tab.fixed:1})
    endpoints=[tab.cells.copy(),tab.cells.copy()]
    change=set()
    for block in tab.blocks:
        assert len(block)<=250
        f,g,solutions=enumerate_block(tab,block)
        freq=mix(freq,f)
        labeled=mix(labeled,g)
        for i,op in enumerate((min,max)):
            endpoints[i].update(op(solutions,key=tab.cost))
        for sol in solutions:
            change.update(k for k in sol if primary(k) and tab.cells[k]!=sol[k])
    for assignment,goal in zip(endpoints,[min(freq),max(freq)]):
        tab.check(assignment,goal)
    assert tab.observed in freq and set(freq)==set(labeled)
    return freq,labeled,len(change)


def run(src,out):
    out.mkdir(parents=True,exist_ok=True)
    groups=load(src)[1]
    rows=[]
    dists=[]
    for lang,data in groups.items():
        if lang=="Himba":
            continue
        modes=MODES if lang=="French" else ("primary","all")
        for mode in modes:
            tab=Table(subset(data,mode))
            lo,hi=tab.unary()
            row=dict(sample=lang,mode=mode,rows=sum(map(len,tab.cells.values())),
                     scored=len(tab.main),variables=len(tab.start),free=len(tab.free),
                     unfixed_main=len(tab.active),components=len(tab.blocks),
                     largest=max(map(len,tab.blocks),default=0),constant=tab.constant,
                     units=tab.norm,observed=tab.observed,observed_gain=float(F(tab.initial,tab.norm)),
                     independent_min=float(F(tab.constant-hi,tab.norm)),
                     independent_max=float(F(tab.constant-lo,tab.norm)))
            rows.append(row)
            print(lang,mode,row["unfixed_main"],row["independent_min"],flush=True)
            if row["largest"]>250 or (lang!="French" and mode!="primary"):
                continue
            f,g,changed=enumerate_small(tab)
            p=F(sum(t for v,t in g.items() if v<=tab.observed),sum(g.values()))
            for cost in sorted(f):
                dists.append(dict(sample=lang,mode=mode,changed_possible=changed,cost=cost,
                                  contrast=float(F(tab.constant-cost,tab.norm)),
                                  tables=f[cost],relative_slot_count=g[cost],
                                  probability=str(F(g[cost],sum(g.values()))),
                                  upper_tail=str(p)))
            print("exact",sum(f.values()),len(f),changed,float(p),
                  [float(F(tab.constant-z,tab.norm)) for z in [max(f),min(f)]],flush=True)
    save(out,"bounds",rows)
    save(out,"distribution",dists)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run(Path(sys.argv[1]),Path(sys.argv[2]))
