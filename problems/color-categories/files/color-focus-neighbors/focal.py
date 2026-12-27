"""WCS focus and naming tasks. Reconstruct individual sets only in memory."""
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from fractions import Fraction as F
from io import TextIOWrapper
from itertools import combinations
from pathlib import Path
from statistics import mean
import sys
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/"color-switch-counts"))
from wcs import parse_archive, POSITIONS

COORD = {a+str(b):j for j,(a,b) in enumerate(POSITIONS)}
assert len(COORD)==320


def ring(i,j):
    a = abs(i % 40-j % 40)
    return abs(i//40-j//40)+min(a,40-a)


ADJ = [frozenset(j for j in range(320) if ring(i,j)==1) for i in range(320)]


def shells(focus, forbidden, n=4):
    front = set(focus)
    seen = set(front)
    result = [frozenset(front)]
    for _ in range(n):
        front = set().union(*(ADJ[t] for t in front))-seen
        seen.update(front)
        # Mask after finding the distance. Do not turn holes into barriers.
        result.append(frozenset(front-forbidden))
    return tuple(result)


@dataclass(frozen=True)
class Trial:
    use: frozenset
    targets: tuple
    ambiguous_seq: bool
    person: str = field(default="", repr=False)


def reports(path):
    with ZipFile(path) as f:
        def read(name):
            with TextIOWrapper(f.open("WCS-Data-20110316/"+name+".txt"),encoding="utf-8") as s:
                for line in s:
                    yield line.rstrip("\r\n").split("\t")
        raw = list(read("foci"))
        dictionary = defaultdict(set)
        for lang, _, word, code in read("dict"):
            if lang!="#LNUM":
                dictionary[int(lang),code].add(word)
        entries = defaultdict(set)
        union = defaultdict(set)
        stats = Counter(records=len(raw))
        for i,r,k,t,v in read("foci-exp"):
            stats["expanded"]+=1
            assert v not in entries[i,r,k,t]
            entries[i,r,k,t].add(v)
            if v in COORD:
                stats["chromatic"]+=1
                union[int(i),t].add(COORD[v])
            elif v[1:]=="0":
                stats["column_zero"]+=1
            else:
                assert v[0] in "AJ" and 1<=int(v[1:])<=40
                stats["outer"]+=1
        assert set(entries)=={tuple(r[:4]) for r in raw}
        serial = Counter(tuple(r[:3]) for r in raw)
        counts = Counter((int(i),r,t) for i,r,k,t,_ in raw)
        stats["person_code_keys"]=len(counts)
        stats["focus_people"]=len({(i,r)for i,r,t in counts})
        stats["focus_serial_collisions"]=sum(n>1 for n in serial.values())
        stats["expanded_unique_keys"]=len(entries)
        stats["unmatched_people"]=len({(i,r)for i,r,t in counts}-
                                      {(int(i),r)for i,r,_,_ in read("term")})
        grouped = defaultdict(list)
        for i,r,k,t,_ in raw:
            vv=entries[i,r,k,t]
            multi=counts[int(i),r,t]>1
            grouped[int(i)].append((r,t,vv,multi,serial[i,r,k]>1))
    return grouped, union, dictionary, stats


def survey(path, relaxed=False):
    raw, mask, dictionary, totals = reports(path)
    for i,name,st,table in parse_archive(path, range(1,111),relaxed):
        people = set.intersection(*(set(table[p]) for p in POSITIONS))
        wordsets = defaultdict(set)
        for who in people:
            for c,p in enumerate(POSITIONS):
                wordsets[who,table[p][who]].add(c)
        groups = defaultdict(list)
        counts = Counter()
        for who, term, points, multi, serial in raw[i]:
            labels = dictionary[i,term]
            if multi:
                counts["repeat"]+=1
            elif not points.issubset(COORD):
                counts["other_positions"]+=1
            elif (not labels or term in {"","??"} or labels & {"blank","??","unknown","unclear"}
                  or (not relaxed and len(labels)!=1)):
                counts["code"]+=1
            elif who not in people:
                counts["no_complete_row"]+=1
            elif len(wordsets[who,term]) < 5:
                counts["too_rare"]+=1
            else:
                f = frozenset(COORD[v] for v in points)
                targets = shells(f,mask[i,term])
                if targets[1]:
                    counts["eligible"]+=1
                    groups[term].append(Trial(frozenset(wordsets[who,term]),targets,serial,who))
                else:
                    counts["empty_shell"]+=1
        assert sum(counts.values())==len(raw[i])
        totals.update(counts)
        yield i,name,len(people),groups,counts
    print("relaxed" if relaxed else "strict",dict(totals))


def choose(groups, minimum=10):
    eligible = [t for t in groups if len(groups[t])>=minimum]
    return min(eligible,key=lambda t:(-len(groups[t]),t)) if eligible else None


def matrix(people, radius=1):
    return [[F(len(row.targets[radius]&other.use),len(row.targets[radius]))
             for other in people] for row in people]


def scores(a):
    m = len(a)
    assert m>=2 and all(len(r)==m for r in a)
    row_sums = [sum(v) for v in a]
    total = sum(row_sums)
    trace = sum(r[i] for i,r in enumerate(a))
    own = trace/m
    peer = (total-trace)/(m*(m-1))
    # Squared Frobenius norm after double centering without constructing the matrix.
    mass = (sum(x*x for r in a for x in r)-sum(x*x for x in row_sums)/m
            -sum(sum(col)**2 for col in zip(*a))/m+total**2/(m*m))
    assert mass>=0 and trace-total/m==(m-1)*(own-peer)
    return own,peer,own-peer,mass/(m-1)**3


def paired(people, kind, radius=1):
    a=matrix(people,radius)
    delta=[]
    for i,j in combinations(range(len(people)),2):
        u,v=len(people[i].use),len(people[j].use)
        if kind=="equal" and u!=v:
            continue
        if kind=="near" and 10*abs(u-v)>max(u,v):
            continue
        delta.append((a[i][i]+a[j][j]-a[i][j]-a[j][i])/2)
    return len(delta), mean(delta) if delta else None


def cantelli(differences, variances):
    s = sum(differences)
    v = sum(variances)
    return v/(v+s*s) if s>0 else F(1)
