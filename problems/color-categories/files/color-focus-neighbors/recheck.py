"""Read the compact WCS focus coordinates and audit the main table independently."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations
from pathlib import Path
from statistics import mean, pvariance
from zipfile import ZipFile
import csv
import re
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"color-four-chip-cycle"))
from verify import load as read_names


def controls():
    from focal import scores, shells
    for right,expected in [("bg",0),("gb",2)]:
        left="bg"
        tv=sum(abs(left.count(k)-right.count(k)) for k in "bg")/4
        assert tv==0 and sum(a!=b for a,b in zip(left,right))==expected
    assert shells({0},{0,1})[1]==frozenset({39,40})
    assert 2 in shells({0},{0,1})[2]
    assert not shells({0},{1,39,40})[1]
    assert shells({0,1},{0,1})[1]==frozenset({39,40,2,41})
    for n in range(2,7):
        for typ in ("aligned","reversed","constant","mixed"):
            def value(i,j):
                if typ=="aligned":
                    return F(int(i==j))
                if typ=="reversed":
                    return F(int(i!=j))
                if typ=="constant":
                    return F(2,5)
                return F((i*i+3*j+i*j)%7,6)
            mat = [[value(i,j) for j in range(n)] for i in range(n)]
            dist=[]
            for p in permutations(range(n)):
                self_score=mean(mat[i][p[i]] for i in range(n))
                other=mean(mat[i][p[j]] for i in range(n) for j in range(n) if j!=i)
                dist.append(self_score-other)
            _,_,gap,var=scores(mat)
            assert mean(dist)==0 and pvariance(dist)==var and dist[0]==gap
            if typ!="mixed":
                assert gap==dict(aligned=1,reversed=-1,constant=0)[typ]
    print("two chips, masks, exact permutation moments n=2..6 passed")


def expand(code):
    assert re.fullmatch(r"(?:[A-J][0-9.,]+)+",code)
    result=set()
    for row,content in re.findall(r"([A-J])([0-9.,]+)",code):
        for part in content.split(","):
            ends=list(map(int,part.split("..")))
            assert 1<=len(ends)<=2 and 0<=ends[0]<=ends[-1]<=40
            result.update(row+str(j) for j in range(ends[0],ends[-1]+1))
    return result


def joint(codes,expected):
    large={t:r for t,r in codes.items() if len(r)>=10}
    # Row objects refer to one full naming chart per speaker.
    signatures=defaultdict(dict)
    rows={}
    original=F(0)
    for term,people in large.items():
        m=len(people)
        for row,shell in people:
            rows[id(row)]=row
            signatures[id(row)][term]=shell
            mine=F(sum(row[p]==term for p in shell),len(shell))
            other=F(sum(r[p]==term for r,_ in people if r is not row for p in shell),
                    (m-1)*len(shell))
            original+=(mine-other)/(m*len(large))
    assert f"{float(original):.10f}"==expected["observed"]
    delta,v=F(0),F(0)
    for keys in set(map(frozenset,signatures.values())):
        ids=[i for i in signatures if keys==signatures[i].keys()]
        n=len(ids)
        if n<2:
            continue
        # Difference between the true diagonal and a given replacement.
        costs=[]
        for i in ids:
            line=[]
            for j in ids:
                line.append(sum(F(sum((rows[i][p]==t)-(rows[j][p]==t) for p in signatures[i][t]),
                                  len(signatures[i][t])*(len(large[t])-1)*len(large))
                                for t in keys))
            costs.append(line)
            delta+=mean(line)
        # Center across columns, then use pairwise row distances.
        for a,b in combinations(costs,2):
            dif=[x-y for x,y in zip(a,b)]
            v+=pvariance(dif)/(n-1)
    assert delta==F(expected["centered_exact"]) and v==F(expected["variance_exact"])
    return delta,v


def run(path,directory):
    controls()
    names=read_names(path)
    grid={row+str(j) for row in "BCDEFGHI" for j in range(1,41)}
    seen=defaultdict(set)
    compact=defaultdict(set)
    from_exp=defaultdict(set)
    individuals=defaultdict(list)
    with ZipFile(path) as f:
        def rows(name):
            raw=f.read("WCS-Data-20110316/"+name+".txt").decode("utf-8")
            return csv.reader(raw.splitlines(),delimiter="\t",quoting=csv.QUOTE_NONE)
        for i,person,k,code,s in rows("foci"):
            locations=expand(s)
            compact[i,person,k,code].update(locations)
            seen[int(i),code].update(locations)
            individuals[int(i),person,code].append(locations)
        for i,person,k,code,chip in rows("foci-exp"):
            from_exp[i,person,k,code].add(chip)
    assert compact==from_exp and len(compact)==18170
    assert sum(map(len,compact.values()))==110784
    print("compact ranges reproduced all expanded positions")
    def distance(p,q):
        v=abs(int(p[1:])-int(q[1:]))
        return abs(ord(p[0])-ord(q[0]))+min(v,40-v)

    by_language=defaultdict(lambda:defaultdict(list))
    for (lang,person,word),records in individuals.items():
        if len(records)!=1 or not records[0]<=grid:
            continue
        row=names[lang].get(person,{})
        if set(row)!=grid or None in row.values() or list(row.values()).count(word)<5:
            continue
        shell=[p for p in grid-seen[lang,word] if min(distance(p,q) for q in records[0])==1]
        if shell:
            by_language[lang][word].append((row,shell))
    assert sum(len(x) for codes in by_language.values() for x in codes.values())==6606
    with (directory/"languages.csv").open(encoding="utf-8",newline="") as f:
        ref={int(row["language"]):row for row in csv.DictReader(f)}
    with (directory/"joint.csv").open(encoding="utf-8",newline="") as f:
        extra={int(row["language"]):row for row in csv.DictReader(f)}
    gaps, variances = [], []
    joint_results=[]
    for lang,codes in by_language.items():
        n=max(map(len,codes.values()))
        if n<10:
            continue
        joint_row=extra.pop(lang)
        joint_results.append((joint_row["name"],*joint(codes,joint_row)))
        word=min(k for k,items in codes.items() if len(items)==n)
        people=codes[word]
        ref_row=ref.pop(lang)
        assert word==ref_row["code"] and n==int(ref_row["m"])
        assert sum(len(q) for r,q in people)==int(ref_row["shell_positions"])
        z=[[F(sum(row[c]==word for c in shell),len(shell)) for row,_ in people]
           for _,shell in people]
        gap=sum(z[i][i]+z[j][j]-z[i][j]-z[j][i]
                for i,j in combinations(range(n),2))/(n*(n-1))
        rows_mean=list(map(mean,z))
        cols_mean=list(map(mean,zip(*z)))
        grand=mean(rows_mean)
        variance=sum((x-rows_mean[i]-cols_mean[j]+grand)**2
                     for i,row in enumerate(z) for j,x in enumerate(row))/(n-1)**3
        assert gap==F(ref_row["gap_exact"]) and variance==F(ref_row["variance_exact"])
        assert f"{float(mean(z[j][j] for j in range(n))):.10f}"==ref_row["own"]
        gaps.append(gap)
        variances.append(variance)
    assert not ref and not extra and len(gaps)==73
    total=sum(gaps)
    v=sum(variances)
    print("exact matches",len(gaps),"mean gap",float(mean(gaps)),"bound",float(v/(v+total**2)))
    leave=[(float((total-g)/(len(gaps)-1)),float((v-r)/(v-r+(total-g)**2)))
           for g,r in zip(gaps,variances)]
    print("delete one language",[(min(x),max(x)) for x in zip(*leave)])


    _,d,q=zip(*joint_results)
    print("joint checks",len(d),"gap",float(mean(d)),"variance sum",float(sum(q)))
    total,v=sum(d),sum(q)
    cuts=[(float((v-r)/(v-r+(total-g)**2)),name) for name,g,r in joint_results]
    print("joint drop-one",min(cuts),max(cuts),sum(x>=.05 for x,_ in cuts))


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
