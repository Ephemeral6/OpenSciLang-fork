"""Language-balanced contrasts. Individuals are used internally, not saved."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from statistics import mean, median, stdev
import csv

from focal import Trial, survey, choose, matrix, scores, paired, cantelli, ADJ


def dec(x):
    return f"{float(x):.10f}"


def csvfile(directory, title, header, rows):
    with (directory/title).open("x", encoding="utf-8", newline="") as stream:
        w = csv.writer(stream,lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def remask(items, field):
    out = []
    for p in items:
        targets = field(p)
        if targets:
            out.append(Trial(p.use,(p.targets[0],targets),p.ambiguous_seq))
    return out


def main(archive,out):
    out.mkdir(parents=True,exist_ok=False)
    series, matches = defaultdict(list), defaultdict(list)
    languages, selection = [], []
    for relaxed in (False,True):
        for i,name,n,groups,excluded in survey(archive,relaxed):
            term = choose(groups)
            if not relaxed:
                selection.append([i,name,n,term or "",len(groups[term]) if term else 0,
                                  *(excluded[t] for t in ("repeat","other_positions","code",
                                    "no_complete_row","too_rare","empty_shell","eligible"))])
            if term is None:
                continue
            people = groups[term]

            def add(tag, items, radius=1, minimum=5):
                good = [p for p in items if p.targets[radius]]
                if len(good) < minimum:
                    return
                result = scores(matrix(good,radius))
                series[tag].append((i,len(good),result))
                return result

            if relaxed:
                add("relaxed",people)
                continue
            self0,other0,gap0,var0 = add("focus",people,0)
            own,other,gap,var = add("main",people)
            pp,check = paired(people,"all")
            assert check==gap
            languages.append([i,name,term,len(people),sum(len(p.targets[0])==1 for p in people),
                              sum(len(p.targets[1]) for p in people),pp,*map(dec,
                              [self0,other0,gap0,own,other,gap,var]),str(gap),str(var)])
            for k in [2,3,4]:
                add("distance"+str(k),people,k)
            balanced = [p for p in people if all(p.targets)]
            for k in range(5):
                add(f"common{k}",balanced,k)
            add("single",[p for p in people if len(p.targets[0])==1])
            add("unique_serial",[p for p in people if not p.ambiguous_seq])
            for direction in ("hue","lightness"):
                def targets(item):
                    return frozenset(j for j in item.targets[1] if any(
                        j in ADJ[v] and (j//40==v//40)==(direction=="hue") for v in item.targets[0]))
                add(direction,remask(people,targets))
            eligible = [g for g in groups.values() if len(g)>=10]
            for k in [0,1]:
                values = [scores(matrix(g,k)) for g in eligible]
                comb = tuple(mean(v[t] for v in values) for t in range(3))
                # People may occur in several terms. No independent-term variance.
                series[f"terms{k}"].append((i,sum(map(len,eligible)),(*comb,None)))
            for match in ["near","equal"]:
                for k in [0,1]:
                    count, v = paired(people,match,k)
                    if count:
                        matches[f"{match}{k}"].append((i,count,v))
    csvfile(out,"filters.csv",["language","name","complete","selected_code","selected_n",
            "repeat","other_positions","code_issues","incomplete_link","rare","masked_out","eligible"],selection)
    csvfile(out,"languages.csv",["language","name","code","m","single","shell_positions",
            "unordered_pairs","focus_own","focus_peer","focus_gap","own","peer","gap",
            "permutation_variance","gap_exact","variance_exact"],languages)
    rows = []
    for key, values in series.items():
        labels,n,stats = zip(*values)
        a,b,v,q = list(zip(*stats))
        valid = all(t is not None for t in q)
        null_se = float(sum(q))**.5/len(q) if valid else None
        bound = cantelli(v,q) if valid else None
        rows.append([key,len(values),sum(n),dec(mean(a)),dec(mean(b)),dec(mean(v)),
                     dec(median(v)),sum(x>0 for x in v),sum(x==0 for x in v),sum(x<0 for x in v),
                     dec(stdev(map(float,v))/len(v)**.5),dec(null_se) if valid else "",
                     dec(bound) if valid else ""])
        print(key,len(values),sum(n),*(round(float(x),6) for x in (mean(a),mean(b),mean(v))),
              sum(x>0 for x in v),round(float(bound),6) if valid else "")
    csvfile(out,"summary.csv",["variant","languages","memberships","own","peer","gap","median_gap",
            "positive","ties","negative","between_se","reference_sd","cantelli"],rows)
    rows=[]
    for key, values in matches.items():
        _, n, v = zip(*values)
        rows.append([key,len(n),sum(n),dec(mean(v)),dec(sum(a*b for a,b in zip(n,v))/sum(n)),
                     sum(x>0 for x in v),sum(x==0 for x in v),sum(x<0 for x in v)])
        print(*rows[-1])
    csvfile(out,"quota.csv",["variant","languages","pairs","language_mean","pair_mean",
                             "positive","ties","negative"],rows)


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("archive",type=Path)
    parser.add_argument("directory",type=Path)
    a=parser.parse_args()
    main(a.archive,a.directory)
