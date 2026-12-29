"""Post hoc: can ranking displayed values while avoiding ties get close?
This script uses no first or second model identities as features.
"""
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from statistics import mean
from menu import score,read


def admissible(w,card,k):
    d,*rows=card["table"]
    def apply(q,word):
        for c in word[::1 if d=="L" else -1]:
            q=int(rows["ABC".index(c)][q])
        return q
    return all(apply(q,x)==apply(q,y) for q in range(min(k,len(rows[0])))
               for x,y in w["moves"])


def main():
    decks=read(Path("menus.json"))
    s=read(Path("sessions.json"))
    stats=Counter()
    gaps={a:[] for a in ("N","V","Q","VQ")}
    heur={(k,skip):[] for k in range(9) for skip in (False,True)}
    fail=Counter()
    removed=Counter()
    for b,sheet in enumerate(decks.values(),1):
        order=s[f"M{b}-draw"]["arms"]
        orig={a:json.loads(s[f"M{b}s{i}_1"]["answer"])["pick"] for i,a in enumerate(order,1)}
        final={a:json.loads(s[f"M{b}s{i}_2"]["answer"])["pick"] for i,a in enumerate(order,1)}
        for j,w in enumerate(sheet):
            m=w["menu"]
            display={i:float(f"{v['raw']/w['before']:.5f}") for i,v in enumerate(m,1)}
            best=score(w,w["select"]["oracle"])[0]
            top=set(w["select"]["screened"])
            raw=set(w["select"]["raw"])
            if score(w,w["select"]["raw"])[1]=="invalid":
                stats["raw_fails"]+=1
            for a in gaps:
                chosen=final[a][j]
                num,status=score(w,chosen)
                assert status=="valid"
                gaps[a].append(Fraction(best-num,w["before"]))
                stats[a+"_opt"]+=num==best
                stats[a+"_same_as_screen"]+=set(chosen)==top
                stats[a+"_same_as_raw"]+=set(chosen)==raw
                stats[a+"_changed"]+=set(chosen)!=set(orig[a][j])
                stats[a+"_single"]+=len(chosen)==1
                stats[a+"_tie"]+=len(chosen)==2 and display[chosen[0]]==display[chosen[1]]
            stats["Q_same_VQ"]+=set(final["Q"][j])==set(final["VQ"][j])
            for i,l in combinations(display,2):
                if display[i]!=display[l] or m[i-1]["error"] or m[l-1]["error"]:
                    continue
                if display[i]==0:
                    continue
                stats["equal_positive_Q"]+=1
                stats["redundant"]+=score(w,[i,l])[0]==max(m[i-1]["raw"],m[l-1]["raw"])
            ranked=sorted(display,key=lambda i:-display[i])
            for k in range(9):
                keep=[i for i in ranked if admissible(w,m[i-1],k)]
                removed[k]+=len(ranked)-len(keep)
                if k==8:
                    assert set(keep)=={i for i in ranked if not m[i-1]["error"]}
                for skip in (False,True):
                    pick=keep[:1]
                    for i in keep[1:]:
                        if not skip or display[pick[0]]!=display[i]:
                            pick.append(i)
                            break
                    num,status=score(w,pick)
                    fail[k,skip]+=status=="invalid"
                    heur[k,skip].append(Fraction(num,w["before"]))
    print(json.dumps(dict(counts=stats,headroom={a:float(mean(v)) for a,v in gaps.items()},
              checks=[dict(starts=k,distinct=skip,invalid=fail[k,skip],removed=removed[k],
                           mean=float(mean(v))) for (k,skip),v in heur.items()]),indent=1))


if __name__=="__main__":
    main()
