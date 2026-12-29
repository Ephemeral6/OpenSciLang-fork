"""Rebuild the parent and read each candidate from each starting state.
Independent of the C++ search. No model or network.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import sys


def mass(groups):
    return sum(x*x for x in Counter(groups).values())


def verify(path,pilot,cache):
    sys.path.insert(0,str(pilot))
    from cache_worlds import get
    from audit import scan,UNIVERSE
    data=json.loads(path.read_bytes())
    rows=[r for r in data["rows"] if r["picked"]]
    cases=[v for b in data["blocks"] for v in b["cases"]]
    assert len(cases)==len(rows)==40
    jobs=[dict(n=8,moves=t[side]["moves"]) for t in cases for side in ("A","B")]
    checked=0
    for i,(w,base,group,stats) in enumerate(get(cache,"cases",jobs)):
        obj=cases[i//2]
        ref=rows[i//2]
        assert ref["id"]==obj["id"]
        side="AB"[i%2]
        q=obj[side]
        assert q["moves"]==w["moves"] and mass(group)==ref["truth"]
        assert q["counts"][0]==mass(base)==ref["before"]
        moves=[v for pair in w["moves"] for v in pair]
        mobile=[0 if any(key in word for key in moves) else j for j,word in enumerate(UNIVERSE,1)]
        assert mass(mobile)==ref["mobile"]
        gains=[]
        for j,t in enumerate(obj["tables"]):
            assert all(scan(a,t)==scan(b,t) for a,b in w["moves"])
            tag=[scan(s,t) for s in UNIVERSE]
            assert mass(zip(group,tag))==mass(group)
            assert mass(zip(mobile,tag))==ref["equal"]["mobile_left"][j]
            assert mass(zip(base,tag))==q["counts"][j+1]
            gains.append(mass(base)-q["counts"][j+1])
        assert gains[0]!=gains[1] and 100*abs(gains[0]-gains[1])>=3*mass(base)
        assert q["winner"]=="AB"[gains.index(max(gains))]
        if side=="B":
            a,b=obj["A"]["counts"],obj["B"]["counts"]
            assert a==[b[0],b[2],b[1]]
            checked+=1
            if checked%5==0:
                print("verified pairs",checked,flush=True)
    assert checked==40
    print("All 80 contexts, legal options, counts and reversals checked.")


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("path",type=Path,nargs="?",default=Path("twins.json"))
    ap.add_argument("--pilot",type=Path,default=Path("../bead-lesson-pilot"))
    ap.add_argument("--cache",type=Path,default=Path("cache"))
    verify(**vars(ap.parse_args()))
