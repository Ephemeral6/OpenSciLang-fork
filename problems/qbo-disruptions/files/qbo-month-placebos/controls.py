"""Small exact brute-force controls for the paired-month solver."""
from itertools import combinations
from pathlib import Path
from random import Random
import sys
from tempfile import TemporaryDirectory
from pairs import solve, write


def brute(data, targets, delta):
    # Construct literal candidate anchor sets and test the entire upward closure.
    a, b = targets
    v, w = list(data[a].values()), list(data[b].values())
    yes = total = 0
    for left in combinations(v,len(v)//2+1):
        for right in combinations(w,len(w)//2+1):
            total += 1
            ok = True
            for m, rec in data.items():
                if m in targets:
                    continue
                hits = sum(any(max(p-q for p,q in zip(x,y)) <= delta
                               for x in left+right) for y in rec.values())
                if 2*hits > len(rec):
                    ok = False
                    break
            yes += int(ok)
    return yes, total


def run(exe, out):
    rng = Random(71013)
    examples = []
    dates = [f"2000-{j:02d}" for j in range(1,6)]
    for title, iso in [("identical", [0]*5), ("two high", [3,3,1,1,1]),
                       ("three high",[3,3,3,1,1])]:
        examples.append((title,{m:{f"s{k}":(x,x,x,x) for k in range(5)} for m,x in zip(dates,iso)}))
    for n in range(8):
        examples.append((f"random{n}", {m:{f"s{k}":tuple(rng.randint(-3,3) for _ in range(4))
                             for k in range(5+int(n%2 and j%2))} for j,m in enumerate(dates)}))
    # Complementary orders give an antichain: each pair can be isolated at zero.
    examples.append(("incomparable",{m:{f"s{k}":(j,-j,0,0) for k in range(5)}
                                    for j,m in enumerate(dates)}))
    tests = []
    out.mkdir(exist_ok=True,parents=True)
    with TemporaryDirectory(dir=out) as scratch:
        for tag,case in examples:
            for delta in (0,1,2):
                verdicts = solve(exe, case, delta, Path(scratch)/"case.csv")
                for a,b in combinations(dates,2):
                    hits, total = brute(case, (a,b), delta)
                    key = (int(a.replace("-","")),int(b.replace("-","")))
                    assert verdicts[key] == int(hits>0)
                    if tag == "identical":
                        assert hits == 0
                    if tag == "incomparable" and delta == 0:
                        assert hits == total
                    if tag == "two high" and (a,b) == tuple(dates[:2]):
                        assert hits == (total if delta<2 else 0)
                    tests.append(dict(case=tag, distance=delta, date1=a, date2=b,
                                      feasible=verdicts[key], passing_choices=hits, trials=total))
    write(out, "controls", tests)
    print(len(tests),sum(r["trials"] for r in tests),sum(r["feasible"] for r in tests))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    run(Path(sys.argv[1]),Path(sys.argv[2]))
