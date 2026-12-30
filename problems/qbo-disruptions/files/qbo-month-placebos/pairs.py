"""Process the archive of candidate date pairs and fixed perturbation gaps."""
from pathlib import Path
from itertools import combinations
import csv
import sys
import subprocess

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"qbo-monotone-margin"))
from boxes import inputs, write, TARGET

CUT = 10_084_189_155
SETTINGS = {"zero":0, "five_cm":3_000_000_000, "open":CUT-1, "closed":CUT}
LABEL = tuple(int(m.replace("-", "")) for m in TARGET)


def serialize(pool, delta):
    lines = [f"{len(pool)} {delta}"]
    for m, obs in sorted(pool.items()):
        lines.append(m.replace("-", "")+" "+str(len(obs)))
        for code, x in sorted(obs.items()):
            lines.append(" ".join(map(str, x)))
    return ("\n".join(lines)+"\n").encode("ascii")


def solve(exe, data, delta, file):
    p = subprocess.run([str(Path(exe).resolve())], input=serialize(data,delta),
                       stdout=subprocess.PIPE, check=True)
    file.write_bytes(p.stdout.replace(b"\r\n", b"\n"))
    with file.open(encoding="utf8") as f:
        rows = list(csv.DictReader(f))
    return {(int(v["one"]), int(v["two"])):int(v["feasible"]) for v in rows}


def distance(a, b):
    return 12*(b//100-a//100)+b%100-a%100


def summarize(field, data, levels):
    tags = sorted(int(t.replace("-", "")) for t in data)
    pair_ids = list(combinations(tags, 2))
    assert all(set(d) == set(pair_ids) for d in levels.values())
    assert [d[LABEL] for d in levels.values()] == [1,1,1,0]
    for a, b in zip(list(levels.values()), list(levels.values())[1:]):
        assert all(a[x]>=b[x] for x in pair_ids)
    scopes = {"all":lambda a,b:True, "exclude_pair":lambda a,b:(a,b)!=LABEL,
              "neither":lambda a,b:a not in LABEL and b not in LABEL,
              "both_dec":lambda a,b:a%100==b%100==12,
              "dec_neither":lambda a,b:a%100==b%100==12 and a not in LABEL and b not in LABEL,
              "same_month":lambda a,b:a%100==b%100,
              "48_months":lambda a,b:distance(a,b)==48,
              "48_dec":lambda a,b:distance(a,b)==48 and a%100==12,
              "48_dec_neither":lambda a,b:distance(a,b)==48 and a%100==12 and a not in LABEL and b not in LABEL,
              "later":lambda a,b:a>=201511}
    out = []
    for name, ok in scopes.items():
        cases = [x for x in pair_ids if ok(*x)]
        r = {k:sum(d[t] for t in cases) for k,d in levels.items()}
        assert r["open"] >= r["closed"]
        out.append(dict(pool=field, subset=name, pairs=len(cases), **r, tie=r["open"]-r["closed"]))
    return out


def run(root, exe, out):
    out.mkdir(exist_ok=True, parents=True)
    summary, inventory, decembers = [], [], []
    for field, data in inputs(root).items():
        levels = {}
        for name, delta in SETTINGS.items():
            results = solve(exe, data, delta, out/(field+"_"+name+".csv"))
            print(field, name, len(results), sum(results.values()), flush=True)
            levels[name] = results
        summary += summarize(field, data, levels)
        for month, group in sorted(data.items()):
            t = int(month.replace("-", ""))
            hits = {k:sum(v for p, v in d.items() if t in p) for k,d in levels.items()}
            inventory.append(dict(pool=field, month=month, stations=len(group),
                                  names=" ".join(sorted(group)), **hits))
        for a,b in levels["zero"]:
            if a%100==b%100==12:
                decembers.append(dict(pool=field, one=a, two=b, lag=distance(a,b),
                                      **{k:d[a,b] for k,d in levels.items()}))
    write(out,"summary",summary)
    write(out,"inventory",inventory)
    write(out,"december",decembers)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    run(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]))
