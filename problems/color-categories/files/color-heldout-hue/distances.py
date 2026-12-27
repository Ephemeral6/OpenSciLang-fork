"""Exact ring distances in the 36-bin Kim et al. archive. Python 3.10+.
Data: uwdata/color-naming-in-different-languages@b107a8c599019426244711f46cf424339091708b.
CC BY 4.0. WALS codes checked against cldf-datasets/wals v2020.4 (CC BY 4.0).
"""
import csv
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
import json
from math import comb
from pathlib import Path

SHA = "8a259d40ee2f0dc1ec97cecd76c991d1f6b8904b4a64ba2e74f8b0444e9f3cf9"
BINS = range(36)
DEMO = ("zh", "en", "ko")
TRAIN = ("zh", "ko")
# Broad comparison blocks, not participant ethnic or geographic labels.
FAMILY = {}
WALS = {}
for block, pairs in [
    ("IE", "da:dsh de:ger el:grk en:eng fa:prs fr:fre it:ita pl:pol pt:por ru:rus es:spa sv:swe"),
    ("Uralic", "fi:fin hu:hun"), ("Arabic", "ar:ams"), ("Turkish", "tr:tur"),
    ("Vietic", "vi:vie"), ("Chinese", "zh:mnd"), ("Korean", "ko:kor")]:
    for pair in pairs.split():
        name, ref = pair.split(":")
        FAMILY[name], WALS[name] = block, ref


def load(path):
    raw = Path(path).read_bytes()
    if sha256(raw).hexdigest() != SHA:
        raise ValueError("Unexpected hue_color_names_binned_36_aggregated.json")
    data = json.loads(raw)
    palette = data.pop("colorSet")
    assert len(palette) == 36 and len(data) == 29
    counts = {}
    for lang, info in data.items():
        terms, matrix = info["terms"], info["colorNameBinCounts"]
        assert len(terms) == len(set(terms)) == len(matrix)
        assert all(len(row)==36 and all(type(v) is int and v>=0 for v in row) for row in matrix)
        assert list(map(sum, matrix)) == info["colorNameCount"]
        assert sum(map(sum, matrix)) == info["termTotalCount"]
        counts[lang] = [dict(zip(terms, col)) for col in zip(*matrix)]
    return counts, [tuple(int(rgb[c]) for c in "rgb") for rgb in palette]


def verify_demo(counts):
    source = Path(__file__).resolve().parent.parent/"color-categories"/"hue-counts.csv"
    want = {(t, j, w): n for t in DEMO for j in BINS for w,n in counts[t][j].items() if n}
    with source.open(encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    got = {(r["language"], int(r["bin"]), r["term"]): int(r["count"]) for r in rows}
    assert want == got and len(want) == len(rows)
    return len(got)


@lru_cache(None)
def tails(n, c, k):
    # Unnormalized counts of subsets with at least 1,...,k copies of the term.
    assert 0 <= c <= n and k <= n
    t, out = 0, []
    for j in range(k, 0, -1):
        t += comb(c,j)*comb(n-c,k-j)
        out.append(t)
    return out[::-1]


def distance(a, b, k=None):
    n, m = sum(a.values()), sum(b.values())
    if not n or not m:
        raise ValueError("missing bin")
    common = [w for w in a.keys() & b.keys() if a[w] and b[w]]
    if k is None:
        return 1-F(sum(min(a[w]*m,b[w]*n) for w in common), n*m)
    if not 1 <= k <= min(n,m):
        raise ValueError("invalid subset size")
    s = sum(sum(x*y for x,y in zip(tails(n,a[w],k), tails(m,b[w],k))) for w in common)
    return 1-F(s, k*comb(n,k)*comb(m,k))


def ring(bins, k=None):
    assert len(bins)==36
    return tuple(distance(bins[j],bins[(j+1)%36],k) for j in BINS)


def collision(a,b):
    # Descriptive score: within-bin agreement of two distinct responses minus
    # between-bin agreement; neither respondent identity nor independence assumed.
    def within(x):
        n = sum(x.values())
        return F(sum(c*(c-1) for c in x.values()),n*(n-1))
    between = F(sum(a[t]*b[t] for t in a.keys()&b.keys()),sum(a.values())*sum(b.values()))
    return (within(a)+within(b))/2-between
