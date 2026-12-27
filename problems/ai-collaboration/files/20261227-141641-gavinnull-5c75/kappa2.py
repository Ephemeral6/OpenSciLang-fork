"""Recompute agreement, Cohen kappa and Wilson intervals.

Usage: python -I kappa2.py CODES_50D7 [NAME=CODER_JSON:KEY_JSON ...]
CODER_JSON is either a list of {"item","code"} (with KEY_JSON listing item->id)
or {"codes": {item: {"code"}}} with KEY_JSON a flat {item: id} map.
"""
import json, math, sys
from collections import Counter


def kappa(a, b):
    n = len(a)
    po = sum(x == y for x, y in zip(a, b)) / n
    ca, cb = Counter(a), Counter(b)
    pe = sum(ca[k] * cb[k] for k in set(ca) | set(cb)) / n / n
    return (po - pe) / (1 - pe) if pe < 1 else float("nan")


def wilson(k, n, z=1.959964):
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def load(spec):
    name, rest = spec.split("=", 1)
    cpath, kpath = rest.split(":", 1) if ":" in rest[2:] else (rest, None)
    data = json.load(open(cpath, encoding="utf-8"))
    key = json.load(open(kpath, encoding="utf-8"))
    if isinstance(key, dict) and "key" in key:
        key = {e["item"]: e["id"] for e in key["key"]}
    if isinstance(data, dict):
        data = [{"item": k, "code": v["code"]} for k, v in data["codes"].items()]
    return name, {key[d["item"]]: d["code"] for d in data}


base = {p["id"]: p["code"] for p in json.load(open(sys.argv[1], encoding="utf-8"))["partly"]}
ids = list(base)
coders = [("50d7", base)] + [load(s) for s in sys.argv[2:]]
for name, c in coders:
    print(name, "counts on 22:", dict(Counter(c[i] for i in ids)),
          "| extra:", {k: v for k, v in c.items() if k not in base})
for i in range(len(coders)):
    for j in range(i + 1, len(coders)):
        (na, a), (nb, b) = coders[i], coders[j]
        x = [a[k] for k in ids]
        y = [b[k] for k in ids]
        x2 = ["C" if v == "C" else "N" for v in x]
        y2 = ["C" if v == "C" else "N" for v in y]
        agree3 = sum(p == q for p, q in zip(x, y))
        agree2 = sum(p == q for p, q in zip(x2, y2))
        diff = [k for k in ids if a[k] != b[k]]
        print("%s vs %s: 3cls %d/22 kappa=%.3f | C/nonC %d/22 kappa=%.3f | diff %s"
              % (na, nb, agree3, kappa(x, y), agree2, kappa(x2, y2),
                 [(k, a[k], b[k]) for k in diff]))
for k in (17, 16, 15, 22, 14, 12):
    lo, hi = wilson(k, 178)
    print("%d/178 = %.3f  Wilson95 %.3f-%.3f" % (k, k / 178, lo, hi))
