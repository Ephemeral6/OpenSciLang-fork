"""Draft prospective sampling rule for the fixed public fits C and D.
Generate unlabeled inputs only. A demonstration seed is not a blind draw.
"""
import argparse
import hashlib
import itertools
import json
from fractions import Fraction as F
from pathlib import Path

import pilot as p


def orbit(s):
    flip = s.translate(str.maketrans("+-", "-+"))
    for seq in (s, flip, s[::-1], flip[::-1]):
        for i in range(len(seq)):
            yield seq[i:] + seq[:i]


def words(n):
    seen = set()
    for t in itertools.product("+-", repeat=n):
        s = "".join(t)
        if s in seen or s in (s+s)[1:-1]:
            continue
        seen.update(orbit(s))
        yield s


def lock():
    data = p.dataset(p.DATA)
    train = [row for row in data if len(row[0]) <= 8]
    return {k:p.fit(train, p.MODELS[k]) for k in ("C", "D")}


def predict(terms, f):
    return sum(w*f[p.OPS.index(k)] for k,w in terms)/p.UNITS


def draw(seed, models):
    if not seed or not seed.isascii() or not seed.isalnum() or len(seed)>128:
        raise ValueError("Expected an alphanumeric ASCII seed of length 1 to 128")
    result = []
    for n in (13, 14):
        def order_key(s):
            return hashlib.sha256(f"lj-stack-draw-v0/{seed}/{n}/{s}".encode("ascii")).digest()
        pool = sorted(words(n), key=order_key)
        pred = {s:{k:predict(terms, p.features(s)) for k,terms in models.items()} for s in pool}
        def gap(s):
            return abs(pred[s]["C"]-pred[s]["D"])
        # Select the random stratum first. Break disagreement ties by hash order.
        random_set = pool[:3]
        targeted = sorted(pool[3:], key=gap, reverse=True)[:3]
        for s in random_set + targeted:
            result.append({"period": n, "pool_size":len(pool), "hagg": s,
                           "stratum": "random" if s in random_set else "stress",
                           "prediction": {k:str(F(v)) for k,v in pred[s].items()}})
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seed", required=True)
    args = ap.parse_args()
    laws = lock()
    print(json.dumps({"sampling":"lj-stack-draw-v0", "seed":args.seed,
                      "notice":"Unlabeled inputs only. Blinding requires a prior public freeze.",
                      "law_sha256":{k:hashlib.sha256(p.encode(t)).hexdigest() for k,t in laws.items()},
                      "sampler_sha256_lf":hashlib.sha256(Path(__file__).read_bytes().replace(
                          b"\r\n", b"\n")).hexdigest(),
                      "inputs":draw(args.seed,laws)}, indent=2))


if __name__ == "__main__":
    main()
