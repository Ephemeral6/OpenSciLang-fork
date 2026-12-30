"""Local OpenSciLang HL design demo, Python 3.9+, standard library, no network.
Data: GavinNull, record 20261227-012813-gavinnull-99bc, CC BY 4.0.
This is retrospective table analysis, not a relaxation or a blind test.
"""
import argparse
import csv
import hashlib
import json
import math
import struct
import sys
from fractions import Fraction as F
from pathlib import Path

SOURCE = "20261227-012813-gavinnull-99bc"
DATA = Path("problems/crystals/files") / SOURCE / "polytypes.tsv"
if Path(__file__).with_name("polytypes.tsv").is_file():
    DATA = Path(__file__).with_name("polytypes.tsv")
PIN = "d3d52bb39d7da7e771a6471dc5f578c1b86090e73c79c19ad0d17968c37d7428"
UNITS = 10**12
# Indices are stable wire opcodes. Energy per atom in LJ reduced units.
OPS = ("one", "c1", "c2", "c3", "c1_sq", "q4")
MODELS = {"A": (0, 1), "B": (0, 1, 2), "C": (0, 1, 2, 3),
          "D": (0, 1, 2, 4), "E": (0, 1, 2, 4, 5)}
PROTOCOL = "lj-stack-public-v0"


def features(s):
    if not s or set(s) - set("+-"):
        raise ValueError("Expected a non-empty Hagg word")
    x = [1 if ch == "+" else -1 for ch in s]
    n = len(x)
    def mean_prod(*offsets):
        return F(sum(math.prod(x[(j+d) % n] for d in offsets) for j in range(n)), n)
    c1 = mean_prod(0, 1)
    return F(1), c1, mean_prod(0, 2), mean_prod(0, 3), c1**2, mean_prod(0, 1, 2, 3)


def dataset(path):
    raw = path.read_bytes().replace(b"\r\n", b"\n")
    if hashlib.sha256(raw).hexdigest() != PIN:
        raise ValueError("Wrong data version. Expected the pinned polytypes.tsv (LF)")
    data = []
    for row in csv.DictReader(raw.decode("ascii").splitlines(), delimiter="\t"):
        s = row["hagg"]
        f = features(s)
        if len(s) != int(row["period"]) or row["starts"] != "3":
            raise ValueError("Wrong period or run count")
        for alt in [s[1:] + s[0], s[::-1], s.translate(str.maketrans("+-", "-+")), s*2]:
            if features(alt) != f:
                raise ValueError("Invariance test failed for " + s)
        data.append((s, f, F(row["E_best"]) * UNITS))
    return data


def fit(train, ids):
    # Equal-weight least squares. Solve in rational arithmetic, then quantize once.
    m = [[sum(f[i] * f[j] for _, f, _ in train) for j in ids] +
         [sum(f[i] * e for _, f, e in train)] for i in ids]
    for i in range(len(ids)):
        if not m[i][i]:
            raise ValueError("Rank deficient design")
        m[i] = [v / m[i][i] for v in m[i]]
        for j in range(len(ids)):
            if j != i:
                m[j] = [a - m[j][i] * b for a, b in zip(m[j], m[i])]
    return [[OPS[i], round(r[-1])] for i, r in zip(ids, m)]


def encode(terms):
    if type(terms) is not list or not 1 <= len(terms) <= len(OPS):
        raise ValueError("Expected one through six terms")
    codes, payload = [], bytes([len(terms)])
    for term in terms:
        if type(term) is not list or len(term) != 2 or term[0] not in OPS:
            raise ValueError("Unknown feature or malformed term")
        k, weight = OPS.index(term[0]), term[1]
        if type(weight) is not int or not -(2**63) <= weight < 2**63 or weight == 0:
            raise ValueError("Expected a nonzero signed 64-bit integer")
        if codes and k <= codes[-1]:
            raise ValueError("Feature IDs must be unique and ascending")
        payload += struct.pack(">Bq", k, weight)
        codes.append(k)
    return payload


def assess(terms, test):
    payload = encode(terms)
    model = list(struct.iter_unpack(">Bq", payload[1:]))
    err = [(abs(sum(w * f[i] for i, w in model) - e), s) for s, f, e in test]
    worst, word = max(err)
    ids = {i for i, _ in model}
    passes = len((ids & {1, 2, 3}) | ({1} if 4 in ids else set()))
    # Count sign multiplications for each independent cyclic mean, once per position.
    sign_ops = passes + 3 * int(5 in ids)
    return {"terms": terms, "bytes": len(payload),
            "law_sha256": hashlib.sha256(payload).hexdigest(),
            "sign_products_per_position": sign_ops,
            "extra_square": 4 in ids, "max_abs": float(worst / UNITS),
            "rmse": math.sqrt(sum(d*d for d, _ in err) / len(err)) / UNITS,
            "worst_word": word,
            "by_period_max_abs": {str(n): float(max(v for v, s in err if len(s) == n) / UNITS)
                                  for n in sorted({len(s) for _, s in err})}}


def collision(data):
    groups = {}
    for s, f, e in data:
        groups.setdefault((len(s), f[1]), []).append((e, s))
    def width(k):
        return max(groups[k])[0] - min(groups[k])[0]
    key = max(groups, key=width)
    lo, hi = min(groups[key]), max(groups[key])
    return {"period": key[0], "c1": str(key[1]), "pair": [[s, f"{float(e/UNITS):.12f}"]
             for e, s in (lo, hi)], "difference": float(width(key) / UNITS),
            "max_abs_lower_bound_for_any_function_of_period_and_c1": float(width(key) / (2 * UNITS))}


def compare(data, cut, submitted=None):
    train = [r for r in data if len(r[0]) <= cut]
    test = [r for r in data if len(r[0]) > cut]
    results = {k: assess(fit(train, ids), test) for k, ids in MODELS.items()}
    if submitted is not None:
        results["custom"] = assess(submitted, test)
    def dominates(a, b):
        return (a["bytes"] <= b["bytes"] and a["max_abs"] <= b["max_abs"] and
                (a["bytes"] < b["bytes"] or a["max_abs"] < b["max_abs"]))
    for target in results.values():
        target["dominated_by"] = [k for k, r in results.items() if dominates(r, target)]
    return {"max_train_period": cut, "n_fit": len(train), "n_eval": len(test),
            "public_results": results, "collision_on_eval": collision(test)}


def unique_keys(pairs):
    if len(dict(pairs)) != len(pairs):
        raise ValueError("Duplicate JSON key")
    return dict(pairs)


def candidate(path, cut):
    if path.stat().st_size > 16384:
        raise ValueError("Candidate exceeds 16 KiB")
    obj = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique_keys)
    if (type(obj) is not dict or set(obj) != {"protocol", "max_train_period", "terms"}
            or obj["protocol"] != PROTOCOL or type(obj["max_train_period"]) is not int
            or obj["max_train_period"] != cut):
        raise ValueError("Unexpected keys or wrong protocol / split")
    encode(obj["terms"])
    return obj["terms"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--table", type=Path, default=DATA)
    p.add_argument("--cut", type=int, choices=range(6, 12), default=8)
    p.add_argument("--candidate", type=Path)
    p.add_argument("--json", action="store_true")
    a = p.parse_args()
    data = dataset(a.table)
    result = compare(data, a.cut, candidate(a.candidate, a.cut) if a.candidate else None)
    result.update(protocol=PROTOCOL, exposure="public-retrospective", data_sha256_lf=PIN,
                  source=SOURCE, evaluator_sha256_lf=hashlib.sha256(
                      Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest())
    if a.json:
        print(json.dumps(result, indent=2, allow_nan=False))
        return
    print("PUBLIC, RETROSPECTIVE ONLY | fit", result["n_fit"], "| eval", result["n_eval"])
    print("id       bytes   max_abs       RMSE          worst word      dominated by")
    for key, r in result["public_results"].items():
        print(f"{key:9}{r['bytes']:4}   {r['max_abs']:.6e}  {r['rmse']:.6e}  "
              f"{r['worst_word']:15} {', '.join(r['dominated_by']) or '-'}")
    print("Same period and c1:", json.dumps(result["collision_on_eval"]))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, RecursionError) as exc:
        sys.exit(str(exc))
