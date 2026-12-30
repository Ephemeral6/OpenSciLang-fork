"""HL v1 data only. No evaluation of programs, expressions, URLs or paths from submissions."""
import csv
import hashlib
import io
import json
import re
from fractions import Fraction

MAX_JSON = 65536
MAX_CSV = 8_000_000
MAX_CASES = 10_000
ID = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.+-]{0,95}")
SHA = re.compile(r"[0-9a-f]{64}")


def require(ok, why):
    if not ok:
        raise ValueError("HL: " + why)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def keys(value, names):
    require(isinstance(value, dict) and value.keys() == set(names.split()), "expected fields " + names)


def unique(pairs):
    require(len(pairs) == len(dict(pairs)), "duplicate JSON key")
    return dict(pairs)


def loads(raw):
    require(len(raw) <= MAX_JSON, "hl.json exceeds 64 KiB")
    try:
        doc = json.loads(raw.decode("utf-8"), object_pairs_hook=unique,
                         parse_constant=lambda _: require(False, "non-finite number"))
    except RecursionError as exc:
        raise ValueError("HL: excessive JSON nesting") from exc
    require(isinstance(doc, dict) and type(doc.get("version")) is int and doc["version"] == 1,
            "expected version 1")
    require(doc.get("kind") in ("freeze", "evaluation"), "expected freeze or evaluation")
    return doc


def matches(pattern, value):
    return isinstance(value, str) and re.fullmatch(pattern, value)


def number(text, rational=False):
    # No arbitrary denominators in sums of per-pool regrets.
    tail = r"(?:\.[0-9]{1,30}|/[1-9][0-9]{0,29})?" if rational else r"(?:\.[0-9]{1,30})?"
    require(matches(r"-?[0-9]{1,24}" + tail, text), "invalid finite number")
    return Fraction(text)


def analyses(task, specs):
    require(isinstance(specs, list) and 1 <= len(specs) <= 4, "expected 1 to 4 analyses")
    seen = set()
    for i, spec in enumerate(specs):
        keys(spec, {"scalar": "role", "shortlist": "role budget max_pool near", "paired": "role budget max_pool"}[task])
        role = spec["role"]
        require(role in ("primary", "secondary", "exploratory") and (not i or role != "primary"),
                "primary must be unique and first")
        budget = None
        if task != "scalar":
            budget = number(spec["budget"], rational=True)
            require(0 < budget <= 1 and number(spec["max_pool"]) >= 0, "invalid budget or cap")
            if task == "shortlist":
                require(number(spec["near"]) >= 0, "invalid near tolerance")
        require(budget not in seen, "duplicate budget")
        seen.add(budget)


def models(doc):
    keys(doc, "version kind question task target unit domain reference dictionary_sha256 search execution "
              "exposure models candidate baseline analyses n forecast_sha256")
    require(doc["kind"] == "freeze" and matches(SHA, doc["forecast_sha256"]), "invalid freeze")
    require(matches(SHA, doc["dictionary_sha256"]), "invalid dictionary digest")
    for field in ("target", "unit", "domain", "reference", "search", "execution", "exposure"):
        s = doc[field]
        require(isinstance(s, str) and s.isprintable() and s.strip() and len(s) <= 500, "invalid " + field)
    require(doc["task"] in ("scalar", "shortlist", "paired"), "unknown task")
    analyses(doc["task"], doc["analyses"])
    require(isinstance(doc["models"], list) and 2 <= len(doc["models"]) <= 16, "expected 2 to 16 models")
    names, programs = [], set()
    for law in doc["models"]:
        keys(law, "id hex")
        name, code = law["id"], law["hex"]
        require(matches(ID, name) and name not in names + ["case", "group", "pool", "input_sha256"], "invalid model ID")
        require(matches(r"(?:[0-9a-f]{2}){1,4096}", code) and code not in programs, "invalid or duplicate program")
        names.append(name)
        programs.add(code)
    a, b = doc["candidate"], doc["baseline"]
    require(a in names and b in names and a != b, "invalid comparison")
    require(type(doc["n"]) is int and 1 <= doc["n"] <= MAX_CASES, "invalid case count")
    return names


def rows(raw, header):
    require(len(raw) <= MAX_CSV and b"\0" not in raw, "invalid CSV size or NUL")
    reader = csv.reader(io.StringIO(raw.decode("ascii"), newline=""), strict=True)
    try:
        require(next(reader, None) == header, "expected CSV header " + ",".join(header))
        for i, row in enumerate(reader, 1):
            require(i <= MAX_CASES and len(row) == len(header) and matches(ID, row[0]), f"bad CSV row {i}")
            yield row
    except csv.Error as exc:
        raise ValueError("HL: invalid CSV") from exc


def forecast(doc, raw):
    names = models(doc)
    require(digest(raw) == doc["forecast_sha256"], "forecast digest mismatch")
    data, inputs, counts = {}, set(), {}
    for cid, group, pool, sha, *values in rows(raw, ["case", "group", "pool", "input_sha256"] + names):
        require(cid not in data and sha not in inputs, "duplicate case or input")
        require(matches(ID, group) and matches(ID, pool) and matches(SHA, sha), "invalid group, pool or input digest")
        inputs.add(sha)
        counts[group, pool] = counts.get((group, pool), 0) + 1
        data[cid] = (group, pool, dict(zip(names, (number(v, rational=True) for v in values))))
    require(len(data) == doc["n"] and len(counts) <= 512, "forecast count mismatch or too many pools")
    require(doc["task"] == "scalar" or min(counts.values()) >= 2, "trivial pool")
    return data


def labels(task, data, raw):
    header = {"scalar": ["low", "high"], "shortlist": ["reference"], "paired": ["reference", "class"]}[task]
    truth = {}
    for cid, *values in rows(raw, ["case"] + header):
        require(cid in data and cid not in truth, "unknown or duplicate label")
        if task == "scalar":
            lo, hi = (number(v, rational=True) for v in values)
            require(lo <= hi, "reversed interval")
            truth[cid] = (lo, hi)
        else:
            if task == "paired":
                require(values[1] in ("0", "1"), "invalid class")
            truth[cid] = (number(values[0]), values[-1] if task == "paired" else None)
    require(len(data) == len(truth), "incomplete labels")
    return truth
