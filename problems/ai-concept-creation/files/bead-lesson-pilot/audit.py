"""Second table scorer. Run after referee.py using its JSON output.

This path performs a direct scan of each entire string from each possible
starting state. It uses Python's stored parent groups and the C++ masses.
It checks every graph edge, including overlaps. No contestant code is executed.
"""
import itertools
import json
import sys
from pathlib import Path
from collections import Counter
from functools import lru_cache

UNIVERSE = tuple(map("".join, itertools.product("ABC", repeat=8)))


def scan(s, table):
    d, a, b, c = table
    assert d in ("L", "R")
    assert 1 <= len(a) == len(b) == len(c) <= 8
    assert all(x in "01234567"[:len(a)] for x in a+b+c)
    fs = {"A": a, "B": b, "C": c}
    values = "01234567"[:len(a)]
    for letter in (s if d == "L" else reversed(s)):
        values = "".join(fs[letter][int(i)] for i in values)
    return values


@lru_cache(maxsize=4)
def paths(table):
    return tuple(scan(s, table) for s in UNIVERSE)


def review(laws, tables, base, group, row):
    if tables is None or not isinstance(tables, list) or len(tables) > 2:
        assert row["status"] not in ("empty", "ok") and row["extra"] == 0
        return "format"
    try:
        for t in tables:
            for a, b in laws:
                if scan(a, t) != scan(b, t):
                    assert "differs" in row["status"] and row["extra"] == 0
                    return "invalid"
    except (ValueError, TypeError, AssertionError, IndexError) as exc:
        if row["status"] in ("empty", "ok") or row["extra"] != 0:
            raise exc
        return "format"
    assert row["status"] == ("ok" if tables else "empty")
    tags = list(zip(base, *(paths(tuple(t)) for t in tables)))
    known = {}
    for cc, tag in zip(group, tags, strict=True):
        assert known.setdefault(cc, tag) == tag
    rest = sum(n*n for n in Counter(tags).values())
    assert row["before"]-rest == row["extra"]
    assert abs((1-rest/row["before"])-row["score"]) < 1.e-12
    return row["status"]


def check_edges(world, base, group):
    by_word = dict(zip(UNIVERSE, zip(base, group)))
    edges = 0
    for a, b in world["moves"]:
        for i in range(9-len(a)):
            for ctx in itertools.product("ABC", repeat=8-len(a)):
                left, right = "".join(ctx[:i]), "".join(ctx[i:])
                assert by_word[left+a+right] == by_word[left+b+right]
                edges += 1
    return edges


def audit(results, records):
    reviewed = Counter()
    for block, data in results.items():
        for i in range(4):
            obj = json.loads(Path(f"cache/{block}-{i+1}.json").read_text(encoding="utf-8"))
            world, base, group = (obj[k] for k in ("world", "base", "group"))
            reviewed["edge_instances"] += check_edges(world, base, group)
            for session, score in data["sessions"].items():
                s = records[session]["answer"].strip()
                if s.startswith("```") and s.endswith("```"):
                    s = "\n".join(s.splitlines()[1:-1])
                tables = None if score["format_failure"] else json.loads(s)["worlds"][i]
                row = score["rows"][i]
                assert sum(n*n for n in Counter(base).values()) == row["before"]
                assert sum(n*n for n in Counter(group).values()) == row["floor"]
                status = review(world["moves"], tables, base, group, row)
                reviewed[status] += 1
    print(json.dumps(dict(reviewed), sort_keys=True))


if __name__ == "__main__":
    data = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    if Path("sessions.json").exists():
        logs = json.loads(Path("sessions.json").read_text(encoding="utf-8"))
    else:
        logs = {f.stem: json.loads(f.read_text(encoding="utf-8"))
                for f in Path("records").glob("*.json")}
    audit(data, logs)
