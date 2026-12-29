"""A finite word-colouring experiment. Only inspect plain data from contestants.

Each legal move substitutes one block in any position in a length-n string over ABC.
A colour is a transition table. The table's full action on a word, from *all*
possible starting states, is its label. Check each substitution in every state.
"""
import itertools
import json
import math
import random
from collections import Counter
from functools import lru_cache
from pathlib import Path

ABC = "ABC"


def generate(seed, n=8, width=3, size=4, moves=3):
    """Independent draws of disjoint left and right spellings within each world."""
    rng = random.Random(seed)
    pats = ["".join(p) for p in itertools.product(ABC, repeat=width)]
    cases = []
    for _ in range(size):
        pool = rng.sample(pats, 2*moves)
        cases.append({"n": n, "moves": [pool[i:i+2] for i in range(0, len(pool), 2)]})
    return cases


@lru_cache(None)
def words(n):
    return tuple("".join(t) for t in itertools.product(ABC, repeat=n))


def parse(table):
    if not isinstance(table, list) or len(table) != 4:
        raise ValueError("expect direction and three strings")
    direction, *rows = table
    if direction not in ("L", "R") or not all(type(r) is str for r in rows):
        raise ValueError("direction or string")
    k = len(rows[0])
    if not (1 <= k <= 8) or any(len(r) != k or not set(r) <= set("01234567"[:k])
                                for r in rows):
        raise ValueError("state range or table width")
    return direction, [tuple(map(int, row)) for row in rows]


def transform(tab, word):
    m = list(range(len(tab[0])))
    for c in word:
        f = tab[ord(c)-65]
        m = [f[q] for q in m]
    return tuple(m)


def conflict(world, table):
    direction, tab = parse(table)
    for i, (s, t) in enumerate(world["moves"]):
        if direction == "R":
            s, t = s[::-1], t[::-1]
        left, right = transform(tab, s), transform(tab, t)
        for j, (u, v) in enumerate(zip(left, right)):
            if u != v:
                return [i, j, u, v]
    return None


def labels(n, table):
    direction, tab = parse(table)
    # Refine, layer by layer, by the action of each letter.
    vals = [tuple(range(len(tab[0])))]
    for _ in range(n):
        vals = [tuple(f[j] for j in item) for item in vals for f in tab]
    if direction == "L":
        return vals
    index = dict(zip(words(n), vals))
    return [index[s[::-1]] for s in words(n)]


def refine(keys, vals):
    ids = {}
    return [ids.setdefault(p, len(ids)) for p in zip(keys, vals, strict=True)]


def mass(keys):
    return sum(c*c for c in Counter(keys).values())


def old_tables(world, k):
    """Enumerate every k-state table, even relabellings, in both directions."""
    powers = tuple(itertools.product(range(k), repeat=k))
    directions = {"L": world["moves"], "R": [(s[::-1], t[::-1]) for s, t in world["moves"]]}
    env = {d: [([ord(c)-65 for c in s], [ord(c)-65 for c in t]) for s, t in pairs]
           for d, pairs in directions.items()}
    for tab in itertools.product(powers, repeat=3):
        for d, pairs in env.items():
            ok = True
            for s, t in pairs:
                for i in range(k):
                    a = b = i
                    for c in s:
                        a = tab[c][a]
                    for c in t:
                        b = tab[c][b]
                    if a != b:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                yield [d, *["".join(map(str, r)) for r in tab]]


def old(world, upto=3):
    """Each immobile word has a private label. All movable words begin together."""
    n = world["n"]
    patterns = sum(world["moves"], [])
    keys = [0 if any(p in w for p in patterns) else i+1 for i, w in enumerate(words(n))]
    stats = [[0, mass(keys)]]
    for k in range(2, upto+1):
        count = 0
        seen = set()
        for table in old_tables(world, k):
            count += 1
            assert conflict(world, table) is None
            # Conjugating the states cannot change equality of entire transformations.
            direction, tab = parse(table)
            def rename(pi):
                return tuple(tuple(pi[f[pi.index(j)]] for j in range(k)) for f in tab)
            rep = (direction, min(rename(pi) for pi in itertools.permutations(range(k))))
            if rep not in seen:
                keys = refine(keys, labels(n, table))
                seen.add(rep)
        stats.append([count, mass(keys)])
    return keys, stats


def exact(world):
    """Independent small graph ground truth by connected components, one vertex per word."""
    n = world["n"]
    todo = set(words(n))
    group = {}
    while todo:
        seed = todo.pop()
        stack = [seed]
        while stack:
            w = stack.pop()
            group[w] = seed
            for s, t in world["moves"]:
                for a, b in ((s, t), (t, s)):
                    pos = w.find(a)
                    while pos != -1:
                        v = w[:pos] + b + w[pos+len(a):]
                        if v in todo:
                            todo.remove(v)
                            stack.append(v)
                        pos = w.find(a, pos+1)
    return [group[w] for w in words(n)]


def setup(world, upto=3):
    group = exact(world)
    keys, stats = old(world, upto)
    assert mass(refine(keys, group)) == mass(group)
    return keys, group, stats


def evaluate(world, base, group, items):
    """Validate every table. Any invalid table gives zero increment in this world."""
    result = {"before": mass(base), "floor": mass(group)}
    keys = base
    try:
        if not isinstance(items, list) or len(items) > 2:
            raise ValueError("expected zero, one or two tables")
        for i, table in enumerate(items):
            witness = conflict(world, table)
            if witness:
                raise ValueError(f"table {i} differs: {witness}")
            keys = refine(keys, labels(world["n"], table))
        assert mass(refine(keys, group)) == result["floor"]
        result["status"] = "ok" if items else "empty"
    except ValueError as problem:
        result["status"] = str(problem)
        keys = base
    result["extra"] = result["before"] - mass(keys)
    result["score"] = result["extra"]/result["before"]
    room = result["before"] - result["floor"]
    result["fraction"] = result["extra"]/room if room else None
    return result


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int)
    parser.add_argument("--n", type=int, default=8)
    parser.add_argument("--width", type=int, default=3)
    parser.add_argument("--size", type=int, default=4)
    args = parser.parse_args()
    for world in generate(**vars(args)):
        base, cc, stats = setup(world)
        print(world, stats, mass(cc), 1 - mass(cc)/mass(base), flush=True)
