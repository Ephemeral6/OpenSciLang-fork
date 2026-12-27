"""Evaluation-side summaries only. No target key leaves the judge. CC BY 4.0."""
from collections import Counter, defaultdict
import hashlib
import json
import math
import sys

import panel
from reader import HERE
sys.path.insert(0, str(HERE.parents[1]/"tools"))
import reliability as rel


def digest(values):
    h = hashlib.sha256()
    for row in values:
        h.update(json.dumps(row, sort_keys=True, ensure_ascii=False, separators=(",", ":")).encode())
        h.update(b"\n")
    return h.hexdigest()


def signature(group):
    return tuple(sorted((tuple(t), i) for t, i in group))


def overlap(q, answer):
    # A proxy for similar inscriptions, not an event annotation.
    given = [rel.words(t) for t, _ in q["given"]]
    multiple = related = exact = loose = False
    for j, group in enumerate(q["choices"]):
        for row in group:
            w = rel.words(row[0])
            if j == answer and row in q["given"]:
                exact = True
            for u in given:
                inter, union = len(w & u), len(w | u)
                if inter >= .4*union:
                    loose = True
                    if inter >= rel.SAME*union:
                        multiple = True
                        if j == answer:
                            related = True
    return multiple, related, exact, loose


def clipped(x, k=9):
    return round(float(x), k)


def add(rows, condition, cluster, base, main, **others):
    rows[condition][cluster].update(n=1, base=int(base), main=int(main),
                                    gain=int(main and not base), loss=int(base and not main),
                                    **{k: int(v) for k, v in others.items()})


def pack(rows):
    keys = list(next(iter(rows.values())))
    matrix = sorted([[record[k] for k in keys] for record in rows.values()])
    return {"keys": keys, "clusters": matrix}


class Measures:
    def __init__(self):
        self.training = set()
        self.before = {}

    def block(self, number, name, qs, correct, targets, pool, blind):
        assert len(qs) == len(correct) == len(blind) == len(targets)
        assert 1 <= len(set(targets)) <= pool
        assert name == "old" or len(set(targets)) == pool
        old = name == "old"
        if number == 1 and old:
            self.training = {sig for q in qs for group in q["choices"] for sig in signature(group)}
        assert len(self.training) == 10803
        history = self.before.get(name) if number == 2 else None
        seen_q, seen_given, seen_pairs, seen_lines = set(), set(), set(), set()
        totals, log = Counter(), defaultdict(list)
        rows = defaultdict(lambda: defaultdict(Counter))
        paper = defaultdict(Counter)
        for i, (q, a, cluster, (pred, z, budgets)) in enumerate(zip(qs, correct, targets, blind)):
            # The public baseline and its official first-maximum tie convention.
            main = pred["full"] == a
            assert pred["full"] == z.index(max(z))
            assert all(0 <= k < 5 for k in pred.values())
            bs = [x+y for x, y in zip(rel.scores(q, rel.neighbours), rel.scores(q, rel.whole))]
            base = bs.index(max(bs)) == a
            for tag, scores in (("base", bs), ("full", z)):
                ties = [j for j, x in enumerate(scores) if max(scores)-x <= 1e-12]
                totals[tag+"_ties"] += int(len(ties) > 1)
                log[tag+"_split"].append((a in ties)/len(ties))
            shift = max(z)
            denominator = math.fsum(math.exp(s-shift) for s in z)
            conf = 1/denominator
            log["nll"].append(math.log(denominator)+shift-z[a])
            log["confidence"].append(conf)
            if conf >= .8:
                log["high_mass"].append(conf)
                totals["high_n"] += 1
                totals["high_right"] += int(main)
            other = {k: a == v for k, v in pred.items() if k not in {"same", "cross", "full"}}
            add(rows, "all", cluster, base, main, **other)
            if budgets is not None:
                near, far = budgets
                add(rows, "budget", cluster, far.index(max(far)) == a,
                    near.index(max(near)) == a)
                for view, scores in (("near", near), ("far", far)):
                    log["budget_"+view].append((scores[a] == max(scores))/scores.count(max(scores)))
            if old:
                paper[i//60].update(n=1, base=int(base), main=int(main))
            g, *cs = [signature(v) for v in [q["given"], *q["choices"]]]
            whole = (g, tuple(sorted(cs)))
            pair = tuple(sorted((g, cs[a])))
            seen_q.add(whole)
            seen_given.add(g)
            seen_pairs.add(pair)
            lines = g + sum(cs, ())
            positive = g + cs[a]
            seen_lines.update(lines)
            train_hits = sum(t in self.training for t in positive)
            totals.update(lines=len(lines), positive=len(positive), train_positive=train_hits)
            overlap_bin = ("all_new" if not train_hits else
                           "all_seen" if train_hits == len(positive) else "mixed")
            add(rows, overlap_bin, cluster, base, main)
            if not any(t in self.training for t in lines):
                add(rows, "six_new", cluster, base, main)
            if history is not None:
                prev_q, prev_given, prev_pairs, prev_lines = history
                totals.update(question_old=int(whole in prev_q), given_old=int(g in prev_given),
                              lines_old=sum(row in prev_lines for row in lines))
                add(rows, "pair_old" if pair in prev_pairs else "pair_new", cluster, base, main)
            mult, related, exact, loose = overlap(q, a)
            if mult and not old:
                raise AssertionError("unexpected similar pair in reliability.py")
            for condition, include in (("clean60", not mult), ("clean40", not loose),
                                        ("similar_positive", related), ("exact_positive", exact),
                                        ("single_mask", all(t.count("◎") == 1 for t, _ in lines))):
                if include:
                    add(rows, condition, cluster, base, main)
            part = panel.divided(q)
            if part is not None:
                parity, reduced = part
                k = len(reduced["given"])
                reduced_base = base if reduced == q else rel.combined(reduced) == a
                for group in ("parity", "keep"+str(k), ("even", "odd")[parity]):
                    add(rows, group, cluster, reduced_base, pred["cross"] == a, same=pred["same"] == a)
            else:
                assert "cross" not in pred

        if number == 1:
            self.before[name] = seen_q, seen_given, seen_pairs, seen_lines
        totals.update(distinct_questions=len(seen_q), distinct_given=len(seen_given),
                      distinct_pairs=len(seen_pairs), distinct_lines=len(seen_lines))
        return {"pool": pool, "items_sha256": digest(qs), "blind_sha256": digest(blind),
                "totals": dict(totals), "sums": {k: clipped(math.fsum(v)) for k, v in log.items()},
                "strata": {k: pack(v) for k, v in rows.items()},
                "papers": [dict(v) for v in paper.values()]}
