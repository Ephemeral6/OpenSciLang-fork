"""Optional peer review in look. World owns trust, eligibility and verdicts."""
from collections import Counter

from discovery.reviews import original_result
from lib import blocked, turn


KINDS = ("results", "checks", "practice")


def queues(c, who, seed, busy=(), scope=None):
    """Eligible records, grouped by the record the reader should verify."""
    w = c.w
    stopped = blocked()
    out = {kind: [] for kind in KINDS}
    if who in stopped:
        return out
    trusted = bool(who and w.trusts(who))
    live = {x.id: x for t in c.topics + c.incubating for x in c.records(t)
            if x.claim and x.get("by") and c.active(x)}
    priority = set()
    for x in live.values():
        if x.author == who or x.author in stopped or w.reviewed_by(x.id, who):
            continue
        target = live.get(x.get("about"))
        if target and x in w.unconfirmed(target.id):
            if not trusted or not w.may_confirm(x, who):
                continue
            if scope is not None and x.id not in scope and target.id not in scope:
                continue
            # The reader can check the first pending verification directly.
            if target in w.unconfirmed(target.get("about")):
                continue
            out["checks"].append(x)
            if x in w.to_confirm(target.id):
                priority.add(x.id)
            continue
        if scope is not None and x.id not in scope:
            continue
        if (x.mover or x.get("kind") == "未得到结论" or not original_result(w, x)
                or w.shaken_at(x.id) or w.unconfirmed(x.id)):
            continue
        verdicts = w.verdicts(x.id)
        if w.trusts(x.author):
            if not verdicts:
                out["practice"].append(x)
        elif not verdicts - {"scoped"}:
            out["results"].append(x)

    for kind, items in out.items():
        # Shuffle before stable sorting. Authors get a turn before any one
        # author gets a second slot in the same priority band.
        def band(x):
            return x.id in busy, kind == "checks" and x.id not in priority

        def rank(x):
            if kind == "practice":
                return c.topic(x) in c.incubating, len(x.parts.get("依据", "")) > 2500
            return w.level(x.author) != "new", bool(w.verdicts(x.id))

        # Rotate authors separately: shuffling all records alone would give
        # the most prolific author the first slot on most days.
        authors = turn({x.author for x in items}, seed, "authors-" + kind, key=str, day=c.today)
        order = {author: i for i, author in enumerate(authors)}
        rotated = turn(items, seed, "reviews-" + kind, day=c.today)
        turns = Counter()
        rows = []
        for x in sorted(rotated, key=rank):
            key = band(x), x.author
            rows.append((key[0], turns[key], rank(x), order[x.author], x))
            turns[key] += 1
        out[kind] = [row[-1] for row in sorted(rows, key=lambda row: row[:-1])]
    return out


def suggestion(c, who, groups, shown, busy):
    """One optional lead, preserving the configured share for confirmations."""
    if not who:
        return None
    w = c.w
    kind = "results" if w.trusts(who) else "practice"
    if groups["checks"]:
        offered = w.offer(who, c.today)
        if offered and offered[1] in groups["checks"] and offered[1].id not in busy:
            return "checks", offered[1]
        if not groups[kind]:
            return "checks", groups["checks"][0]
    if groups[kind]:
        items = groups[kind]
        return kind, next((x for x in items if x.id not in shown and x.id not in busy), items[0])
    return None
