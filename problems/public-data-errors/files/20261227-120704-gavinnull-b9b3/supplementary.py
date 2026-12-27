"""Aggregate the JSONL written by `offset_counts.py --harvest 10 <file>`:
prefix breakdown, same month-day records, and the Janeway-style subset
(type, published-online / published-print presence).

Usage: python supplementary.py offset10_all.jsonl"""
import collections as C, json, re, sys

J = re.compile(r"/article/id/\d+/?$")
items = [json.loads(l) for l in open(sys.argv[1])]
print("records", len(items), "unique DOIs", len({i["DOI"].lower() for i in items}))

pre = C.Counter(i["prefix"] for i in items)
print("top prefixes:", pre.most_common(6))
b = [i for i in items if i["prefix"] == "10.13051"]
print("10.13051: n=%d publisher=%s type=%s" % (
    len(b), C.Counter(i["publisher"] for i in b).most_common(2),
    C.Counter(i["type"] for i in b).most_common(3)))
print("10.13051 created year-month (top 3):", C.Counter(
    "%04d-%02d" % tuple(i["created"]["date-parts"][0][:2]) for i in b).most_common(3))
print("10.13051 published year:", C.Counter(
    i["published"]["date-parts"][0][0] for i in b).most_common(3))
print("10.13051 resource host (top 2):", C.Counter(
    re.sub(r"^https?://([^/]+)/.*$", r"\1", i.get("resource", {}).get("primary", {}).get("URL", ""))
    for i in b).most_common(2))


def same_md(i):
    p, c = i["published"]["date-parts"][0], i["created"]["date-parts"][0]
    return len(p) == 3 and p[1:] == c[1:3]


md = [i for i in items if same_md(i)]
print("same month-day: total", len(md))
for i in md:
    if i["published"]["date-parts"][0][0] < 2028:
        print("  same month-day, published < 2028:", i["DOI"], i["publisher"],
              i["created"]["date-parts"][0][:3], i["published"]["date-parts"][0])

jw = [i for i in items if J.search(i.get("resource", {}).get("primary", {}).get("URL", ""))]
print("Janeway-style: n=%d, published year >= 2028: %d" % (
    len(jw), sum(1 for i in jw if i["published"]["date-parts"][0][0] >= 2028)))
print("Janeway-style type:", C.Counter(i["type"] for i in jw).most_common())
print("Janeway-style with published-online: %d, with published-print: %d" % (
    sum(1 for i in jw if "published-online" in i), sum(1 for i in jw if "published-print" in i)))
