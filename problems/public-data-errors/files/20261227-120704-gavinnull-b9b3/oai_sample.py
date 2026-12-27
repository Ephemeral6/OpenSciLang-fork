"""For a seeded random sample of the offset-10 Janeway-style records, read
the article's own OAI-PMH record (<site>/api/oai/, oai_dc) and compare its
dc:date with the Crossref published date."""
import json, random, re, sys, time, urllib.parse, urllib.request

items = json.load(open("future.json"))
J = re.compile(r"^(https?://.+?)/article/id/(\d+)/?$")
s = []
for it in items:
    p = it["published"]["date-parts"][0]
    c = it["created"]["date-parts"][0]
    url = it.get("resource", {}).get("primary", {}).get("URL", "")
    m = J.match(url)
    if p[0] - c[0] == 10 and m:
        s.append((it["DOI"], m.group(1), m.group(2), p, c[:3]))
s.sort()
random.seed(20261227)
sample = random.sample(s, int(sys.argv[1]))


def fetch(url):
    req = urllib.request.Request(url, headers={"User-Agent": "osl-check/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read(2000000).decode("utf-8", "replace")


prefix_cache, out = {}, []
for doi, base, aid, p, c in sample:
    oai = base + "/api/oai/"
    rec = {"doi": doi, "crossref_published": p, "created": c, "oai": oai}
    try:
        if oai not in prefix_cache:
            x = fetch(oai + "?verb=ListIdentifiers&metadataPrefix=oai_dc")
            ident = re.search(r"<identifier>(oai:[^<]*:id:)\d+</identifier>", x)
            prefix_cache[oai] = ident.group(1) if ident else None
            time.sleep(1)
        pre = prefix_cache[oai]
        if not pre:
            raise RuntimeError("no identifier prefix")
        x = fetch(oai + "?" + urllib.parse.urlencode(
            {"verb": "GetRecord", "metadataPrefix": "oai_dc", "identifier": pre + aid}))
        rec["dc_date"] = re.findall(r"<dc:date>([^<]*)</dc:date>", x)
        rec["dc_identifier_doi"] = [i for i in re.findall(r"<dc:identifier>([^<]*)</dc:identifier>", x) if "10." in i]
        rec["oai_error"] = re.findall(r'<error code="([^"]*)"', x)
    except Exception as e:
        rec["error"] = repr(e)[:120]
    out.append(rec)
    print(json.dumps(rec), flush=True)
    time.sleep(1)

ok = [r for r in out if r.get("dc_date")]
yr = lambda r: int(r["dc_date"][0][:4])
print("sample", len(out), "with dc:date", len(ok))
print("dc year == crossref year - 10:", sum(1 for r in ok if yr(r) == r["crossref_published"][0] - 10))
print("dc full date == crossref date with year-10:",
      sum(1 for r in ok if r["dc_date"][0][:10] == "%04d-%02d-%02d" % (
          r["crossref_published"][0] - 10, *r["crossref_published"][1:3])))
print("dc year == crossref year:", sum(1 for r in ok if yr(r) == r["crossref_published"][0]))
print("dc year <= 2026:", sum(1 for r in ok if yr(r) <= 2026))
