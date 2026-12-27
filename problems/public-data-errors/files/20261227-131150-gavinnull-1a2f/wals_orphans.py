"""Independent check: WALS 95A/96A/97A combination values whose component
values (83A with 85A / 90A / 87A) are missing, traced across all tagged
CLDF releases of cldf-datasets/wals.  Standard library only.

Usage: python -I wals_orphans.py CACHE_DIR
"""
import csv, hashlib, io, json, os, re, sys, urllib.request

TAGS = ["v2008", "v2011", "v2013", "v2014", "v2020", "v2020.1", "v2020.2",
        "v2020.3", "v2020.4", "v2020.5", "v2020.6"]
MIRRORS = ["https://raw.githubusercontent.com/cldf-datasets/wals/{tag}/cldf/{f}",
           "https://cdn.jsdelivr.net/gh/cldf-datasets/wals@{tag}/cldf/{f}"]
COMBOS = {"95A": "85A", "96A": "90A", "97A": "87A"}
CACHE = sys.argv[1]


def fetch(tag, f):
    path = os.path.join(CACHE, tag, f)
    if not os.path.exists(path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        last = None
        for m in MIRRORS:
            url = m.format(tag=tag, f=f)
            try:
                data = urllib.request.urlopen(url, timeout=60).read()
                break
            except Exception as e:  # try next mirror
                last = e
        else:
            return None, str(last)
        with open(path, "wb") as fh:
            fh.write(data)
        with open(path + ".url", "w") as fh:
            fh.write(url)
    data = open(path, "rb").read()
    url = open(path + ".url").read() if os.path.exists(path + ".url") else "?"
    return data, url


def rows(data):
    return list(csv.DictReader(io.StringIO(data.decode("utf-8"))))


def load(tag):
    v, url = fetch(tag, "values.csv")
    if v is None:
        return None
    c, _ = fetch(tag, "codes.csv")
    print(f"[{tag}] values.csv {len(v)} bytes sha256={hashlib.sha256(v).hexdigest()} from {url}")
    # v2008 uses bare chapter numbers ("95", code "95-1") for these features;
    # the code labels are the same as later releases, so map them to "95A" etc.
    norm = {p[:-1]: p for p in ["83A", "85A", "87A", "90A", "95A", "96A", "97A"]}
    vals = {}
    for r in rows(v):
        r["Parameter_ID"] = norm.get(r["Parameter_ID"], r["Parameter_ID"])
        vals[(r["Language_ID"], r["Parameter_ID"])] = r
    codes = {}
    for r in rows(c) if c else []:
        if r["Parameter_ID"] in norm:
            r["ID"] = norm[r["Parameter_ID"]] + r["ID"][len(r["Parameter_ID"]):]
            r["Parameter_ID"] = norm[r["Parameter_ID"]]
        codes[r["ID"]] = r
    return vals, codes


def main():
    data = {}
    for t in TAGS:
        d = load(t)
        if d is None:
            print(f"[{t}] no cldf/values.csv")
            continue
        data[t] = d
    tags = [t for t in TAGS if t in data]
    for t in (tags[0], tags[-1]):
        print(f"codes in {t}:")
        for pid in ["83A", "85A", "87A", "90A", "95A", "96A", "97A"]:
            print(pid, {k.split("-")[1]: r["Name"] for k, r in data[t][1].items() if r["Parameter_ID"] == pid})
    # Rule read off the code names above: OV=83A-1, VO=83A-2;
    # 95A: Postp=85A-1, Prep=85A-2; 96A: RelN=90A-2, NRel=90A-1; 97A: AdjN=87A-1, NAdj=87A-2.
    second_map = {"95A": {"1": "P", "2": "R"}, "96A": {"2": "P", "1": "R"},
                  "97A": {"1": "P", "2": "R"}}

    def expected(combo, o, s):
        if o is None or s is None:
            return None
        if o in ("1", "2") and s in second_map[combo]:
            first = 0 if o == "1" else 2
            return str(first + (1 if second_map[combo][s] == "P" else 2))
        return "5"

    def val(vs, lang, pid):
        r = vs.get((lang, pid))
        return r["Value"] if r else None

    print("\n== Parameter IDs present in each release (after v2008 ID mapping) ==")
    for t in tags:
        pids = {p for (l, p) in data[t][0]}
        print(f"  [{t}] {len(pids)} parameters; 83A/85A/87A/90A/95A/96A/97A present:",
              [p for p in ["83A", "85A", "87A", "90A", "95A", "96A", "97A"] if p in pids])
    pr, _ = fetch(tags[0], "parameters.csv")
    if pr:
        hits = [(r["ID"], r["Name"]) for r in rows(pr)
                if re.search(r"Object and Verb|Adposition|Adjective and Noun|Relative Clause and Noun|"
                             r"Relationship between", r["Name"], re.I)]
        print(f"  [{tags[0]}] parameters.csv matching word-order names:", hits)

    print("\n== Per-version counts (combo with value 1-4 / 5) ==")
    orphans = {}
    orphans5 = {}
    for t in tags:
        vs = data[t][0]
        langs = {l for (l, p) in vs}
        out = []
        for combo, second in COMBOS.items():
            ok = bad = orph = orph5 = miss = ok5 = bad5 = 0
            for l in langs:
                c = val(vs, l, combo)
                e = expected(combo, val(vs, l, "83A"), val(vs, l, second))
                if c is None:
                    if e is not None:
                        miss += 1
                    continue
                if e is None:
                    if c == "5":
                        orph5 += 1
                        orphans5.setdefault(t, set()).add((l, combo))
                    else:
                        orph += 1
                        orphans.setdefault(t, []).append((l, combo, c))
                elif c == "5":
                    ok5 += e == "5"; bad5 += e != "5"
                else:
                    ok += e == c; bad += e != c
            out.append(f"{combo}: match={ok} mismatch={bad} orphan(1-4)={orph} | "
                       f"5:match={ok5} mismatch={bad5} orphan={orph5} | combo-missing-with-both-components={miss}")
        print(f"[{t}]"); [print("   ", x) for x in out]
        print("    orphans(1-4):", sorted(orphans.get(t, [])))

    print("\n== Identity of value-5 orphans (language, combo) across releases ==")
    for a, b in zip(tags, tags[1:]):
        sa, sb = orphans5.get(a, set()), orphans5.get(b, set())
        print(f"   {a}->{b}: n={len(sa)}->{len(sb)} added={sorted(sb - sa)} dropped={sorted(sa - sb)}")
    first5 = next((t for t in tags if orphans5.get(t)), None)
    if first5:
        same = orphans5[first5] == orphans5.get(tags[-1], set())
        print(f"   {first5} set == {tags[-1]} set: {same}")
        # Did any of these ever have both components in a release where the combo existed?
        ever = sorted({(l, c) for (l, c) in orphans5[tags[-1]] for t in tags
                       if val(data[t][0], l, "83A") is not None and val(data[t][0], l, COMBOS[c]) is not None})
        print(f"   value-5 orphans of {tags[-1]} that had both components in some release: {ever}")

    # Transition test: whenever a language loses a component it had, does the combo go too?
    print("\n== Transitions: language had combo + both components, then lost >=1 component ==")
    for a, b in zip(tags, tags[1:]):
        va, vb = data[a][0], data[b][0]
        kept = removed = 0
        for combo, second in COMBOS.items():
            for (l, p) in list(va):
                if p != combo:
                    continue
                if val(va, l, "83A") is None or val(va, l, second) is None:
                    continue
                lost = [x for x in ("83A", second) if val(vb, l, x) is None]
                if not lost:
                    continue
                if val(vb, l, combo) is None:
                    removed += 1
                    print(f"   {a}->{b} {l} {combo}: lost {lost}, combo removed too")
                else:
                    kept += 1
                    print(f"   {a}->{b} {l} {combo}={val(vb, l, combo)}: lost {lost}, combo KEPT")
        print(f"   {a}->{b}: kept={kept} removed={removed}")

    targets = ["cea", "ngb", "nbm", "fni", "bia", "brq", "gbk", "gbs"]
    print("\n== Row history for target languages ==")
    for l in targets:
        for p in ["83A", "85A", "87A", "90A", "95A", "96A", "97A"]:
            hist = []
            for t in tags:
                r = data[t][0].get((l, p))
                hist.append(f"{t}:{r['Value'] + '[' + r.get('Source', '') + ']' if r else '-'}")
            print(f"  {l} {p}: " + "  ".join(hist))

    print("\n== Source re-attachment check (Thomas-1963, Meinhof, Tucker-and-Bryan) ==")
    for t in tags:
        vs = data[t][0]
        for l in ["ngb", "nbm", "bia", "brq", "gbk", "gbs"]:
            srcs = {}
            for (ll, p), r in vs.items():
                if ll == l:
                    for s in re.split(r";", r.get("Source", "")):
                        s = re.sub(r"\[.*\]", "", s).strip()
                        if s:
                            srcs[s] = srcs.get(s, 0) + 1
            print(f"  [{t}] {l}: {dict(sorted(srcs.items()))}")

    # Same (parameter, value, source) moved from ngb to nbm between v2011 and v2013?
    a, b = data["v2011"][0], data["v2013"][0]
    th_a = {p: r for (l, p), r in a.items() if l == "ngb" and "Thomas-1963" in r.get("Source", "")}
    moved = [p for p, r in th_a.items() if (("ngb", p) not in b) and ("nbm", p) in b
             and b[("nbm", p)]["Value"] == r["Value"] and "Thomas-1963" in b[("nbm", p)].get("Source", "")]
    print(f"\n  ngb Thomas-1963 rows v2011: {len(th_a)}; gone from ngb and present in nbm (same value, Thomas-1963) in v2013: {len(moved)}")
    print("  nbm present in v2011:", any(l == "nbm" for (l, p) in a))
    extra = sorted(p for (l, p), r in b.items() if l == "nbm" and "Thomas-1963" in r.get("Source", "")
                   and p not in moved)
    for p in extra:
        r, o = b[("nbm", p)], a.get(("ngb", p))
        print(f"  nbm Thomas-1963 outside matched set: {p}={r['Value']} [{r['Source']}]; "
              f"ngb v2011: {o['Value'] + ' [' + o['Source'] + ']' if o else '-'}")

    # Controls for the mechanism
    v14, v20, v26 = data["v2014"][0], data["v2020"][0], data["v2020.6"][0]
    print("\n== Languages whose combos were removed v2014->v2020: row counts ==")
    for l in ["ckr", "nen", "skn", "shg"]:
        print(f"  {l}: rows v2014={sum(1 for (x, p) in v14 if x == l)} v2020={sum(1 for (x, p) in v20 if x == l)}")
    print("\n== Reverse gap: both components present, combo absent ==")
    for combo, second in COMBOS.items():
        g = lambda vs: {l for (l, p) in vs if p == "83A" and (l, second) in vs and (l, combo) not in vs}
        print(f"  {combo}: v2014={len(g(v14))} v2020.6={len(g(v26))} new={sorted(g(v26) - g(v14))} "
              f"{second}-values of gaps v2020.6={sorted(v26[(l, second)]['Value'] for l in g(v26))}")
    print("\n== Source field of combo rows in v2020.6 ==")
    for p in ["95A", "96A", "97A", "83A"]:
        rs = [r for (l, pp), r in v26.items() if pp == p]
        print(f"  {p}: rows={len(rs)} empty Source={sum(1 for r in rs if not r['Source'].strip())}")

    lang_names = {}
    lr, _ = fetch(tags[-1], "languages.csv")
    for r in rows(lr):
        if r["ID"] in targets:
            lang_names[r["ID"]] = (r["Name"], r.get("Glottocode"))
    print("\n  names (latest):", lang_names)


if __name__ == "__main__":
    main()
