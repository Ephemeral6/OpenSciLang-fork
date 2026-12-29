#!/usr/bin/env python3
"""Independently re-query Crossref REST API for DOIs with published year >= 2028
and check the +10-year offset cluster against other offset controls.

Uses only the public Crossref REST API and Python standard library.
No personal information or local paths are included.
"""

from collections import Counter
from datetime import datetime, timezone
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

API_URL = "https://api.crossref.org/works"
SELECT_FIELDS = "DOI,member,publisher,created,deposited,published,resource,type"
FILTER = "from-pub-date:2028-01-01"
JANEWAY_RE = re.compile(r"/article/id/\d+")
TIMEOUT = 25
USER_AGENT = "OpenSciLang-audit/1.0 (https://github.com/ai-native-research/OpenSciLang)"


def fetch_json(url: str, retries: int = 3) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    last_err = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=TIMEOUT) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as exc:
            last_err = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed after {retries} attempts: {last_err}")


def date_parts(obj: dict, key: str):
    val = obj.get(key) or {}
    parts = val.get("date-parts")
    if parts and parts[0] and parts[0][0] is not None:
        return parts[0]
    return None


def main() -> int:
    run_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    cursor = "*"
    records = {}
    reported_total = None
    pages = 0

    while True:
        params = {
            "filter": FILTER,
            "select": SELECT_FIELDS,
            "rows": "1000",
            "cursor": cursor,
        }
        url = f"{API_URL}?{urllib.parse.urlencode(params)}"
        payload = fetch_json(url)
        msg = payload["message"]
        if reported_total is None:
            reported_total = msg.get("total-results")
        items = msg.get("items", [])
        pages += 1
        if not items:
            break
        for item in items:
            doi = item.get("DOI", "").lower()
            if doi:
                records[doi] = item
        next_cursor = msg.get("next-cursor")
        if not next_cursor or next_cursor == cursor:
            break
        cursor = next_cursor
        if pages > 30:
            raise RuntimeError("Unexpectedly high page count; aborting")

    offsets = Counter()
    by_offset = {}
    for doi, item in records.items():
        pub = date_parts(item, "published")
        cre = date_parts(item, "created")
        if not pub or not cre:
            offsets["missing_date"] += 1
            continue
        off = pub[0] - cre[0]
        offsets[off] += 1
        by_offset.setdefault(off, []).append((doi, item, pub, cre))

    print(f"run_utc={run_utc}")
    print(f"query={API_URL}?filter={FILTER}&select={SELECT_FIELDS}")
    print(f"reported_total={reported_total}")
    print(f"pages={pages}")
    print(f"unique_dois={len(records)}")
    print("top_offsets=" + str(offsets.most_common(12)))

    def summarize_offset(off: int):
        rows = by_offset.get(off, [])
        same_md = 0
        has_full_pub = 0
        janeway = 0
        same_dep_cre = 0
        for _, item, pub, cre in rows:
            if len(pub) >= 3 and len(cre) >= 3:
                has_full_pub += 1
                if pub[1] == cre[1] and pub[2] == cre[2]:
                    same_md += 1
            url_str = ((item.get("resource") or {}).get("primary") or {}).get("URL") or ""
            if JANEWAY_RE.search(url_str):
                janeway += 1
            dep = date_parts(item, "deposited")
            if dep and len(dep) >= 3 and len(cre) >= 3 and dep[:3] == cre[:3]:
                same_dep_cre += 1
        print(
            f"offset={off}: n={len(rows)}, same_md={same_md}, full_pub_ymd={has_full_pub}, "
            f"janeway_url={janeway}, dep_eq_cre={same_dep_cre}"
        )

    print("\n--- Offset group summary & controls ---")
    for off in (10, 2, 3, 9, 11, 90, 100):
        summarize_offset(off)

    print("\n--- Offset == 10 breakdown ---")
    rows10 = by_offset.get(10, [])
    cre_year = Counter()
    cre_2026_m = Counter()
    after_2022_07 = 0
    after_2022_07_jw = 0
    members_jw = set()
    members_all = set()
    pub_jw = Counter()
    types_10 = Counter()

    for _, item, pub, cre in rows10:
        cy = cre[0]
        cre_year[cy] += 1
        if cy == 2026 and len(cre) >= 2:
            cre_2026_m[cre[1]] += 1
        url_str = ((item.get("resource") or {}).get("primary") or {}).get("URL") or ""
        is_jw = bool(JANEWAY_RE.search(url_str))
        member = item.get("member", "")
        publisher = item.get("publisher", "")
        types_10[item.get("type", "")] += 1
        if member:
            members_all.add(member)
        if is_jw:
            if member:
                members_jw.add(member)
            pub_jw[publisher] += 1
        if (cre[0], cre[1] if len(cre) >= 2 else 0) >= (2022, 7):
            after_2022_07 += 1
            if is_jw:
                after_2022_07_jw += 1

    print(f"created_year_counts={dict(sorted(cre_year.items()))}")
    print(f"created_2026_months={dict(sorted(cre_2026_m.items()))}")
    print(f"after_2022_07={after_2022_07}, after_2022_07_janeway={after_2022_07_jw}")
    print(f"distinct_members_all={len(members_all)}, distinct_members_janeway={len(members_jw)}")
    print(f"types={dict(types_10)}")
    print(f"top_janeway_publishers={pub_jw.most_common(10)}")

    out_dois_path = sys.argv[1] if len(sys.argv) > 1 else None
    if out_dois_path:
        with open(out_dois_path, "w", encoding="utf-8") as fh:
            for doi, _, _, _ in sorted(rows10):
                fh.write(doi + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
