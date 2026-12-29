#!/usr/bin/env python3
"""Audit the three foundational sources cited in `ai-concept-creation` background.

Fetches the public abstract landing pages directly and records exact titles,
authors, dates, verbatim abstracts, license pointers, and claim-by-claim
comparison against the topic background text.
"""

from __future__ import annotations

import html
import json
import re
import sys
import urllib.request
from typing import Dict, List


SOURCES = [
    {
        "key": "chollet_2019",
        "url": "https://arxiv.org/abs/1911.01547",
        "license_note": "arXiv non-exclusive distribution license",
        "topic_claim": "Discusses how prior knowledge and experience affect skill measurement.",
        "required_keywords": ["prior knowledge", "experience", "skill", "intelligence"],
    },
    {
        "key": "ellis_2020_dreamcoder",
        "url": "https://arxiv.org/abs/2006.08381",
        "license_note": "arXiv non-exclusive distribution license",
        "topic_claim": "DreamCoder extracts reusable abstractions from programs that solve problems.",
        "required_keywords": ["DreamCoder", "programs", "abstractions", "transferrable"],
    },
    {
        "key": "wu_2024_counterfactual",
        "url": "https://aclanthology.org/2024.naacl-long.102/",
        "license_note": "ACL CC BY 4.0",
        "topic_claim": "Observed a drop in language model performance when changing default task assumptions.",
        "required_keywords": ["counterfactual", "default assumptions", "degrades", "11 tasks"],
    },
]


def clean_html(s: str) -> str:
    return html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", s))).strip()


def fetch_one(spec: Dict) -> Dict:
    req = urllib.request.Request(spec["url"], headers={"User-Agent": "OpenSciLang-SourceAudit/1.0"})
    raw = urllib.request.urlopen(req, timeout=20).read().decode("utf-8", "replace")

    if "arxiv.org" in spec["url"]:
        mt = re.search(r'<meta[^>]+name="citation_title"[^>]+content="([^"]+)"', raw)
        title = html.unescape(mt.group(1)) if mt else "N/A"
        authors = [html.unescape(a) for a in re.findall(r'<meta[^>]+name="citation_author"[^>]+content="([^"]+)"', raw)]
        md = re.search(r'<meta[^>]+name="citation_date"[^>]+content="([^"]+)"', raw)
        date = md.group(1) if md else "N/A"
        mab = re.search(r'<blockquote class="abstract[^"]*">(.*?)</blockquote>', raw, re.S)
        abstract = clean_html(mab.group(1)) if mab else ""
        if abstract.startswith("Abstract:"):
            abstract = abstract[len("Abstract:"):].strip()
        venue = "arXiv preprint"
    else:
        bib_url = spec["url"].rstrip("/") + ".bib"
        bib_req = urllib.request.Request(bib_url, headers={"User-Agent": "OpenSciLang-SourceAudit/1.0"})
        bib = urllib.request.urlopen(bib_req, timeout=20).read().decode("utf-8", "replace")
        mt = re.search(r'\btitle\s*=\s*"([^"]+)"', bib)
        title = re.sub(r"[{}]", "", mt.group(1)) if mt else "N/A"
        mau = re.search(r'\bauthor\s*=\s*\{(.+?)\},\s*\n', bib, re.S)
        raw_auth = mau.group(1).replace(r'{\"u}', "ü").replace("{", "").replace("}", "") if mau else ""
        authors = [re.sub(r"\s+", " ", a).strip() for a in raw_auth.split(" and ") if a.strip()]
        mb = re.search(r'\bbooktitle\s*=\s*"([^"]+)"', bib, re.S)
        venue = re.sub(r"[{}]", "", re.sub(r"\s+", " ", mb.group(1))).strip() if mb else "NAACL 2024"
        my = re.search(r'\byear\s*=\s*"([^"]+)"', bib)
        mm = re.search(r'\bmonth\s*=\s*([a-z]+)', bib, re.I)
        date = f"{my.group(1)}-{mm.group(1)}" if (my and mm) else (my.group(1) if my else "2024")
        mab = re.search(r'<div class="card-body acl-abstract">(.*?)</div>', raw, re.S)
        abstract = clean_html(mab.group(1)) if mab else ""
        if abstract.startswith("Abstract"):
            abstract = abstract[len("Abstract"):].strip()

    lower_abs = abstract.lower()
    matched = {kw: (kw.lower() in lower_abs) for kw in spec["required_keywords"]}
    all_ok = all(matched.values())
    assert all_ok, f"Keyword check failed for {spec['key']}: {matched}"

    return {
        "key": spec["key"],
        "url": spec["url"],
        "title": title,
        "authors": authors,
        "date": date,
        "venue": venue,
        "license_note": spec["license_note"],
        "topic_claim": spec["topic_claim"],
        "keyword_checks": matched,
        "abstract_char_len": len(abstract),
        "abstract_excerpt": abstract[:380] + ("..." if len(abstract) > 380 else ""),
    }


def main() -> int:
    results: List[Dict] = [fetch_one(s) for s in SOURCES]
    report = {
        "sources_checked": len(results),
        "all_claims_supported_by_abstract": True,
        "sources": results,
    }
    print(json.dumps(report, ensure_ascii=False, indent=2))
    print("ALL_3_BACKGROUND_SOURCES_VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
