#!/usr/bin/env python3
"""Reproduce the WALS 95A/96A/97A orphan history from public GitHub files.

Run: python wals_component_history.py > output.txt
Requires Python 3.9+ and network access. No local WALS checkout is needed.
Downloaded: 2026-12-27.
"""
import argparse
import csv
import hashlib
import io
import re
import sys
import time
import urllib.error
import urllib.request
from collections import defaultdict

RELEASES = {
    "v2011": [
        "https://raw.githubusercontent.com/cldf-datasets/wals/v2011/cldf/values.csv",
        "https://cdn.jsdelivr.net/gh/cldf-datasets/wals@v2011/cldf/values.csv",
    ],
    "v2013": [
        "https://raw.githubusercontent.com/cldf-datasets/wals/v2013/cldf/values.csv",
        "https://cdn.jsdelivr.net/gh/cldf-datasets/wals@v2013/cldf/values.csv",
    ],
    "v2020.6": [
        "https://raw.githubusercontent.com/cldf-datasets/wals/v2020.6/cldf/values.csv",
        "https://cdn.jsdelivr.net/gh/cldf-datasets/wals@v2020.6/cldf/values.csv",
    ],
}
COMMITS = {
    "Bira split (#39, 2020-01-27)": "https://github.com/cldf-datasets/wals/commit/ae957b7d183f87ea121ba8e862a7b7edf299305e.patch",
    "Gbaya split (#20, 2020-02-14)": "https://github.com/cldf-datasets/wals/commit/69731a38df1e5196a9b09d1300bae3e157338c76.patch",
}

# WALS 95A, 96A and 97A are cross-products of two component features.
# Only definite 1-4 values of each component determine a definite 1-4 composite.
COMPOSITES = {
    "95A": {
        "components": ("83A", "85A"),
        "derivation": {("1", "1"): "1", ("1", "2"): "2", ("2", "1"): "3", ("2", "2"): "4"},
    },
    "96A": {
        "components": ("83A", "90A"),
        # 90A: 1 = NRel, 2 = RelN
        "derivation": {("1", "2"): "1", ("1", "1"): "2", ("2", "2"): "3", ("2", "1"): "4"},
    },
    "97A": {
        "components": ("83A", "87A"),
        # 87A: 1 = AdjN, 2 = NAdj
        "derivation": {("1", "1"): "1", ("1", "2"): "2", ("2", "1"): "3", ("2", "2"): "4"},
    },
}
DEFINITE = {"1", "2", "3", "4"}


def download(urls):
    if isinstance(urls, str):
        urls = [urls]
    errors = []
    for url in urls:
        for attempt in range(1, 4):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-WALS-check/1.0"})
                with urllib.request.urlopen(req, timeout=120) as response:
                    return response.read(), url
            except (urllib.error.URLError, TimeoutError) as exc:
                errors.append(f"{url} attempt {attempt}: {exc}")
                time.sleep(attempt)
    raise RuntimeError("Download failed:\n" + "\n".join(errors))


def read_values(raw):
    rows = {}
    for row in csv.DictReader(io.StringIO(raw.decode("utf-8"))):
        rows[(row["Language_ID"], row["Parameter_ID"])] = (row["Value"], row["Source"])
    return rows


def analyze(values):
    result = {}
    for composite, spec in COMPOSITES.items():
        a_feat, b_feat = spec["components"]
        counts = {"complete": 0, "agree": 0, "conflict": 0, "ambiguous": 0, "orphan": 0}
        orphans = []
        conflicts = []
        for (language, feature), (value, source) in values.items():
            if feature != composite or value not in DEFINITE:
                continue
            a = values.get((language, a_feat), (None, None))[0]
            b = values.get((language, b_feat), (None, None))[0]
            if a is None or b is None:
                counts["orphan"] += 1
                orphans.append((language, composite, value, a, b, source))
                continue
            expected = spec["derivation"].get((a, b))
            if expected is None:
                counts["ambiguous"] += 1
                continue
            counts["complete"] += 1
            if expected == value:
                counts["agree"] += 1
            else:
                counts["conflict"] += 1
                conflicts.append((language, composite, value, a, b, expected))
        result[composite] = {"counts": counts, "orphans": orphans, "conflicts": conflicts}
    return result


def orphan_keys(analysis):
    return {
        (language, feature)
        for feature, data in analysis.items()
        for language, _, _, _, _, _ in data["orphans"]
    }


def show_rows(values, language, features):
    for feature in features:
        value, source = values.get((language, feature), (None, None))
        print(f"  {language} {feature}: value={value!r} source={source!r}")


def parse_patch(text, feature_numbers, old_pk, new_pk):
    """Return component rows whose language_pk changes old_pk -> new_pk."""
    section = []
    active = False
    for line in text.splitlines():
        if line.startswith("diff --git "):
            active = line.endswith("raw/valueset.csv")
        elif active:
            section.append(line)

    minus = defaultdict(dict)
    plus = defaultdict(dict)
    for line in section:
        if line.startswith(("---", "+++")):
            continue
        if line.startswith(("-", "+")):
            sign = line[0]
            body = line[1:]
            fields = next(csv.reader([body]))
            if len(fields) < 6:
                continue
            record_id = fields[2]
            feature = record_id.split("-", 1)[0]
            if feature not in feature_numbers:
                continue
            target = minus if sign == "-" else plus
            target[fields[0]] = fields

    moved = []
    for pk, new_fields in plus.items():
        old_fields = minus.get(pk)
        if not old_fields:
            continue
        if old_fields[5] == old_pk and new_fields[5] == new_pk:
            moved.append((new_fields[2], old_fields[5], new_fields[5]))
    return moved


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", help="also write the report to this UTF-8 file")
    args = parser.parse_args()

    output_path = None
    if args.out:
        output_path = open(args.out, "w", encoding="utf-8", newline="\n")
        class Tee:
            def write(self, text):
                sys.__stdout__.write(text)
                output_path.write(text)
            def flush(self):
                sys.__stdout__.flush()
                output_path.flush()
        sys.stdout = Tee()

    try:
        run()
    finally:
        if output_path:
            sys.stdout = sys.__stdout__
            output_path.close()


def run():
    values = {}
    print("=== Downloads ===")
    for tag, urls in RELEASES.items():
        raw, url = download(urls)
        digest = hashlib.sha256(raw).hexdigest()
        values[tag] = read_values(raw)
        print(f"{tag}: {url}")
        print(f"  bytes={len(raw)} sha256={digest}")

    analyses = {}
    print("\n=== Definite composite values (1-4) by release ===")
    for tag in RELEASES:
        analyses[tag] = analyze(values[tag])
        for feature, data in analyses[tag].items():
            c = data["counts"]
            print(
                f"{tag} {feature}: complete={c['complete']} agree={c['agree']} "
                f"conflict={c['conflict']} ambiguous={c['ambiguous']} orphan={c['orphan']}"
            )
            for row in data["conflicts"]:
                print("  conflict:", row)

    print("\n=== Orphans in v2020.6 ===")
    for feature, data in analyses["v2020.6"].items():
        for row in data["orphans"]:
            print(" ", row)
    print("count:", len(orphan_keys(analyses["v2020.6"])))

    print("\n=== Orphans added between v2011 and v2013 ===")
    new_2013 = orphan_keys(analyses["v2013"]) - orphan_keys(analyses["v2011"])
    for language, feature in sorted(new_2013):
        print(f"{language} {feature}")
        show_rows(values["v2011"], language, [feature] + list(COMPOSITES[feature]["components"]))
        show_rows(values["v2013"], language, [feature] + list(COMPOSITES[feature]["components"]))

    print("\n=== Cree (Swampy) cea ===")
    show_rows(values["v2011"], "cea", ["83A", "85A", "95A"])
    show_rows(values["v2013"], "cea", ["83A", "85A", "95A"])
    show_rows(values["v2020.6"], "cea", ["83A", "85A", "95A"])

    print("\n=== Ngbaka (Minagende) ngb and Ngbaka (Ma'bo) nbm ===")
    show_rows(values["v2011"], "ngb", ["83A", "85A", "95A"])
    show_rows(values["v2013"], "ngb", ["83A", "85A", "95A"])
    show_rows(values["v2013"], "nbm", ["83A", "85A", "95A"])
    removed_thomas = sorted(
        feature
        for (language, feature), (value, source) in values["v2011"].items()
        if language == "ngb" and source and "Thomas-1963" in source
    )
    still_ngb = [feature for feature in removed_thomas if ("ngb", feature) in values["v2013"]]
    on_nbm = [
        feature
        for feature in removed_thomas
        if values["v2013"].get(("nbm", feature), (None, None))[1]
        and "Thomas-1963" in values["v2013"][("nbm", feature)][1]
    ]
    print("v2011 ngb rows sourced to Thomas-1963:", len(removed_thomas), removed_thomas)
    print("still in ngb v2013:", still_ngb)
    print("present in nbm v2013 with Thomas-1963:", len(on_nbm))

    print("\n=== Bila/Bera and Gbaya splits ===")
    for language in ["bia", "brq", "gbk", "gbs"]:
        print(language)
        show_rows(values["v2013"], language, ["81A", "82A", "83A", "85A", "86A", "87A", "95A", "96A", "97A"])
        show_rows(values["v2020.6"], language, ["81A", "82A", "83A", "85A", "86A", "87A", "95A", "96A", "97A"])

    print("\n=== Split commit patches ===")
    for label, url in COMMITS.items():
        raw_bytes, fetched_url = download(url)
        raw = raw_bytes.decode("utf-8", errors="replace")
        print(label, fetched_url)
        if "Bira split" in label:
            moved = parse_patch(raw, {"83A", "85A", "87A", "95A", "97A"}, "1103", "2680")
        else:
            moved = parse_patch(raw, {"83A", "87A", "95A", "97A"}, "1547", "2684")
        print("  target component rows moved to the new language_pk:")
        for record_id, old_pk, new_pk in moved:
            print(f"   {record_id}: language_pk {old_pk} -> {new_pk}")
        for feature in ["95A", "97A"]:
            print(f"  {feature} diff lines mentioning the feature:")
            for line in raw.splitlines():
                if feature in line and line.startswith(("-", "+")) and not line.startswith(("---", "+++")):
                    print("   ", line[:160])


if __name__ == "__main__":
    main()
