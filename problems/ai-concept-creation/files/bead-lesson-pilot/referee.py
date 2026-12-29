"""Audit human-readable session records, regenerate all scores from supplied tables.

Usage: python referee.py > ratings.json
Recomputing parent labels from scratch can take several minutes on a single core.
"""
import json
import re
import statistics as st
from pathlib import Path
from cache_worlds import get
from loom import evaluate, generate, mass, labels, refine, conflict


def session(answer):
    """No repair or partial extraction. The host may remove one enclosing code fence."""
    a = answer.strip()
    m = re.fullmatch(r"```(?:json)?\s*(.*?)\s*```", a, re.S)
    obj = json.loads(m[1] if m else a)
    if (not isinstance(obj, dict) or set(obj) != {"cells", "worlds"}
            or type(obj["cells"]) != int or type(obj["worlds"]) != list
            or len(obj["worlds"]) != 4):
        raise ValueError("invalid sheet")
    return obj["cells"], obj["worlds"]


def score(batch, text):
    try:
        cells, tables = session(text)
        failure = False
    except ValueError:
        cells, tables = None, [None]*4
        failure = True
    rows = [evaluate(w, base, group, item)
            for (w, base, group, _), item in zip(batch, tables, strict=True)]
    return {"mean": st.mean(row["score"] for row in rows), "cells": cells,
            "format_failure": failure, "rows": rows}


def check_baseline(batch, controls):
    out = []
    for (w, base, group, stats), row in zip(batch, controls, strict=True):
        assert stats == row["old"] and row["truth"] == mass(group)
        assert [a["orbits"] for a in row["budgets"]] == [4096, 65536, 700624]
        for item in row["budgets"]:
            for size in (1, 2):
                primary = evaluate(w, base, group, item["tables"][:size])
                assert primary["status"] in {"empty", "ok"}
                assert primary["before"]-primary["extra"] == item["one" if size == 1 else "two"]
        out.append({"room": 1 - mass(group)/mass(base),
                    "greedy": [1 - b["two"]/mass(base) for b in row["budgets"]],
                    "union": 1 - row["budgets"][-1]["union"]/mass(base)})
    return out


def main():
    control = {}
    for src in sorted(Path(".").glob("*-four.jsonl")):
        for line in src.read_text(encoding="ascii").splitlines():
            obj = json.loads(line)
            assert obj["id"] not in control
            control[obj["id"]] = obj
    sheets = {f"T{i}": generate(81300+i) for i in range(1, 5)}
    if Path("held.json").exists():
        sheets.update(json.loads(Path("held.json").read_text(encoding="utf-8")))
    out = {}
    for group_id, worlds in sheets.items():
        batch = list(get("cache", group_id, worlds))
        baseline = check_baseline(batch, [control[f"{group_id}-{i}"] for i in range(1, 5)])
        output = {"baseline": baseline, "sessions": {}}
        if Path("sessions.json").exists():
            logs = json.loads(Path("sessions.json").read_text(encoding="utf-8"))
        else:
            logs = {p.stem: json.loads(p.read_text(encoding="utf-8"))
                    for p in Path("records").glob("*.json")}
        for sid, doc in sorted(logs.items()):
            if sid.startswith(group_id) and sid.endswith(("_1", "_2")):
                output["sessions"][sid] = score(batch, doc["answer"])
        out[group_id] = output
    print(json.dumps(out, ensure_ascii=False, allow_nan=False))


if __name__ == "__main__":
    main()
