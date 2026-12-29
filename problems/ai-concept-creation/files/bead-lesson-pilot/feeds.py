"""Produce the integer inputs for the two standalone control programs.

python feeds.py four T | ./four
python feeds.py four H | ./four
python feeds.py anneal | ./anneal
"""
import json
import sys
from pathlib import Path

from loom import generate

batches = {f"T{i}": generate(81300+i) for i in range(1, 5)}
batches.update(json.loads(Path("held.json").read_text(encoding="utf-8")))
if sys.argv[1] == "four":
    for block, worlds in batches.items():
        if block.startswith(sys.argv[2]):
            for n, w in enumerate(worlds, 1):
                print(f"{block}-{n}", *sum(w["moves"], []))
elif sys.argv[1] == "anneal":
    controls = {}
    for f in ("teacher-four.jsonl", "student-four.jsonl"):
        for line in Path(f).read_text(encoding="ascii").splitlines():
            r = json.loads(line)
            controls[r["id"]] = r["budgets"][-1]["tables"]
    for j, (block, worlds) in enumerate(batches.items()):
        for n, w in enumerate(worlds, 1):
            key = f"{block}-{n}"
            payload = json.loads(Path(f"cache/{key}.json").read_text(encoding="utf-8"))
            assert w == payload["world"]
            items = controls[key]
            print(key, 910000 + 8*(4*j+n-1), *sum(w["moves"], []),
                  *payload["base"], len(items), *sum(items, []))
else:
    raise ValueError("select four T, four H or anneal")
