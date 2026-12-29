"""Reduce win.jsonl (output of runwin.sh): all runs without coordinates to
win_summary.jsonl; the smallest-tau run of each k, with coordinates, to win_best.jsonl."""
import json
L = [json.loads(line) for line in open("win.jsonl")]
with open("win_summary.jsonl", "w") as out:
    for d in L:
        out.write(json.dumps({a: b for a, b in d.items() if a != "P"}) + "\n")
with open("win_best.jsonl", "w") as out:
    for k in sorted({d["k"] for d in L}):
        out.write(json.dumps(min((d for d in L if d["k"] == k), key=lambda d: d["tau"])) + "\n")
