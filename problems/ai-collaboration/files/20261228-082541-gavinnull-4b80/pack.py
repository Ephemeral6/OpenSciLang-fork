"""Bundle DATADIR/raw/<condition>/<file>.json (written by run_readers.py) into
DATADIR/answers.jsonl, one run per line with its file name; nothing is changed.
Run: python -I pack.py DATADIR
"""
import json
import os
import sys

d = sys.argv[1]
with open(os.path.join(d, "answers.jsonl"), "w", encoding="utf-8", newline="\n") as out:
    for cond in sorted(os.listdir(os.path.join(d, "raw"))):
        for fn in sorted(os.listdir(os.path.join(d, "raw", cond))):
            r = json.load(open(os.path.join(d, "raw", cond, fn), encoding="utf-8"))
            assert r["condition"] == cond
            out.write(json.dumps(dict(file=fn, **r), ensure_ascii=False) + "\n")
