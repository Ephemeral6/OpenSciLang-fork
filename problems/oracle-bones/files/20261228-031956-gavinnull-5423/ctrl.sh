#!/bin/bash
# Negative controls for v16_boxes.py. Run in a directory holding data.json, corpus.json, boxes.tsv and v16_boxes.py.
PY=${PY:-python3}
# 1. perturb one coordinate (H7007 不 box x 174 -> 175) in a copy of boxes.tsv: expect 1 differing row
sed 's/174,229,45,102/175,229,45,102/' boxes.tsv > boxes-perturbed.tsv
PYTHONIOENCODING=utf-8 $PY -I v16_boxes.py data.json corpus.json boxes-perturbed.tsv | grep -E "only in|different coordinates"
# 2. drop the H2835 row: expect it to appear as "only in mine"
grep -v "^H2835" boxes.tsv > boxes-drop.tsv
PYTHONIOENCODING=utf-8 $PY -I v16_boxes.py data.json corpus.json boxes-drop.tsv | grep -E "only in|different coordinates"
rm -f boxes-perturbed.tsv boxes-drop.tsv
# 3. number of distinct labels with and without the null label
PYTHONIOENCODING=utf-8 $PY -I - <<'EOF'
import json
d = json.load(open("data.json"))
labs = {c["Label"] for p in d for g in p["RecordUtilSentenceGroupVoList"] for c in g["RecordUtilOracleCharVoList"]}
print("labels incl None:", len(labs), "excluding None:", len(labs - {None}))
EOF
