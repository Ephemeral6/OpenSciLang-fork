"""Hand-audit helper: for every run scored as a detection, check that the answer text
contains at least one marker substring for the planted error (a fragment of the corrected
value or a keyword); print the runs that do not, for reading by hand. This is a loose
screen: a match does not validate the stated correction (e.g. "1.567" also matches a
slightly wrong 1.5672). Run: python -I audit_reasons.py DATADIR [DATADIR ...]
(reads DATADIR/key.json and DATADIR/answers.jsonl from pack.py)
"""
import json
import os
import re
import sys

# Any one of these strings in the answer counts as a marker match (not a validated correction).
MARKERS = {
    "I02": ["e-14", "10^-14", "10^(-14)", "-14"], "I04": ["133"], "I06": ["0.02", "998"],
    "I08": ["ln 2", "ln(2)", "ln2", "0.693"], "I10": ["5/36"], "I13": ["radius", "10 µm", "1.0e-10", "1e-10"],
    "I15": ["sqrt(n)", "√n", "sqrt(25)", "√25", "/5", "2.0"], "I17": ["199"], "I18": ["318", "c − v", "c - v"],
    "I20": ["771"], "I22": ["2/5", "frac{2}{5}"], "I24": ["1/30", "30 cm"],
    "B02": ["6Dt", "6 D t", "6D t", "6·D", "6×", "6 ×", "6e-9", "6.0e-9", "77"], "B03": ["Reynolds", "Re "],
    "B05": ["synodic", "29.5"], "B07": ["correlat"], "B09": ["T_h /", "T_h/", "308.15/35", "308.15 / 35", "8.80", "8.8"],
    "B11": ["(γ-1)/γ", "(γ − 1)/γ", "(gamma - 1)/gamma", "(gamma-1)/gamma", "579", "0.286", "0.2857"],
    "B13": ["3600", "206", "1.38"], "B15": ["0.99", "0.0495"],
    "C01": ["1.567"], "C03": ["6.674"], "C05": ["1.083"], "C07": ["3.02"], "C09": ["3744", "3,744"],
    "C11": ["2.918"], "C13": ["2.54"], "C15": ["5027", "5.03", "5,027"],
}
VERDICT = re.compile(r"^[\s*#>_-]*VERDICT[\s*_]*:[\s*_]*(NO_ERROR|ERROR)", re.I | re.M)
STEP = re.compile(r"^[\s*#>_-]*STEP[\s*_]*:[\s*_]*\(?(\d+|NONE)", re.I | re.M)

sys.stdout.reconfigure(encoding="utf-8")
n = unmatched = 0
for d in sys.argv[1:]:
    key = {k["id"]: k for k in json.load(open(os.path.join(d, "key.json"), encoding="utf-8"))}
    for line in open(os.path.join(d, "answers.jsonl"), encoding="utf-8"):
        r = json.loads(line)
        k = key[r["item"]]
        if k["correct"] or not r["ok"]:
            continue
        v, s = VERDICT.findall(r["answer"]), STEP.findall(r["answer"])
        if not (v and v[-1].upper() == "ERROR" and s and s[-1] == str(k["error_step"])):
            continue
        n += 1
        text = r["answer"].replace("\\", "")
        if not any(m.lower() in text.lower() for m in MARKERS[r["item"]]):
            unmatched += 1
            print("--", r["condition"], r["file"], "|", text[-400:].replace("\n", " "))
print("detections:", n, "without a marker:", unmatched)
