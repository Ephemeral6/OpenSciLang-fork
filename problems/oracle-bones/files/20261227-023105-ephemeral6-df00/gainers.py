#!/usr/bin/env python3
"""列出各配置相对原框架 A 增益最大的字（按片数增加）。用法：python -I gainers.py corpus.json"""
import json, sys, importlib.util
from pathlib import Path
spec = importlib.util.spec_from_file_location("f2", Path(__file__).with_name("frames2.py"))
sys.argv_backup = sys.argv
src = Path(__file__).with_name("frames2.py").read_text(encoding="utf-8").replace("\nmain()\n", "\n")
ns = {}
exec(compile(src, "frames2.py", "exec"), ns)
sys.stdout.reconfigure(encoding="utf-8")
corpus = json.load(open(sys.argv[1], encoding="utf-8"))
occ = ns["occurrences"](corpus)
uC, _ = ns["find_units"](corpus, "")
uE, _ = ns["find_units"](corpus, "BD")
A = ns["table_for"](corpus, occ, "", set())
for name, cfg, u in (("B", "B", set()), ("C", "C", uC), ("D", "D", set()), ("E", "BCD", uE)):
    T = ns["table_for"](corpus, occ, cfg, u)
    g = sorted(T, key=lambda c: -(T[c][0] - A[c][0]))[:12]
    print(name, " ".join(f"{c}+{T[c][0]-A[c][0]}({A[c][0]}→{T[c][0]}/{T[c][1]})" for c in g))
print("C 的单位:", " ".join("".join(k) for k in sorted(uC)))
print("E 比 C 多出的单位:", " ".join("".join(k) for k in sorted(uE - uC)))
