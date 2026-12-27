"""补充：正午组去掉 15 号站后的最大差值（多位小数）与精确双侧符号检验。用法：python extra.py KELVIN_CSV"""
import sys
from math import comb
sys.path.insert(0, __import__("os").path.dirname(__file__))
import recompute as R
rows = R.load(sys.argv[1]); g = R.groups(rows)
for ref in ("CTD", "TidbiT", "iButton", "ISAR"):
    d = R.diffs(rows, ref)
    rest = [d[i] for i in sorted(g["noon"]) if i in d and i != 15]
    pos = sum(x > 0 for x in rest); neg = sum(x < 0 for x in rest); n = pos + neg
    k = min(pos, neg)
    p = min(1.0, 2 * sum(comb(n, j) for j in range(k + 1)) / 2 ** n)
    print(f"{ref:8s} 正午去 15：N={len(rest)} 最大={max(rest):.5f} 正={pos} 负={neg} 零={len(rest)-n} 符号检验双侧 p={p:.3f}")
