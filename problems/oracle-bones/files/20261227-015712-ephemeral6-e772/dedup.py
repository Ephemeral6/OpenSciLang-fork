"""去重后的框架比例：用 reliability.examples 的去重（每片一条、用字六成以上相同只留一条），再按 frames.py 的框架计。
在仓库根目录运行：python3 dedup.py（与 frames.py 放在同一目录）。"""
import sys
from pathlib import Path
sys.path.insert(0, "problems/oracle-bones/tools")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import reliability as R, frames as F
rows = [(p, l, l.index("◎")) for p, l, _ in R.examples(False)["[2lep3]"]]
print(len(rows), F.rates(rows)[0])
