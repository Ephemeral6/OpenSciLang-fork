"""Extra checks: duplicate lines within a piece, piece-level counts."""
import json, sys
from collections import Counter
sys.path.insert(0, ".")
from recount import pairs, has_animal
c = json.load(open(sys.argv[1], encoding="utf-8"))
ps = pairs(c)
dup = Counter((p, ln) for p, _, ln in ps)
print("piece+line occurring >1 among pairs:", [(p, "".join(l), n) for (p, l), n in dup.items() if n > 1])
pieces = {p for p, _, _ in ps}
apieces = {p for p, m, _ in ps if has_animal(m)}
print("distinct pieces:", len(pieces), "pieces with animal pair:", len(apieces))
