"""Compare printed 4x4-torus ED energies (as read by me from the sources) with
own exact diagonalisation.  Values are copied from: Wang-Gu-Verstraete-Wen
arXiv:1112.3331v4 Table I (L=4 ED column); VarBench v1.1.0 square_16_P*.md
(total energy in Pauli units, divide by 4N=64); Wei et al. arXiv:2609.33193v1
appendix text (total energy, J2=0.5)."""
from decimal import Decimal
import ed

st, idx = ed.basis(8)
nn, dd = ed.bonds(True)
H1, H2 = ed.bond_matrix(st, idx, nn), ed.bond_matrix(st, idx, dd)

rows = [
    ("W16 TabI", 0.45, "-0.5383", 1), ("W16 TabI", 0.48, "-0.532034", 1), ("W16 TabI", 0.50, "-0.52862", 1),
    ("W16 TabI", 0.52, "-0.525938", 1), ("W16 TabI", 0.55, "-0.523595", 1), ("W16 TabI", 0.60, "-0.525896", 1),
    ("VB ED", 0.0, "-44.9139328", 64), ("VB ED", 0.4, "-35.2734575", 64),
    ("VB ED", 0.5, "-33.83169340557936", 64), ("VB ED", 0.6, "-33.6573326", 64),
    ("VB DMRG", 0.5, "-33.83169340557946", 64),
    ("Wei text", 0.5, "-8.4579233514", 16),
]
print("source g printed per-site(own) own printed-own in last printed digit")
for src, g, s, div in rows:
    E = ed.lowest(H1 + g * H2, 1)[0][0]
    own_scaled = Decimal(repr(float(E))) * Decimal(div) / Decimal(16)   # own value in printed units
    nd = len(s.split(".")[1])
    d = (Decimal(s) - own_scaled) / Decimal(1).scaleb(-nd)
    print(f"{src:9s} {g:4.2f} {s:>20} own={float(own_scaled):.14f} per-site={E/16:.13f} diff={float(d):+.4f} last-digit units")
