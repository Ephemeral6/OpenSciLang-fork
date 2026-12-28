# Arithmetic check for legacy-fd2316203e34 (Stoltz et al. 2021, Water 13, 1124); follows the original repro.py, plus integer enumeration
from fractions import Fraction as F
from itertools import product

IN = F(254, 10)  # mm per inch (exact, international inch)
print("half_inch_per_yr_mm", float(F(1, 2) * IN))                 # Sec 2.2
print("4.5in_over_50yr_mm_per_yr", float(F(9, 2) * IN / 50))      # Sec 1
print("ratio", float((F(1, 2) * IN) / (F(9, 2) * IN / 50)))
for b in (2000, 2017, 2018, 2021):
    r = F(1000, 2100 - b)
    print("1m_linear_from", b, "mm/yr", round(float(r), 3), "in/yr", round(float(r / IN), 4))
print("base_year_if_half_inch_linear", float(2100 - F(1000) / (F(1, 2) * IN)))
print("half_inch_x_83yr_(2017-2100)_mm", float(F(1, 2) * IN * 83))
mid = F(19955, 10)
print("Melet_43cm_over_1995.5-2100_mm/yr", round(float(F(430) / (2100 - mid)), 3))
for rate in (3, 4):
    print("43cm_rebased_2017_rate", rate, float(430 - rate * (2017 - mid)))

# Sec 3.1-3.4 response shares: (retreat, stay&adapt, stay w/o adapting)
n = {"CedarKey": 12, "ConchKey": 11, "FortMyersBeach": 21}
pct = {"CedarKey": (8, 42, 50), "ConchKey": (27, 55, 18), "FortMyersBeach": (24, 33, 43)}
tot = [F(0)] * 3
for k in n:
    tot = [a + F(p, 100) * n[k] for a, p in zip(tot, pct[k])]
print("pooled_pct_from_community_pcts", [round(float(x / 44 * 100), 1) for x in tot])
# integer counts per community whose rounded % equals the reported %
sols = {}
for k in n:
    sols[k] = [c for c in product(range(n[k] + 1), repeat=3)
               if sum(c) == n[k] and all(round(100 * ci / n[k]) == p for ci, p in zip(c, pct[k]))]
    print(k, "integer_solutions", sols[k])
summed = [sum(x) for x in zip(*[sols[k][0] for k in n])]
print("summed_counts", summed, "pct", [round(100 * s / 44, 1) for s in summed])
print("counts_matching_23/43/34_of_44",
      [c for c in product(range(45), repeat=3) if sum(c) == 44 and
       all(round(100 * ci / 44) == p for ci, p in zip(c, (23, 43, 34)))])
