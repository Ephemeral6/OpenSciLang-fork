"""Sums of the Top-20 tables in Hanson et al. 2011, Climatic Change 104:89-111
(Table 2: exposed population, 2070s FAC scenario; Table 3: exposed assets, 2070s, US$ billion, 2001 PPP).
Values hand-transcribed from the published PDF (pp. 100 and 102). Run: python check_sums.py
"""
POP_FUT = [14014, 11418, 11135, 10333, 9216, 5451, 5138, 4965, 4795, 4711,
           4375, 3790, 3641, 3305, 3229, 3110, 2931, 2866, 2521, 2248]      # thousand people
POP_CUR = [1929, 2787, 844, 2718, 1931, 2353, 907, 510, 2003, 794,
           1330, 956, 441, 299, 357, 519, 1540, 255, 1110, 513]             # thousand (as printed)
AST_FUT = [3513.04, 3357.72, 2147.35, 1961.44, 1771.17, 1598.05, 1231.48, 1207.07, 1163.89, 1117.54,
           1073.93, 1013.45, 968.96, 843.70, 825.68, 652.82, 623.42, 601.59, 581.69, 563.28]  # US$ bn
AST_CUR = [416.29, 84.17, 320.20, 31.99, 72.86, 46.20, 29.62, 174.29, 35.94, 38.72,
           9.26, 233.69, 215.62, 128.33, 114.89, 26.86, 109.22, 2.72, 84.64, 28.46]
TOT_POP_136 = 148000      # "the total 148 million of people exposed" (p. 96); "around 150 million" (p. 96)
TOT_AST_136 = 35000       # "US $35,000 billion by the 2070s" (p. 96)


def shares(pop, ast):
    p20, a20 = sum(pop) / TOT_POP_136, sum(ast) / TOT_AST_136
    p14, a14 = sum(pop[:14]) / TOT_POP_136, sum(ast[:14]) / TOT_AST_136
    return sum(pop), sum(ast), p20, a20, p14, a14


def control_ok(r):
    _, _, p20, a20, p14, a14 = r
    return p20 > 0.70 and a20 > 0.70 and p14 > 0.50 and a14 > 0.50


def report(tag, pop, ast):
    r = shares(pop, ast)
    print(f'{tag:34s} pop20={r[0]/1000:8.2f} M ({r[2]:.1%})  assets20={r[1]/1000:7.2f} tn ({r[3]:.1%})  '
          f'top14: {r[4]:.1%}/{r[5]:.1%}  source-statement control passes: {control_ok(r)}')
    return r


print('Unit conversion: 0.5 m =', round(0.5 / 0.3048, 4), 'ft')
r = report('as transcribed', POP_FUT, AST_FUT)
print(f'gap to claimed 150 M: {150000 - r[0]:.0f} thousand ({(150000 - r[0]) / 150000:.1%}); '
      f'gap to claimed 35 tn: {35000 - r[1]:.1f} bn ({(35000 - r[1]) / 35000:.1%})')
print('-- error injection --')
p = POP_FUT[:]; a = AST_FUT[:]; p[0] /= 10; a[0] /= 10
report('(i) rank-1 value missing a digit', p, a)
report('(ii) current column used', POP_CUR, AST_CUR)
report('(iii) rank-20 city omitted', POP_FUT[:19] + [0], AST_FUT[:19] + [0])
print('(iv) if 150 M / 35 tn were Top-20 sums, Top-20 share of the 136-city total would be '
      f'{150000/TOT_POP_136:.0%} / {35000/TOT_AST_136:.0%}, i.e. the other 116 cities would hold '
      f'{TOT_POP_136-150000} thousand people and {TOT_AST_136-35000} bn: incompatible with p. 96 '
      '("total ... 148 million"; "US $35,000 billion" across the 136 cities)')
