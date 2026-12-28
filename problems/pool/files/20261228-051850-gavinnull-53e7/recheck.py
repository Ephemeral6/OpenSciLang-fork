"""Independent re-check for legacy-fda95f8a38c8 (exact rationals, stdlib only).

R1  Ohm 1827 p.148: u = (A/L) y - O + c.  Segment change du = S*dlam - dO.
R2  Same A, L (same S = A/L) but different segment drops -> S = A/L alone
    does not fix an element drop.
R3  Half-up rounding Q(x) = floor(x + 1/2) of two non-negative factors:
    relative error |Q(i)Q(r) - i r| / (i r) over a rational grid; max and argmax.
R4  Absolute bounds |ir - Q(i)Q(r)| <= (Q(i)+Q(r))/2 + 1/4 and, for a series
    sum R = r1 + r2, |iR - Q(i)(Q(r1)+Q(r2))| <= Q(i) + R^/2 + 1/2.
R5  First (i, r) in lexicographic order where u16 wrap or u8 narrowing of r
    changes i*r.
"""
import json
from fractions import Fraction as F
from math import floor


def Q(x):
    return floor(x + F(1, 2))


def profile(parts):
    # parts: list of (jump at start of part, reduced length of part)
    A = sum(j for j, _ in parts)
    L = sum(l for _, l in parts)
    S = A / L
    y = O = F(0)
    du = []
    for j, l in parts:
        u0 = S * y - O
        O += j
        y += l
        du.append(S * y - O - u0)
    return S, du


out = {}

# R1: battery (jump 10, lambda 1) + resistor (lambda 4)
S, du = profile([(F(10), F(1)), (F(0), F(4))])
out['R1_battery_resistor'] = {'S': str(S), 'du': [str(d) for d in du],
                              'S_lambda': [str(S * 1), str(S * 4)]}
# R1b: jumps +5, -5, +10; lambdas 1, 1, 3
S, du = profile([(F(5), F(1)), (F(-5), F(1)), (F(10), F(3))])
out['R1_netzero'] = {'S': str(S), 'du': [str(d) for d in du],
                     'first_two_sum': str(du[0] + du[1]), 'S_times_2': str(S * 2)}

# R2: A = 2, L = 2 in both circuits; element of interest is part 2
S_a, du_a = profile([(F(2), F(1)), (F(0), F(1))])
S_b, du_b = profile([(F(2), F(F(3, 2))), (F(0), F(1, 2))])
out['R2_same_S_diff_drop'] = {'S': [str(S_a), str(S_b)],
                              'element_drop': [str(du_a[1]), str(du_b[1])]}

# R3: relative error on grid step 1/20 in [0, 5]^2, excluding zero truth
worst, arg, n = F(0), None, 0
vals = [F(k, 20) for k in range(101)]
for i in vals:
    for r in vals:
        t = i * r
        if t == 0:
            continue
        n += 1
        e = abs(Q(i) * Q(r) - t) / t
        if e > worst:
            worst, arg = e, (str(i), str(r))
out['R3_rel_err'] = {'points': n, 'max': str(worst), 'argmax': arg,
                     'at_0.4_1000': str(abs(Q(F(2, 5)) * Q(F(1000)) - 400) / 400),
                     'at_0.5_0.5': str(abs(Q(F(1, 2)) ** 2 - F(1, 4)) / F(1, 4))}

# R4: absolute bounds
viol1 = viol2 = 0
w1 = w2 = F(0)
vals = [F(k, 8) for k in range(81)]
for i in vals:
    for r in vals:
        e = abs(i * r - Q(i) * Q(r))
        w1 = max(w1, e)
        viol1 += e > F(Q(i) + Q(r), 2) + F(1, 4)
vals = [F(k, 4) for k in range(41)]
for i in vals:
    for r1 in vals:
        for r2 in vals:
            Rh = Q(r1) + Q(r2)
            e = abs(i * (r1 + r2) - Q(i) * Rh)
            w2 = max(w2, e)
            viol2 += e > Q(i) + F(Rh, 2) + F(1, 2)
out['R4'] = {'single_violations': viol1, 'single_worst': str(w1),
             'series_violations': viol2, 'series_worst': str(w2)}

# R5
wrap = narrow = None
for i in range(256):
    for r in range(65536):
        p = i * r
        if wrap is None and p % 65536 != p:
            wrap = [i, r, p, p % 65536]
        if narrow is None and i * (r % 256) != p:
            narrow = [i, r, p, i * (r % 256)]
    if wrap and narrow:
        break
out['R5'] = {'u16_wrap_first': wrap, 'u8_narrow_first': narrow,
             'max_u8_u16': 255 * 65535, 'u32_max': 2 ** 32 - 1}

print(json.dumps(out, sort_keys=True, indent=1))
