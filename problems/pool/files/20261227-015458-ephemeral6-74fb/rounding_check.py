"""Independent exact check of the rounded FTCS claims (alpha=dt=1, dx=2, r=1/4).

Written from the claims only; does not import or run any archived code.
Usage: python -I rounding_check.py [--mutant NAME]
Mutants: plus1 (ties-up uses +1), neighbor (wrong neighbour), claims (wrong claimed values).
"""
import math
import sys
from fractions import Fraction as F

MUTANT = sys.argv[sys.argv.index("--mutant") + 1] if "--mutant" in sys.argv else None
FAIL = []


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))
    if not ok:
        FAIL.append(name)


def stencil_sum(u, j):
    if MUTANT == "neighbor":
        right = u[j + 2] if j + 2 < len(u) else 0
        return u[j - 1] + 2 * u[j] + right
    return u[j - 1] + 2 * u[j] + u[j + 1]


def r_ties_up(s):
    return (s + 1) // 4 if MUTANT == "plus1" else (s + 2) // 4


def r_floor(s):
    return s // 4


def r_half_even(s):
    q, rem = divmod(s, 4)
    if rem < 2:
        return q
    if rem > 2:
        return q + 1
    return q if q % 2 == 0 else q + 1


def step(u, rule):
    """One step; rule None means exact rational."""
    out = [0] * len(u)
    for j in range(1, len(u) - 1):
        s = stencil_sum(u, j)
        out[j] = F(s, 4) if rule is None else rule(s)
    return out


def tot(u):
    return sum(u[1:-1])


def sq(u):
    return sum(x * x for x in u[1:-1])


def parab(n):
    return [j * (n - j) for j in range(n + 1)]


claims = {
    "floor_first_fixed": 22, "peak510": 65025, "corner": True,
}
if MUTANT == "claims":
    claims = {"floor_first_fixed": 21, "peak510": 65026, "corner": False}

# ---------- positive control (a): sine-mode amplification of exact update ----------
for n in (8, 16):
    for k in (1, 3):
        u = [math.sin(k * math.pi * j / n) for j in range(n + 1)]
        v = [0.0] * (n + 1)
        for j in range(1, n):
            v[j] = (u[j - 1] + 2 * u[j] + u[j + 1]) / 4 if MUTANT != "neighbor" else \
                (u[j - 1] + 2 * u[j] + (u[j + 2] if j + 2 <= n else 0)) / 4
        g = 1 - math.sin(k * math.pi / (2 * n)) ** 2  # 1-4 r s, r=1/4
        err = max(abs(v[j] - g * u[j]) for j in range(1, n))
        check(f"posctrl sine mode N={n} k={k} amplification", err < 1e-12, f"maxdev={err:.2e}")

# ---------- C1 ----------
u0 = [0, 1, 0, 1, 0]
ex = step(u0, None)
check("C1 exact first step", ex == [0, F(1, 2), F(1, 2), F(1, 2), 0] and tot(ex) == F(3, 2) and sq(ex) == F(3, 4))
tu = step(u0, r_ties_up)
check("C1 ties-up row 0,1,1,1,0 sum 3 sq 3", tu == [0, 1, 1, 1, 0] and tot(tu) == 3 and sq(tu) == 3, str(tu))
check("C1 ties-up row is fixed", step(tu, r_ties_up) == tu)
check("C1 floor and half-even give zeros", step(u0, r_floor) == [0] * 5 and step(u0, r_half_even) == [0] * 5)
check("C1 sums grow by 50% (2->3)", tot(u0) == 2 and sq(u0) == 2 and F(tot(tu), tot(u0)) == F(3, 2) and F(sq(tu), sq(u0)) == F(3, 2))
ok = all(abs(tu[j] - ex[j]) <= F(1, 2) and min(u0[j-1:j+2]) <= tu[j] <= max(u0[j-1:j+2]) for j in range(1, 4))
check("C1 half-tick and local min/max respected", ok)
check("C1 exact row max is 1/2", max(ex) == F(1, 2))

# ---------- C2 ----------
evens = list(range(4, 511, 2))
fixed = all(step(parab(n), r_ties_up) == parab(n) for n in evens)
check("C2 j(N-j) fixed under ties-up for even N 4..510", fixed)
check("C2 count of even grids is 254", len(evens) == 254, str(len(evens)))
check("C2 peak N^2/4 and N=510 peak", all(max(parab(n)) == n * n // 4 for n in evens) and max(parab(510)) == claims["peak510"], str(max(parab(510))))
check("C2 N=512 peak 65536 exceeds u16", max(parab(512)) == 65536 > 65535)
# extra (not a doc claim): odd N also fixed under ties-up; largest N whose parabola fits u16
odd_fixed = all(step(parab(n), r_ties_up) == parab(n) for n in range(3, 512, 2))
largest = max(n for n in range(2, 600) if max(parab(n)) <= 65535)
print(f"INFO odd N 3..511 also fixed under ties-up: {odd_fixed}; largest N with peak <= 65535: {largest} (peak {max(parab(largest))})")
# u32 bound of the kernel numerator on these grids
print(f"INFO max kernel numerator+bias on N=510 parabola: {max(stencil_sum(parab(510), j) + 2 for j in range(1, 510))}")

# ---------- C3 ----------
def tight(n):
    h = n // 2
    base = parab(n)
    if step(base, r_ties_up) != base:
        return h, None  # integer trajectory not fixed: claim premise fails
    e = [F(x) for x in base]
    res = []
    for k in range(1, h + 2):
        e = step(e, None)
        err_mid = base[h] - e[h]
        err_max = max(abs(base[j] - e[j]) for j in range(n + 1))
        res.append((k, err_mid, err_max))
    return h, res


all_ok = True
for n in list(range(4, 129, 2)) + [510]:
    h, res = tight(n)
    if res is None:
        all_ok = False
        continue
    ok_lin = all(em == F(k, 2) and mx == F(k, 2) for k, em, mx in res[:h])
    k, em, mx = res[h]
    want = F(h + 1, 2) - (F(1, 4) ** h if claims["corner"] else 0)
    ok_corner = em == want
    if n in (4, 8, 16, 32, 64, 510) or not (ok_lin and ok_corner):
        print(f"INFO N={n}: k<=h errors k/2 (mid=max): {ok_lin}; k=h+1 mid error = (h+1)/2 - {F(h + 1, 2) - em}  max-node deficit (h+1)/2-max = {F(h + 1, 2) - mx if n < 100 else ('4^-h' if F(h + 1, 2) - mx == F(1, 4) ** h else F(h + 1, 2) - mx)}")
    all_ok &= ok_lin and ok_corner
check("C3 midpoint error k/2 for k<=h and (h+1)/2-4^-h at k=h+1 (even N 4..128 and 510)", all_ok)
h, res = tight(64)
check("C3 N=64 error 16 at step 32", res is not None and res[31][1] == 16)
h, res = tight(510)
check("C3 N=510 error 127.5 at step 255", res is not None and res[254][1] == F(255, 2))
# bound m/2 itself: exact map is a max-norm contraction (weights 1/4,1/2,1/4 >= 0)
check("C3 stencil weights nonnegative (contraction)", all(w >= 0 for w in (F(1, 4), F(1, 2), F(1, 4))))

# ---------- C4 ----------
def run(n, rule, cap=10000):
    u = parab(n)
    sums = [tot(u)]
    maxloc = F(0)
    first_fixed = None
    states = [u]
    for k in range(cap):
        ex = step(u, None)
        v = step(u, rule)
        maxloc = max([maxloc] + [abs(v[j] - ex[j]) for j in range(1, n)])
        if v == u:
            first_fixed = k
            break
        u = v
        states.append(u)
        sums.append(tot(u))
    return first_fixed, tot(u), maxloc, u, sums


p8 = parab(8)
check("C4 N=8 initial sum 84 peak 16", tot(p8) == 84 and max(p8) == 16)
rows = {"ties-up": run(8, r_ties_up), "floor": run(8, r_floor), "half-even": run(8, r_half_even)}
for name, (ff, fs, ml, fin, sums) in rows.items():
    print(f"INFO N=8 {name}: first fixed step {ff}, final sum {fs}, max local error {ml}, final {fin}, first sums {sums[:3]}")
check("C4 ties-up (0, 84, 1/2)", rows["ties-up"][:3] == (0, 84, F(1, 2)))
check("C4 floor (22, 0, 3/4)", rows["floor"][:3] == (claims["floor_first_fixed"], 0, F(3, 4)))
check("C4 half-even (7, 68, 1/2)", rows["half-even"][:3] == (7, 68, F(1, 2)))
check("C4 half-even first step sum 80", rows["half-even"][4][1] == 80)
check("C4 half-even fixed profile", rows["half-even"][3] == [0, 6, 10, 12, 12, 12, 10, 6, 0])
check("C4 floor exceeds half tick", rows["floor"][2] > F(1, 2))

# ---------- C5 ----------
odd = range(3, 512, 2)
check("C5 odd N: all parabola entries even", all(x % 2 == 0 for n in odd for x in parab(n)))
check("C5 odd N 3..511: half-even leaves parabola fixed", all(step(parab(n), r_half_even) == parab(n) for n in odd))
check("C5 N=5 profile", parab(5) == [0, 4, 6, 6, 4, 0])


# ---------- C6: kernel source and its u32 headroom statement ----------
if "--kernel" in sys.argv:
    src = open(sys.argv[sys.argv.index("--kernel") + 1], encoding="utf-8").read()
    want = ["let r_num: u32 = (alpha as u32) * (dt as u32);",
            "let r_den: u32 = (dx as u32) * (dx as u32);",
            "let w_center: u32 = r_den - 2u32 * r_num;",
            "r_num * (u_left as u32) + w_center * (u_center as u32) + r_num * (u_right as u32);",
            "let rounded: u32 = (num + r_den / 2u32) / r_den;"]
    check("C6 kernel source has the stencil lines used here", all(w in src for w in want))
    # alpha=dt=1, dx=2 -> r_num=1, r_den=4, w_center=2, bias 2
    check("C6 alpha=dt=1, dx=2 gives (s+2)//4", (1 * 1, 2 * 2, 4 - 2, 4 // 2) == (1, 4, 2, 2))
    # worst case of num + bias over u8^3 x u16^3 inside CFL (2 r_num <= r_den): linear in u, so u=65535
    worst = max(rn * 2 * 65535 + (dx * dx - 2 * rn) * 65535 + dx * dx // 2
                for dx in range(1, 256) for rn in {a * d for a in range(256) for d in range(256) if 2 * a * d <= dx * dx}
                if True) if MUTANT != "claims" else 0
    check("C6 kernel comment: max numerator + bias = 4,261,445,887 < 2^32", worst == 4261445887 < 2 ** 32, str(worst))

print("SUMMARY:", "ALL PASS" if not FAIL else f"{len(FAIL)} FAIL: " + "; ".join(FAIL))
sys.exit(1 if FAIL else 0)
