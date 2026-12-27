# Independent re-computation for Ferrari et al. (2018), HESS 22, 5299-5316,
# doi:10.5194/hess-22-5299-2018. Standard library only. Run: python -B check_ferrari2018.py
# Written from the paper's equations; the original record's script was not run.
import math
from fractions import Fraction

FAIL = []


def check(cond, msg):
    print(("PASS " if cond else "FAIL ") + msg)
    if not cond:
        FAIL.append(msg)


# ---------------- A. Table 2: Eh vs RMSE ----------------
def qref(A=100.0, B=3e7, b=6, k=1e4, dt_h=2.0, dur_h=40.0):
    n = int(round(dur_h / dt_h)) + 1
    out = []
    for i in range(n):
        t = i * dt_h * 3600.0
        f = t ** (b - 1) * math.exp(-t / k) / (k ** b * math.gamma(b)) if t > 0 else 0.0
        out.append(A + B * f)
    return out


def ss_tot(q):
    m = sum(q) / len(q)
    return sum((x - m) ** 2 for x in q)


def eh_from_rmse(rmse, q, denom_n=None):
    # Eq. 19: SSE = Np * RMSE^2 ; Eq. 18: Eh = (1 - SSE/SStot)*100
    n = len(q) if denom_n is None else denom_n
    return (1.0 - n * rmse ** 2 / ss_tot(q)) * 100.0


def eh_interval(rmse_print, q, denom_n=None):
    lo, hi = rmse_print - 0.005, rmse_print + 0.005
    return eh_from_rmse(hi, q, denom_n), eh_from_rmse(lo, q, denom_n)


def compatible(eh_print, rmse_print, q, denom_n=None):
    a, b = eh_interval(rmse_print, q, denom_n)
    return not (b < eh_print - 0.005 or a > eh_print + 0.005)


q = qref()
print("Np =", len(q))
print("Q(0)=%.3f Q(14h)=%.3f Q(40h)=%.3f max=%.3f" % (q[0], q[7], q[20], max(q)))
print("mean=%.4f SStot=%.4f Var_pop=%.4f" % (sum(q) / len(q), ss_tot(q), ss_tot(q) / len(q)))
tpk = 5 * 1e4 / 3600
print("continuous peak t=(b-1)k=%.4f h" % tpk)

# Positive control: explicit Q_est, Eq.18/19 directly vs identity
import random
rng = random.Random(1)
qe = [x + rng.uniform(-8, 8) for x in q]
sse = sum((a - b) ** 2 for a, b in zip(q, qe))
rmse_d = math.sqrt(sse / len(q))
eh_d = (1 - sse / ss_tot(q)) * 100
check(abs(eh_d - eh_from_rmse(rmse_d, q)) < 1e-9, "positive control: Eq.18 direct == identity (|diff|=%.2e)" % abs(eh_d - eh_from_rmse(rmse_d, q)))

rows = [("No random errors", 99.99, 0.49), ("Random errors", 99.88, 6.65)]
for name, eh, rm in rows:
    a, b = eh_interval(rm, q)
    print("%s: RMSE %.2f -> Eh in [%.5f, %.5f], printed %.2f, compatible=%s" % (name, rm, a, b, eh, compatible(eh, rm, q)))
    # RMSE range required by printed Eh
    st = ss_tot(q) / len(q)
    r_lo = math.sqrt((1 - (eh + 0.005) / 100) * st)
    r_hi = math.sqrt((1 - (eh - 0.005) / 100) * st)
    print("   printed Eh requires RMSE in [%.3f, %.3f]" % (r_lo, r_hi))
check(not compatible(99.99, 0.49, q), "row 1 incompatible under half-unit rounding (would print 100.00)")
check(not compatible(99.88, 6.65, q), "row 2 incompatible under half-unit rounding")
check(math.floor(eh_interval(0.49, q)[0] * 100) / 100 == 99.99, "row 1 compatible under truncation to 2 decimals")
check(math.floor(eh_interval(6.65, q)[1] * 100) / 100 == 99.87, "row 2 truncation gives 99.87, still not 99.88")
a20, b20 = eh_interval(6.65, q, denom_n=20)
print("row 2 with SSE/(Np-1): Eh in [%.5f, %.5f]" % (a20, b20))
check(compatible(99.88, 6.65, q, denom_n=20), "row 2 becomes compatible if RMSE used Np-1=20")
a20b, b20b = eh_interval(0.49, q, denom_n=20)
print("row 1 with SSE/(Np-1): Eh in [%.5f, %.5f]" % (a20b, b20b))

# Alternative discretisations (none should make row 2 compatible)
alts = {
    "drop t=0": q[1:], "drop t=40h": q[:-1], "drop both": q[1:-1],
    "dt=1h": qref(dt_h=1.0), "dt=0.5h": qref(dt_h=0.5),
}
for k_, qq in alts.items():
    a, b = eh_interval(6.65, qq)
    print("  alt %-10s N=%2d Eh(6.65) in [%.5f, %.5f]" % (k_, len(qq), a, b))
    check(not compatible(99.88, 6.65, qq), "alt %s: row 2 still incompatible" % k_)
# sample variance (Np-1) in SStot is irrelevant since Eq.18 uses sums; also try a population with Np in RMSE but
# Var with Np-1 is identical to denom 20/21 ratio -> covered above.

# Negative controls (error injection)
check(compatible(99.88, 6.40, q), "neg control: injected RMSE=6.40 judged compatible with 99.88 (checker not one-sided)")
qb5 = qref(b=5)
check(abs(ss_tot(qb5) - ss_tot(q)) / ss_tot(q) > 0.01, "neg control: b=5 changes SStot by >1%% (%.4f vs %.4f)" % (ss_tot(qb5), ss_tot(q)))
qk = qref(k=1.1e4)
print("  k=11000: Eh(6.65) in [%.5f, %.5f]" % eh_interval(6.65, qk))
# what Var_pop would be needed for row 2 to be compatible
need = 6.645 ** 2 / (1 - 99.875 / 100)
print("  row 2 compatible would need Var_pop >= %.1f (actual %.1f)" % (need, ss_tot(q) / len(q)))

# ---------------- B. Eqs. 15-17, Table 5 ----------------
Np, No, Ni = 37, 4, 4
check((Np + 1) * No * Ni + 1 == 609, "Eq.15: (37+1)*4*4+1 = 609")
ok = True
for n in range(2, 201):
    T = Fraction(n * (n - 1))
    Ts = Fraction(n - 1) + sum(Fraction(n - (i - 1)) for i in range(2, n + 1))
    if Ts / T != Fraction(n + 2, 2 * n):
        ok = False
check(ok, "Eqs.16-17: T*/T == (Np+2)/(2Np) for Np=2..200 (exact)")
print("T*/T at Np=37:", Fraction(39, 74), float(Fraction(39, 74)))
for n in (2, 3, 4, 10, 100):
    print("  Fig.5 check Np=%d T*/T=%.4f" % (n, (n + 2) / (2 * n)))

full, p1 = 9.62, 19.38  # min, Table 5
n_base = No * Ni + 1  # 17 base runs
n_jac = No * Ni       # 16 Jacobians
dt = 2.0
dur = lambda i: (Np - (i - 1)) * dt  # physical hours of run i>=2 with restart
restart_jobs = [p1] + [full * dur(i) / 72.0 for i in range(2, Np + 1)]
norestart_jobs = [p1] + [full] * (Np - 1)


def makespan(jobs, g):
    free = [0.0] * g
    for d in jobs:  # submission order i=1..Np, each to earliest-free GPU
        j = free.index(min(free))
        free[j] += d
    return max(free)


def total(jobs, g):
    return n_base * full + n_jac * makespan(jobs, g)

for lab, jobs in (("no restart", norestart_jobs), ("restart", restart_jobs)):
    for g in (1, 10, 37):
        t = total(jobs, g)
        print("  %-10s GPUs=%2d total=%.2f min = %.2f h = %.2f d" % (lab, g, t, t / 60, t / 1440))
s1 = total(norestart_jobs, 1) / 60
check(abs(s1 - 100.25) < 0.02, "serial no-restart = %.2f h (record 100.25 h; paper 'about 4 days')" % s1)
s2 = total(restart_jobs, 1) / 60
check(abs(s2 - 55.35) < 0.02, "serial restart = %.2f h (record 55.35 h)" % s2)
g37 = total(restart_jobs, 37) / 60
check(abs(g37 - 7.89) < 0.02, "37 GPUs = %.2f h (record 7.89 h; paper 'about 8 h')" % g37)
g10n = total(norestart_jobs, 10) / 60
check(abs(g10n - 12.99) < 0.02, "10 GPUs no restart = %.2f h (record 12.99 h; paper 'about 13 h')" % g10n)
g10r = total(restart_jobs, 10) / 60
check(abs(g10r - 8.00) < 0.02, "10 GPUs restart = %.2f h (record 8.00 h)" % g10r)
print("  ratios: serial-no-restart/13h=%.2f, serial-restart/13h=%.2f" % (s1 / 13, s2 / 13))
print("  per-Jacobian physical-time ratio incl. p1 spin-up: %.4f vs Eq.17 %.4f" % (
    (172 + sum(dur(i) for i in range(2, Np + 1))) / (172 + 72 * (Np - 1)), 39 / 74))
print("  sleep 15 in submission loop: 609*15 s = %.2f h" % (609 * 15 / 3600))

# ---------------- C. scalar text checks ----------------
check(abs(0.1 ** 2 / 12 - 8.333e-4) < 1e-7, "continuous U(-0.05,0.05) variance = %.4e m2, not 1e-3" % (0.1 ** 2 / 12))
print("  half-width needed for 1e-3: %.5f m; 11-level 1 cm discrete uniform var = %.4e" % (math.sqrt(12e-3) / 2, (11 ** 2 - 1) / 12 * 0.01 ** 2))
print("  Secchia 16.57/780 = %.4f" % (16.57 / 780))

print("\nSUMMARY:", "all checks passed" if not FAIL else "FAILED: %s" % FAIL)
