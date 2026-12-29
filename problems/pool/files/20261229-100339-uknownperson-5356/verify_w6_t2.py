"""Independent single-threaded stdlib verifier for Ferrari et al. (2018),
HESS 22, 5299-5316 (legacy-c00dd67f6249).
"""
from fractions import Fraction as F
import math


def main():
    qref = lambda t: 100.0 + 3e7 * (t ** 5) * math.exp(-t / 10000.0) / (1e24 * 120.0)
    qs = [qref(i * 7200.0) for i in range(21)]
    mu = sum(qs) / 21.0
    ss = sum((q - mu) ** 2 for q in qs)
    vp = ss / 21.0
    print(f"Parma Np=21: mean={mu:.4f} Var_pop={vp:.4f} sigma={math.sqrt(vp):.4f} cont_peak={qref(50000):.3f}")
    for nm, eh, rm in (("NoRand", 99.99, 0.49), ("Rand", 99.88, 6.65)):
        elo = (1.0 - (rm + 0.005) ** 2 / vp) * 100.0
        enm = (1.0 - rm ** 2 / vp) * 100.0
        ehi = (1.0 - (rm - 0.005) ** 2 / vp) * 100.0
        print(f"  {nm}: Eh={enm:.5f} [{elo:.5f},{ehi:.5f}] vs {eh}")
    for nm, arr, d in (
        ("drop0", qs[1:], 20),
        ("drop40", qs[:-1], 20),
        ("dropBoth", qs[1:-1], 19),
        ("1h", [qref(i * 3600.0) for i in range(41)], 41),
        ("0.5h", [qref(i * 1800.0) for i in range(81)], 81),
    ):
        m = sum(arr) / len(arr)
        s = sum((x - m) ** 2 for x in arr)
        print(f"  neg {nm}: Eh_hi={(1.0 - d * 6.645 ** 2 / s) * 100.0:.4f}")
    print(f"  Np-1=20: [{(1 - 20 * 6.655 ** 2 / ss) * 100:.4f}, {(1 - 20 * 6.645 ** 2 / ss) * 100:.4f}]")
    print(f"Uniform var: cont={float(F(1,1200)):.6e}, disc_1cm={float(F(120,12)*F(1,10000)):.6e}")

    Nt = (37 + 1) * 4 * 4 + 1
    tb, tp1 = F(962, 100), F(1938, 100)
    rate = tb / 72
    jobs_re = [tp1] + [F((37 - (i - 1)) * 2, 1) * rate for i in range(2, 38)]
    def makespan(jobs, ng):
        loads = [F(0)] * ng
        for j in jobs:
            loads[min(range(ng), key=lambda k: loads[k])] += j
        return max(loads)
    ser_no = (17 * tb + 16 * (tp1 + 36 * tb)) / 60
    ser_re = (17 * tb + 16 * sum(jobs_re)) / 60
    g37 = (17 * tb + 16 * tp1) / 60
    g10_re = (17 * tb + 16 * makespan(jobs_re, 10)) / 60
    g10_no = (17 * tb + 16 * makespan([tp1] + [tb] * 36, 10)) / 60
    print(f"Secchia: Nt={Nt} T*/T={(37+2)/(2*37):.4f} spinup={(172+1332)/(172+2592):.4f}")
    print(f"  serial_no={float(ser_no):.2f}h serial_re={float(ser_re):.2f}h")
    print(f"  37gpu={float(g37):.2f}h 10gpu_re={float(g10_re):.2f}h 10gpu_no={float(g10_no):.2f}h sleep15={Nt*15/3600:.2f}h")
    print(f"  16.57/780={16.57/780*100:.2f}%")


if __name__ == "__main__":
    main()
