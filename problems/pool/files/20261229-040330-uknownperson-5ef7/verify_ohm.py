"""Independent pure-stdlib verification for legacy-81d8e41be91a (Ohm 1827/1841 audit).

Verifies:
1. Quantitative counterexamples for errata E1-E6 (sections 16, 17, 23, 25, 29).
2. Gauss-law bulk-charge refutation & exact-rational floating-potential comparison
   (2-segment thin wire + thick bar loop, w2/w1 = 100) + exact gauge invariance.
3. Multi-element O-term closure, internal-resistance saturation, sec. 26 battery
   matching, sec. 26 discrete-integer counterexample (L < Lambda < 2L), sec. 27
   multiplier gain/weakening, and sec. 28 parallel branching.
"""
from fractions import Fraction as F
import math


def check(cond, msg):
    if not cond:
        raise ValueError(msg)


def main():
    print('=== 1. ERRATA COUNTEREXAMPLES (E1-E6) ===')
    # E1: sec. 29 (DE p. 198 / EN p. 487) cosh(1)
    ratio_leak = math.cosh(1.0)
    print(f'[E1 sec.29] beta*l=1: S(l)/S(0)=cosh(1)={ratio_leak:.6f} != 1')

    # E2: sec. 16 c' (DE p. 141 / EN p. 460): spurious prime l' in numerator
    l1, l2, k1, w1, k2, w2 = F(1), F(3), F(1), F(1), F(1), F(1)
    a, ap, c = F(0), F(4), F(0)
    den = k2 * w2 * l1 + k1 * w1 * l2
    f1, f2 = (a + ap) * k2 * w2 / den, (a + ap) * k1 * w1 / den
    cp_exact = c - ap + (a + ap) * (k2 * w2 * l1 - k1 * w1 * l1) / den
    cp_1841 = c - ap + (a + ap) * (k2 * w2 * l1 - k1 * w1 * l2) / den
    j_exact = (f1 * l1 + c) - (f2 * l1 + cp_exact)
    j_1841 = (f1 * l1 + c) - (f2 * l1 + cp_1841)
    check(cp_exact == F(-4) and cp_1841 == F(-6) and j_exact == ap and j_1841 == F(6), 'E2')
    print(f'[E2 sec.16 c\'] exact={cp_exact} (jump={j_exact}==a\'={ap}) | 1841={cp_1841} (jump={j_1841}, +50%)')

    # E3: sec. 16 u' (DE p. 142 / EN p. 461): dropped parens + a'->a
    l1b, l2b, k1b, w1b, k2b, w2b = F(1), F(1), F(1), F(1), F(1), F(10)
    ab, apb, cb, x = F(1), F(3), F(0), F(1)
    db = k2b * w2b * l1b + k1b * w1b * l2b
    u_l = (ab + apb) * k2b * w2b * x / db + cb
    up_exact = (ab + apb) * (k1b * w1b * x - k1b * w1b * l1b + k2b * w2b * l1b) / db - apb + cb
    up_1841 = ((ab + apb) * k1b * w1b * x - k1b * w1b * l1b + k2b * w2b * l1b) / db - ab + cb
    check(up_exact == F(7, 11) and up_1841 == F(2, 11) and u_l - up_exact == apb, 'E3')
    print(f'[E3 sec.16 u\'] u(1)={u_l}, exact={up_exact} (jump={u_l-up_exact}==a\'={apb}) | 1841={up_1841} (err={up_1841-up_exact})')

    # E4: sec. 17 c'' (DE p. 146 / EN p. 463): dropped prime l'->l & dropped =k''
    ls = (F(1), F(5), F(1))
    kws = (F(1), F(1), F(1))
    S3 = F(7) / sum(l / kw for l, kw in zip(ls, kws))
    cpp_ex = S3 * (ls[1] / kws[1] - (ls[0] + ls[1]) / kws[2] + ls[0] / kws[0])
    cpp_41 = S3 * (ls[0] / kws[1] - (ls[0] + ls[1]) / kws[2] + ls[0] / kws[0])
    check(cpp_ex == F(0) and cpp_41 == F(-4), 'E4a')
    u_true = F(1) / (F(1) + F(1) + F(1, 5))
    u_bad = F(1, 3)
    check(u_true == F(5, 11) and u_true != u_bad, 'E4b')
    print(f'[E4 sec.17 c\'\'] exact={cpp_ex} | 1841={cpp_41} (err={cpp_41-cpp_ex}); k=k\'(k\'\'=5): {u_true} != {u_bad}')

    # E5: sec. 25 (DE p. 184 & EN p. 480): Delta u = (A/L) Delta O - Delta O
    S25, dy25, dO25 = F(3), F(2), F(0)
    du_ex, du_pr = S25 * dy25 - dO25, S25 * dO25 - dO25
    check(du_ex == F(6) and du_pr == F(0), 'E5')
    print(f'[E5 sec.25] passive (dO=0,dy=2,S=3): exact du={du_ex} | printed du={du_pr}')

    # E6: sec. 23 (DE p. 174 & EN p. 476): missing diffusivity k' in cosine exponent
    kp, beta, lh = 5.0, 0.2, 1.0
    wn = math.pi / (2.0 * lh)
    rate_ex = kp * (wn ** 2 + beta ** 2)
    rate_pr = kp * (beta ** 2) + wn ** 2
    res_ex = (-rate_ex) - kp * (-(wn ** 2) - beta ** 2)
    res_pr = (-rate_pr) - kp * (-(wn ** 2) - beta ** 2)
    check(abs(res_ex) < 1e-12 and abs(res_pr - (kp - 1.0) * wn ** 2) < 1e-12, 'E6')
    print(f'[E6 sec.23] k\'={kp}, l={lh}: exact_res={res_ex:.2e} | printed_res={res_pr:.6f}')

    print('\n=== 2. FLOATING-POTENTIAL REFUTATION (w2/w1 = 100, A=101, L=101/100, S=100) ===')
    A, lam1, lam2 = F(101), F(1), F(1, 100)
    L = lam1 + lam2
    S = A / L
    u1_bar, u2_bar = F(50), F(201, 2)
    check(S == F(100), 'S=100')

    def c_of(w1, w2):
        return -(w1 * u1_bar + w2 * u2_bar) / (w1 + w2)

    models = [
        ('Ohm 1827 vol (1:100)', c_of(F(1), F(100))),
        ('Ohm p.245 (1:400)', c_of(F(1), F(400))),
        ('Surface/perim (1:10)', c_of(F(1), F(10))),
        ('Coaxial cap (1:2)', c_of(F(1), F(2))),
        ('Equal cap/len (1:1)', c_of(F(1), F(1))),
        ('Grounded u(0)=0', F(0)),
    ]
    c_ohm = models[0][1]
    for name, cv in models:
        du1 = (S * lam1 + cv) - cv
        du2 = (S * (lam1 + lam2) + cv) - (S * lam1 + cv)
        jump = (S * L + cv) - cv
        check(du1 == F(100) and du2 == F(1) and jump == A and du1 + du2 - A == F(0), f'gauge {name}')
        diff = cv - c_ohm
        pct = 100.0 * float(diff / A)
        y0 = float(-cv / S)
        print(f'  {name:24s}: c={str(cv):>12s} ({float(cv):9.4f}) | c-c_Ohm={str(diff):>10s} ({pct:+6.2f}% of A) | y0={y0:.4f}')
    # Free-space thin cylinder: l=1m, r1=0.5mm, r2=5mm
    ratio_fs = math.log(2.0 / 0.0005) / math.log(2.0 / 0.005)
    c_fs = -(1.0 * 50.0 + ratio_fs * 100.5) / (1.0 + ratio_fs)
    print(f'  {"Free-space cyl":24s}: ratio={ratio_fs:.4f} | c={c_fs:9.4f} | c-c_Ohm={c_fs-float(c_ohm):+8.4f} ({100*(c_fs-float(c_ohm))/101:+6.2f}% of A) | y0={-c_fs/100:.4f}')
    # Sec. 21 charge-sharing doubling radius 0.5mm->1.0mm (l=1m)
    r_fs_dbl = math.log(2.0 / 0.0005) / math.log(2.0 / 0.001)
    print(f'  [sec.21 double r] vol={4/5:.4f} | surf={2/3:.4f} | free-space={r_fs_dbl/(1+r_fs_dbl):.4f} (cap ratio {r_fs_dbl:.4f})')

    print('\n=== 3. SECTIONS 24-28 & SEC. 26 DISCRETE COUNTEREXAMPLE ===')
    # Multi-element 4-segment loop
    lams = [F(1), F(2), F(3), F(6)]
    as_ = [F(12), F(-3), F(5), F(-2)]
    Sm = sum(as_) / sum(lams)
    check(Sm == F(1), '4-seg S')
    print(f'[4-seg loop] L={sum(lams)}, A={sum(as_)}, S={Sm}, drops={[int(Sm*x) for x in lams]}')
    # Sec. 25 composite span y in [0,6] crossing a1=-3, a2=+5: dO = +2, du = 6 - 2 = 4
    check((F(4) + F(2)) / F(6) == Sm, 'sec25 composite')

    # Saturation A=12, l0=1
    print('[sec.24 saturation A=12,l0=1]:',
          [(str(lm), str(F(12)/(1+lm)), str(F(12)/lm), float((1+lm)/lm)) for lm in [F(10), F(1), F(1,10), F(1,100)]])

    # Sec. 26 series vs parallel (n=4, A=12, l0=1)
    for lm in [F(1, 4), F(1), F(4)]:
        s_ser = F(4 * 12) / (4 + lm)
        s_par = F(4 * 12) / (1 + 4 * lm)
        print(f'[sec.26 ser/par lam={str(lm):>3s}] S_ser={str(s_ser):>7s} S_par={str(s_par):>7s} ratio={str(s_ser/s_par)}')

    # Sec. 26 discrete counterexample: A=1, L=1, Lam=3/2 (L < Lam < 2L)
    A26, L26, Lam26 = F(1), F(1), F(3, 2)
    vals = [(x, x * A26 / (x * x * L26 + Lam26)) for x in (1, 2, 3)]
    check(vals[0][1] == F(2, 5) and vals[1][1] == F(4, 11) and vals[2][1] == F(2, 7), 'sec26 discrete')
    check(vals[0][1] > vals[1][1] > vals[2][1], 'sec26 order')
    print(f'[sec.26 discrete Lam=3/2] S(1)={vals[0][1]} ({float(vals[0][1]):.4f}) > S(2)={vals[1][1]} ({float(vals[1][1]):.4f}) > S(3)={vals[2][1]} ({float(vals[2][1]):.4f})')
    check(F(1) / (F(1) + F(2)) == F(2) / (F(4) + F(2)), 'sec26 tie Lam=2L')
    print(f'[sec.26 tie Lam=2L] S(1)=S(2)={F(1,3)}')

    # Sec. 27 multiplier (n=10, lam=1)
    g_lo = F(10) * F(1, 2) / (F(1, 2) + 10)
    g_hi = F(10) * F(10) / (F(10) + 10)
    check(g_lo == F(10, 21) and g_hi == F(5), 'sec27')
    print(f'[sec.27 multiplier n=10,lam=1] L=1/2 -> {g_lo} ({float(g_lo):.4f}x) | L=10 -> {g_hi}x')

    # Sec. 28 parallel branching (A=12, L=2, lam=[3,6,12])
    br = [F(3), F(6), F(12)]
    inv_lam = sum(F(1) / b for b in br)
    Lam28 = F(1) / inv_lam
    S28 = F(12) / (F(2) + Lam28)
    Sk = [S28 * Lam28 / b for b in br]
    check(Lam28 == F(12, 7) and S28 == F(42, 13) and Sk == [F(24, 13), F(12, 13), F(6, 13)], 'sec28')
    check(sum(Sk) == S28 and len({sk * b for sk, b in zip(Sk, br)}) == 1, 'sec28 KCL/KVL')
    print(f'[sec.28 branch] Lam={Lam28}, S={S28}, Sk={[str(x) for x in Sk]}, Vterm={Sk[0]*br[0]} ({float(Sk[0]*br[0]):.4f}) vs single={F(36,5)} (7.2000)')


if __name__ == '__main__':
    main()
