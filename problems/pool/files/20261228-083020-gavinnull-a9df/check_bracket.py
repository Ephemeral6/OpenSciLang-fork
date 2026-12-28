"""Independent check of the integer mK bracket for Tc = 1.13*Theta_D*exp(-n), n = 1/(N V*).
Reference value computed with mpmath at 60 digits; bracket formulas re-implemented from the
record's stated definitions (not its script). Domain: Theta_D = 1..65535 K, n = 4..10."""
import mpmath as mp
mp.mp.dps = 60

def lo(t, n):
    return (1130 * t * 1000**n) // 2719**n

def hi(t, n):
    d = 2718**n
    return -((-1130 * t * 1000**n) // d)  # exact ceiling

print("2.718 < e < 2.719:", mp.mpf(2718) / 1000 < mp.e < mp.mpf(2719) / 1000)
g = 2 * mp.exp(mp.euler) / mp.pi
print("2e^gamma/pi =", mp.nstr(g, 16), " rel diff vs 1.13 =", mp.nstr((g - 1.13) / 1.13, 10))

viol = 0
maxw = {}
mono_viol = 0
p4_viol = 0
total = 0
for n in range(4, 11):
    en = mp.exp(-n)
    w = 0
    for t in range(1, 65536):
        T = 1130 * t * en  # mK
        a, b = lo(t, n), hi(t, n)
        total += 1
        if not (a <= T <= b):
            viol += 1
        if b * 100 > 113 * t * 1000:
            p4_viol += 1
        if n < 10 and lo(t, n + 1) > a:
            mono_viol += 1
        w = max(w, b - a)
    maxw[n] = w
print("cases:", total, "containment violations:", viol, "P4 violations:", p4_viol,
      "monotone violations:", mono_viol)
print("max bracket width (mK) per n:", maxw)

for t, n in [(400, 4), (400, 5), (250, 6), (1, 10), (65535, 10)]:
    T = 1130 * t * mp.exp(-n)
    print(f"Theta={t} K n={n}: Tc={mp.nstr(T, 10)} mK bracket=[{lo(t, n)},{hi(t, n)}] width={hi(t, n) - lo(t, n)}")

mx = 1130 * 65535 * 1000**10 + (2718**10 - 1)
print("max ceil numerator:", mx, "bits:", mx.bit_length(), "< 2^128:", mx < 2**128,
      " 2719^10 bits:", (2719**10).bit_length())

# two-band constant coupling: largest eigenvalue of [[V1,V12],[V12,V2]] with V1=V2=0.01
for V12 in ["0.23", "0.43", "0.63", "0.83", "1.03", "0.5"]:
    M = mp.matrix([[mp.mpf("0.01"), mp.mpf(V12)], [mp.mpf(V12), mp.mpf("0.01")]])
    ev = max(mp.re(x) for x in mp.eig(M)[0])
    print("V12 =", V12, "lambda_max =", mp.nstr(ev, 8))
