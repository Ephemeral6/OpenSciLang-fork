"""Independent check: wet-disc volume of the Thacker radially symmetric bowl,
Fluids 2020, 5(3), 149, eqs. (22), (25)-(27), Section 3.2 parameters.

d(r)   = d0 (1 - r^2/a^2)                                   (22)
eta    = d0 [ s/D - 1 - (r^2/a^2) ((1-A^2)/D^2 - 1) ],      (25)
         s = sqrt(1-A^2), D = 1 - A cos(w t)
A      = (a^4 - r0^4)/(a^4 + r0^4)                          (26)
w      = sqrt(8 g d0)/a                                     (27)
Total depth H = d + eta; wet where H > 0.  V(t) = int_wet 2 pi r H dr.
"""
import mpmath as mp

mp.mp.dps = 30
g, d0, r0, a = mp.mpf("9.81"), mp.mpf(1), mp.mpf(2000), mp.mpf(2500)
A = (a**4 - r0**4) / (a**4 + r0**4)
w_nom = mp.sqrt(8 * g * d0) / a
w_rnd = mp.mpf("0.0035")
print("A =", mp.nstr(A, 15))
print("omega nominal =", mp.nstr(w_nom, 12), "1/s ; T =", mp.nstr(2 * mp.pi / w_nom, 10), "s")
print("omega rounded =", w_rnd, "1/s ; T =", mp.nstr(2 * mp.pi / w_rnd, 10), "s")


def H(r, t, w):
    D = 1 - A * mp.cos(w * t)
    s = mp.sqrt(1 - A**2)
    d = d0 * (1 - r**2 / a**2)
    eta = d0 * (s / D - 1 - (r**2 / a**2) * ((1 - A**2) / D**2 - 1))
    return d + eta


def shoreline(t, w):
    D = 1 - A * mp.cos(w * t)
    return a * mp.sqrt(D / mp.sqrt(1 - A**2))


def V_over_pi(t, w, rmax=None):
    R = shoreline(t, w) if rmax is None else rmax
    return mp.quad(lambda r: 2 * r * H(r, t, w), [0, R])


ref = d0 * a**2 / 2
print("analytic d0 a^2/2 =", mp.nstr(ref, 15), "m^3")
for label, w in (("nominal", w_nom), ("rounded", w_rnd)):
    T = 2 * mp.pi / w
    for k in range(9):
        t = T * k / 8
        v = V_over_pi(t, w)
        print(f"{label} t={k}/8 T  R={mp.nstr(shoreline(t, w), 10)} m  "
              f"H(R)={mp.nstr(H(shoreline(t, w), t, w), 3)}  V/pi={mp.nstr(v, 15)}  "
              f"rel.err={mp.nstr((v - ref) / ref, 3)}")
    # check also an off-grid time and that H at the centre varies (non-trivial motion)
    t = mp.mpf("123.456")
    print(f"{label} t=123.456 s V/pi={mp.nstr(V_over_pi(t, w), 15)} H(0)={mp.nstr(H(0, t, w), 10)}")

# Negative controls: fixed integration radius a (ignores moving shoreline / includes dry H<0)
print("control: integrate H over fixed r<a instead of wet disc")
for k in (0, 2, 4):
    t = 2 * mp.pi / w_nom * k / 8
    print(f"  t={k}/8 T V/pi={mp.nstr(V_over_pi(t, w_nom, rmax=a), 12)}")
# Negative control: wrong amplitude r0 changes nothing in V (A drops out), but wrong d0 or a does
print("control: a=2400 m ->", mp.nstr(mp.mpf(1) * 2400**2 / 2, 10), "; d0=1.1 ->", mp.nstr(mp.mpf("1.1") * a**2 / 2, 10))

# Secondary items (added after the blind pass, to compare with the record's evidence list)
T = 2 * mp.pi / w_nom
for k in (0, 4):
    t = T * k / 8
    print(f"t={k}/8 T centre depth H(0)={mp.nstr(H(0, t, w_nom), 15)}  R^2={mp.nstr(shoreline(t, w_nom)**2, 15)}")
v_frozen = V_over_pi(T / 2, w_nom, rmax=r0)
print("frozen initial wet disc (r<r0) at T/2: V/pi =", mp.nstr(v_frozen, 15), " ratio =", mp.nstr(v_frozen / ref, 15))
# composite midpoint rule, n = 4096 radial cells, at an arbitrary phase
t = mp.mpf("400")
R = shoreline(t, w_nom)
n = 4096
h = R / n
mid = sum(2 * (h * (i + mp.mpf("0.5"))) * H(h * (i + mp.mpf("0.5")), t, w_nom) for i in range(n)) * h
print("midpoint n=4096 bias =", mp.nstr(mid - ref, 12), " (V/pi)/(2n^2) =", mp.nstr(ref / (2 * n * n), 12))
print("omega^2 nominal =", mp.nstr(w_nom**2, 15), " 981/78125000 =", mp.nstr(mp.mpf(981) / 78125000, 15))

import sympy as sp
c, q, a_, r0_ = sp.symbols("c q a r0", positive=True)
A_ = (1 - q**4) / (1 + q**4)
S_ = (1 - A_ * c) / sp.sqrt(1 - A_**2)
R2 = sp.simplify((a_**2 * S_).subs(q, r0_ / a_))
print("R^2 - [(1+c) r0^2 + (1-c) a^4/r0^2]/2 =", sp.simplify(R2 - ((1 + c) * r0_**2 + (1 - c) * a_**4 / r0_**2) / 2))
print("example a=2,r0=4: R^2 at c=1,0,-1 =", [R2.subs({a_: 2, r0_: 4, c: cv}) for cv in (1, 0, -1)])
u, v, P, D = sp.symbols("u v P D", positive=True)
N = u**2 * v**2 * D
Z = v**4 * (D - P) + u**4 * P
print("N/Z - 1/S with q=u/v, c=2P/D-1:",
      sp.simplify(N / Z - 1 / S_.subs({q: u / v, c: 2 * P / D - 1})))
maxZ = 256**4 * 256
print("max N =", 256**2 * 256**2 * 256, " max Z =", maxZ, " 2^40 =", 2**40)
print("max a^2 Z =", 4095**2 * maxZ, " < 2^64:", 4095**2 * maxZ < 2**64)
print("max cross product d0 N a^2 Z bits =", (256 * 2**40 * 4095**2 * 2**40).bit_length())
