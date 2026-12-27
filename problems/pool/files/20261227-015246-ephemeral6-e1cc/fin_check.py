"""Independent recheck of Kang, Kim & Kim (2017) Energies 10, 1183, Eq. (13) vs Table 3.
Input: t3.json produced by extract_t3.py (75 rows: H, N, q, dT, dTe, R, Re, Nu, Nue)."""
import json, sys, math
from scipy.special import i0, i1
from scipy.optimize import brentq

rows = json.load(open(sys.argv[1]))
D, L, t = 0.06, 0.05, 0.001
g, beta, nu, alpha = 9.81, 0.0033, 1.6e-5, 2.23e-5
kf, ks = 0.026, 220.0

def corr(H, N, dT, use_pi=True, gfac=1.0):
    pi = math.pi if use_pi else 1.0
    Ra = gfac * g * beta * dT * H**3 / (nu * alpha)
    Ac = pi * (H + D/2)**2 - pi * (D/2)**2
    s = pi * (H + D) / N - t
    P = 0.801 * (Ra * Ac / (L*H))**0.213 / (1 + 0.146 * (s/H)**-1.33) * (L/H)**0.376
    return Ra, P

def report(tag, U_override=None, **kw):
    out_U, out_P, n_dom = [], [], 0
    for i, r in enumerate(rows, 1):
        H, N, q, dT, dTe, R, Re, U, Ue = r
        if U_override and i in U_override: U = U_override[i]
        Ra, P = corr(H, N, dT, **kw)
        if not (1000 <= Ra <= 125000): continue
        n_dom += 1
        if abs(P/U - 1) > 0.15: out_U.append(i)
        if abs(U/P - 1) > 0.15: out_P.append(i)
    print(f"{tag}: in-domain {n_dom}; |P/U-1|>15%: {out_U}; |U/P-1|>15%: {out_P}")
    return out_U, out_P

print("== main")
allrows = []
for i, r in enumerate(rows, 1):
    H, N, q, dT, dTe, R, Re, U, Ue = r
    Ra, P = corr(H, N, dT)
    allrows.append((i, H, N, dT, Ra, U, P, 100*(P/U-1)))
for a in allrows:
    if a[0] in (1,6,11,16,21,17,22,23,24,31,32,33,64,72):
        print("row %2d H=%.2f N=%2d dT=%5.1f Ra=%10.2f U=%6.2f P=%9.6f err=%+8.3f%%" % a)
print("out of domain:", [a[0] for a in allrows if not 1000 <= a[4] <= 125000])
print("all-75 out of band:", [a[0] for a in allrows if abs(a[7]) > 15])
main = report("main")

print("== common scaling (rows 17, 32)")
r17, r32 = rows[16], rows[31]
P17 = corr(r17[0], r17[1], r17[3])[1]; P32 = corr(r32[0], r32[1], r32[3])[1]
print("P/U ratio of ratios:", (P17/r17[7])/(P32/r32[7]), "limit 1.15/0.85 =", 1.15/0.85)
# most favourable endpoints within the printed +- of dT and U
P17lo = corr(r17[0], r17[1], r17[3]-r17[4])[1] / (r17[7]+r17[8])
P32hi = corr(r32[0], r32[1], r32[3]+r32[4])[1] / (r32[7]-r32[8])
print("endpoint ratios:", P17lo, P32hi, P17lo/P32hi)
for gf in (0.5, 0.8, 1.2, 2.0):
    report(f"g x{gf}", gfac=gf)

print("== negative controls")
report("no pi in (8),(9)", use_pi=False)
report("row17 U->7.33", U_override={17: 7.33})

print("== positive control: R vs dT/q")
bad = []
for i, r in enumerate(rows, 1):
    H, N, q, dT, dTe, R, Re, U, Ue = r
    lo, hi = dT/(q+0.005), dT/(q-0.005)
    if not (lo - 0.005 <= R <= hi + 0.005): bad.append((i, round(dT/q, 3), R))
print("rows where R is outside dT/(q+-0.005):", bad)

print("== positive control: Nu from R via Eqs (2)-(6)")
def R_of_Nu(Nu, H, N):
    h = Nu * kf / L
    Ab = math.pi * L * D - t * L * N
    Af = (t + L) * H + math.sqrt(L**2 + H**2) * t
    x = math.sqrt(2 * h * t / ks) * H / t
    eta = 2 / x * i1(x) / i0(x)
    return 1 / (h * (Ab + eta * N * Af)), eta
devs = []
for i, r in enumerate(rows, 1):
    H, N, q, dT, dTe, R, Re, U, Ue = r
    Nu_c = brentq(lambda z: R_of_Nu(z, H, N)[0] - R, 0.05, 500)
    devs.append((i, Nu_c, U, 100*(Nu_c/U-1), R_of_Nu(Nu_c, H, N)[1]))
mx = max(devs, key=lambda d: abs(d[3]))
print("max |Nu(R)/U - 1| = %.3f%% at row %d (Nu(R)=%.4f, U=%.2f)" % (mx[3], mx[0], mx[1], mx[2]))
print("rows with |dev|>1%:", [(d[0], round(d[3],2)) for d in devs if abs(d[3]) > 1])
print("eta range:", min(d[4] for d in devs), max(d[4] for d in devs))
for d in devs[:5]: print(d)
