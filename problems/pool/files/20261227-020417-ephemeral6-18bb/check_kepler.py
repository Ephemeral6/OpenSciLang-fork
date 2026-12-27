"""Independent re-computation for legacy-b1836bb0a992 (Kepler 1619 / JPL third-law ring model).
Methods deliberately differ from the original script: mpmath root finding, scipy adaptive quadrature,
exact sympy Legendre coefficients.  Usage: python check_kepler.py
"""
import math
import mpmath as mp
import sympy as sp
from scipy.integrate import quad

mp.mp.dps = 50
out = []
def say(s=""):
    print(s); out.append(s)

# ---------- 1. Items XI and XII ----------
say("== Item XI ==")
# exact second law: omega/n = sqrt(1-e^2)/(1+e)^2 at aphelion, sqrt(1-e^2)/(1-e)^2 at perihelion
e_aph = mp.findroot(lambda e: mp.sqrt(1-e**2)/(1+e)**2 - mp.mpf(1)/4, 0.7)
e_per = mp.findroot(lambda e: mp.sqrt(1-e**2)/(1-e)**2 - mp.mpf(100)/81, 0.1)
say(f"outer: Kepler rule r_aph = 9*sqrt(8/2) = {9*math.sqrt(8/2)} -> e(Kepler framework) = {9*math.sqrt(8/2)/9-1}")
say(f"outer exact-law e = {mp.nstr(e_aph,10)}  r_aph = {mp.nstr(9*(1+e_aph),8)}")
say(f"inner: Kepler rule r_per = 4*sqrt(27/(100/3)) = {4*math.sqrt(27/(100/3))}")
say(f"inner exact-law e = {mp.nstr(e_per,10)}  r_per = {mp.nstr(4*(1-e_per),8)}  rel diff vs 3.6 = {mp.nstr((mp.mpf('3.6')-4*(1-e_per))/(4*(1-e_per))*100,5)} %")

say("== Item XII ==")
def item12(w1, w2, framework):
    w1 = mp.mpf(w1); w2 = mp.mpf(w2)
    G = mp.sqrt(w1*w2); A = (w1+w2)/2
    nK = G - (A-G)/2
    if framework == "exact":      # omega = n sqrt(1-e^2) (a/r)^2
        # w2/w1 = ((1+e)/(1-e))^2 in both frameworks
        q = mp.sqrt(w2/w1); e = (q-1)/(q+1)
        n = G*mp.sqrt(1-e**2)
    else:                         # Kepler's own framework (p.189 top): omega = n (a/r)^2
        q = mp.sqrt(w2/w1); e = (q-1)/(q+1)
        n = G*(1-e**2)
    return e, G, n, nK, (G-nK)/(G-n)
for w in ((8, 10), (20, 24)):
    for fw in ("exact", "kepler"):
        e, G, n, nK, r = item12(*w, fw)
        say(f"{w} {fw:6s}: e={mp.nstr(e,8)} G={mp.nstr(G,9)} n={mp.nstr(n,9)} nKep={mp.nstr(nK,9)} ratio={mp.nstr(r,8)}")
ee = sp.symbols('e', positive=True)
r_exact = sp.limit((ee**2/(1-ee**2))/(1-sp.sqrt(1-ee**2)), ee, 0)
r_kep = sp.limit((ee**2/(1-ee**2))/(ee**2), ee, 0)
say(f"limit e->0 ratio: exact-law {r_exact}, Kepler-framework {r_kep}")

# ---------- 2. constants ----------
say("== K0 ==")
GMs = mp.mpf('132712440041.279419')   # km^3/s^2, JPL astro_par (DE440)
AU = mp.mpf('149597870.700')          # km
JY = mp.mpf(36525)*86400/100
def K0f(GMs=GMs, AU=AU):
    return 4*mp.pi**2*AU**3/(GMs*JY**2)
K0 = K0f()
say(f"K0 = {mp.nstr(K0,12)}  ({mp.nstr((K0-1)*1e6,6)} ppm)")

GM = {"Mercury": 22031.868551, "Venus": 324858.592000, "EMB": 398600.435507 + 4902.800118,
      "Mars": 42828.375816, "Jupiter": 126712764.100000, "Saturn": 37940584.841800,
      "Uranus": 5794556.400000, "Neptune": 6836527.100580}
# transcribed from the downloaded JPL approx_pos page (a [au], Ldot [deg/cy], varpi_dot)
T1 = {"Mercury": ("0.38709927", "149472.67411175"), "Venus": ("0.72333566", "58517.81538729"),
      "EMB": ("1.00000261", "35999.37244981"), "Mars": ("1.52371034", "19140.30268499"),
      "Jupiter": ("5.20288700", "3034.74612775"), "Saturn": ("9.53667594", "1222.49362201"),
      "Uranus": ("19.18916464", "428.48202785"), "Neptune": ("30.06992276", "218.45945325")}
T2 = {"Mercury": ("0.38709843", "149472.67486623"), "Venus": ("0.72332102", "58517.81560260"),
      "EMB": ("1.00000018", "35999.37306329"), "Mars": ("1.52371243", "19140.29934243"),
      "Jupiter": ("5.20248019", "3034.90371757"), "Saturn": ("9.54149883", "1222.11494724"),
      "Uranus": ("19.18797948", "428.49512595"), "Neptune": ("30.06952752", "218.46515314")}
T2b = {"Jupiter": (-0.00012452, 0.06064060, -0.35635438, 38.35125000),
       "Saturn": (0.00025899, -0.13434469, 0.87320147, 38.35125000),
       "Uranus": (0.00058331, -0.97731848, 0.17689245, 7.67025000),
       "Neptune": (-0.00041348, 0.68346318, -0.10162547, 7.67025000)}
order = list(GM)

def ppm_obs(a, Ld):
    a = mp.mpf(a); Ld = mp.mpf(Ld)
    return float(((36000/Ld)**2/a**3 - 1)*1e6)

# ---------- 3. ring factor (two independent methods) ----------
def ring_quad(ap, aq):
    f = lambda phi: (ap - aq*math.cos(phi))/(ap*ap + aq*aq - 2*ap*aq*math.cos(phi))**1.5
    v, err = quad(f, 0, math.pi, epsabs=1e-15, epsrel=1e-13, limit=400)
    return ap*ap*v/math.pi
P0 = [sp.legendre(2*k, 0) for k in range(40)]
cin = [(2*k+1)*P0[k]**2 for k in range(40)]
cout = [2*k*P0[k]**2 for k in range(40)]
say("inner coeffs k=0..3: " + str(cin[:4]) + " ; outer k=1..3: " + str(cout[1:4]))
def ring_series(ap, aq, kmax):
    if aq < ap:
        al = aq/ap; return sum(float(cin[k])*al**(2*k) for k in range(kmax+1))
    al = ap/aq; return -sum(float(cout[k])*al**(2*k+1) for k in range(1, kmax+1))

say("== positive controls ==")
say(f"inner alpha=1e-3: quad={ring_quad(1.0,1e-3):.12f} (expect ->1)")
say(f"outer alpha=1e-2: quad/(alpha^3/2)={ring_quad(0.01,1.0)/(-0.5e-6):.8f} (expect ->1)")
say(f"Saturn/Jupiter series k<=39 vs quad: {ring_series(9.54149883,5.20248019,39):.12f} {ring_quad(9.54149883,5.20248019):.12f}")

def model(p, K0=K0, flip=False):
    ap = float(T2[p][0]); m = GM[p]/float(GMs)
    mu2b = 1 + m; mue = 1 + m; mu3 = 1 + m
    for q in order:
        if q == p: continue
        aq = float(T2[q][0]); mq = GM[q]/float(GMs)
        fq = ring_quad(ap, aq); s3 = ring_series(ap, aq, 3)
        if flip: fq = -fq
        mue += mq*fq; mu3 += mq*s3
    K = float(K0)
    return (K/mu2b-1)*1e6, (K/mu3-1)*1e6, (K/mue-1)*1e6

say("== table (T1, T2a, 2-body, ring k<=3, ring quad, T2a-2b, T2a-ring) ==")
res = {}
for p in order:
    o1 = ppm_obs(*T1[p]); o2 = ppm_obs(*T2[p]); b, s3, ex = model(p)
    res[p] = (o1, o2, b, s3, ex)
    say(f"{p:8s} {o1:+9.2f} {o2:+9.2f} {b:+9.2f} {s3:+9.2f} {ex:+9.2f} {o2-b:+9.2f} {o2-ex:+9.2f}")
nep = res["Neptune"]
say(f"Neptune residual shrink factor = {(nep[1]-nep[2])/(nep[1]-nep[4]):.3f}")

say("== negative controls (error injection) ==")
_, _, exf = model("Neptune", flip=True)
say(f"flip inner/outer sign: Neptune ring {exf:+.1f} ppm (vs {nep[4]:+.1f})")
Kbad = K0f(AU=mp.mpf('149597870'))
say(f"AU=149597870 km: K0 shifts by {float((Kbad-K0)*1e6):+.3f} ppm")
Kbad2 = K0f(GMs=mp.mpf('132712400000'))
say(f"GM_sun=1.327124e11: K0 shifts by {float((Kbad2-K0)*1e6):+.3f} ppm")

# ---------- 4. Table 2b effect on the mean longitude rate ----------
say("== Table 2b: mean M-rate correction over a window [T_a,T_b] centuries from J2000 ==")
def corr_rate(p, Ta, Tb):
    b, c, s, f = T2b[p]
    def dM(T):  # degrees; f in deg/cy so argument fT in degrees
        return b*T*T + c*math.cos(math.radians(f*T)) + s*math.sin(math.radians(f*T))
    return (dM(Tb)-dM(Ta))/(Tb-Ta)
for p in T2b:
    a2, L2 = T2[p]
    for (Ta, Tb, lab) in ((-2.0, 0.5, "1800-2050"), (-50.0, 10.0, "3000BC-3000AD"), (0.0, 1e-6, "J2000 instant")):
        dr = corr_rate(p, Ta, Tb)
        o2c = ppm_obs(a2, str(float(L2)+dr))
        say(f"{p:8s} {lab:14s} dLdot={dr:+.5f} deg/cy  T2a+2b ppm={o2c:+9.2f}  (T2a {res[p][1]:+9.2f}, T1 {res[p][0]:+9.2f})")
    # separate a-effect vs rate-effect relative to Table 1
    a1, L1 = T1[p]
    say(f"   T1-vs-T2a decomposition: a-term {-3*(float(a1)/float(a2)-1)*1e6:+.1f} ppm, Ldot-term {-2*(float(L1)/float(L2)-1)*1e6:+.1f} ppm")

with open("check_kepler_output.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(out) + "\n")
