"""Independent checks of Han & Bester, "Determination of the phonon sidebands in the
photoluminescence spectrum of semiconductor nanoclusters from ab initio calculations",
read as arXiv:2311.01218v1 ("corrected version of Phys. Rev. B 106, 245404 (2022)").
Inputs are transcribed by hand from that PDF (page numbers in comments).
Requires numpy and scipy.  Run: python check_hb.py  |  python check_hb.py --inject
"""
import sys, math
import numpy as np
from scipy.special import eval_genlaguerre, eval_hermite, iv
from scipy.optimize import brentq

KB = 8.617333e-2  # meV/K
fails = []
def check(name, ok, detail):
    print(("PASS " if ok else "FAIL ") + name + " | " + detail)
    if not ok: fails.append(name)

# ---------- A. Eq. (7), p.3: |<ne|ng>|^2 = e^-S ne!/ng! S^(ng-ne) |L_ne^(ng-ne)(S)|^2 ----------
def eq7(ne, ng, S, variant="paper"):
    if variant == "paper":
        if ng >= ne:
            return math.exp(-S) * math.factorial(ne) / math.factorial(ng) * S**(ng-ne) * eval_genlaguerre(ne, ng-ne, S)**2
        # paper's formula with negative upper index is understood through the symmetric form
        return eq7(ng, ne, S)
    if variant == "swapped":   # injected error: factorial ratio inverted
        a, b = min(ne, ng), max(ne, ng)
        return math.exp(-S) * math.factorial(b) / math.factorial(a) * S**(b-a) * eval_genlaguerre(a, b-a, S)**2
    if variant == "noexp":     # injected error: missing e^-S
        return eq7(ne, ng, S) * math.exp(S)

def ho(n, x):  # normalised HO eigenfunction, dimensionless coordinate
    return eval_hermite(n, x) * np.exp(-x*x/2) / math.sqrt(2.0**n * math.factorial(n) * math.sqrt(math.pi))

def overlap2(ne, ng, S):
    d = math.sqrt(2*S)           # S = d^2/2 in dimensionless units
    x = np.linspace(-14, 14, 40001)
    y = ho(ne, x - d) * ho(ng, x)
    return float(np.trapezoid(y, x))**2

def run_A(variant="paper"):
    worst = 0.0
    for S in (0.05, 0.12, 0.7, 2.0):
        for ne in range(4):
            for ng in range(7):
                worst = max(worst, abs(eq7(ne, ng, S, variant) - overlap2(ne, ng, S)))
    return worst

# ---------- B. toy model, p.3 / Fig. 2: n1 w1 + n2 w2 + n3 w3 = 6 w1 with w2=2w1, w3=3w1 ----------
def toy(w=(1, 2, 3), E=6):
    sols = [(a, b, c) for a in range(E+1) for b in range(E+1) for c in range(E+1) if a*w[0]+b*w[1]+c*w[2] == E]
    cls = {}
    for s in sols:
        k = sum(1 for v in s if v > 0); cls[k] = cls.get(k, 0) + 1
    return sols, cls

# ---------- C. Eqs. (11)-(12), single mode: line weights W_p (p = ng - ne) ----------
def weights(S, hw, T, nmax=80):
    if T == 0:
        f = np.zeros(nmax); f[0] = 1
    else:
        x = math.exp(-hw/(KB*T)); f = (1-x) * x**np.arange(nmax)   # Eq. (11), one mode
    W = {}
    for ne in range(nmax):
        if f[ne] < 1e-16: continue
        for ng in range(nmax+20):
            W[ng-ne] = W.get(ng-ne, 0.0) + f[ne]*eq7(ne, ng, S)
    return W

def bessel_form(S, hw, T, p):  # textbook closed form of the thermal Huang-Rhys line weights
    nb = 1/(math.exp(hw/(KB*T))-1)
    return math.exp(-S*(2*nb+1)) * ((nb+1)/nb)**(p/2) * iv(p, 2*S*math.sqrt(nb*(nb+1)))

def as_peak(S, hw, T, g):
    W = weights(S, hw, T, nmax=40)          # line weights computed once
    E = np.linspace(0.5*hw, 1.5*hw, 2001)   # photon energy above the ZPL (meV); line p sits at -p*hw
    A = sum(w * g*g/((E + p*hw)**2 + g*g) for p, w in W.items() if abs(p) <= 6)
    d = np.diff(A)
    return bool(np.any((d[:-1] > 0) & (d[1:] <= 0)))

# ---------- D. Lamb l=0 free-sphere mode ----------
def lamb_xi(vl, vt):
    # radial mode of a free sphere: tan(xi)/xi = 1/(1 - (xi^2/4)(vl/vt)^2), xi = w R / vl
    f = lambda xi: math.tan(xi)*(1 - xi*xi/4*(vl/vt)**2) - xi
    for a in np.arange(0.5, 3.2, 0.01):
        b = a + 0.01
        if f(a)*f(b) < 0 and abs(f(a)) < 50 and abs(f(b)) < 50:
            return brentq(f, a, b)

def main():
    w = run_A()
    check("A Eq.(7) vs numerical HO overlap (S=0.05..2, ne<=3, ng<=6)", w < 1e-8, f"max |diff| = {w:.2e}")
    sols, cls = toy()
    check("B toy: 7 final states, classes 1/2/3 = 3/3/1", len(sols) == 7 and cls == {1: 3, 2: 3, 3: 1}, f"{sols} classes {cls}")
    print(f"INFO B toy: is (4,1,0) a solution? {(4,1,0) in sols}; 3*w2 = 6*w1 and 2*w3 = 6*w1, but text writes '2hbar w1' (=2, not 6)")
    # C
    W0 = weights(0.12, 14.0, 300)
    check("C sum of weights = 1 (S=0.12, 14 meV, 300 K)", abs(sum(W0.values()) - 1) < 1e-9, f"{sum(W0.values()):.12f}")
    ok = all(abs(weights(S, hw, T)[p] - bessel_form(S, hw, T, p)) < 1e-9 for S in (0.12, 0.7) for hw, T in ((14.0, 40), (14.0, 140), (14.0, 300), (4.5, 8), (4.5, 20), (4.5, 30)) for p in (-1, 0, 1))
    check("C Eq.(11)-(12) weights equal thermal Huang-Rhys Bessel form", ok, "S=0.12,0.7; 14 meV at 40,140,300 K; 4.5 meV at 8,20,30 K; p=-1,0,1")
    print("INFO C one-phonon anti-Stokes/Stokes weight ratio W(-1)/W(+1) vs exp(-hw/kT):")
    for hw, Ts in ((14.0, (2, 40, 70, 100, 140, 150, 200, 300)), (60.0, (140, 300)), (4.5, (8, 20, 30)), (9.2, (8, 20, 30))):
        for T in Ts:
            W = weights(0.12, hw, T)
            print(f"INFO   hw={hw:5.1f} meV T={T:3d} K  ratio={W.get(-1,0.0)/W[1]:.4f}  exp={math.exp(-hw/(KB*T)):.4f}  W(-1)/W(0)={W.get(-1,0.0)/W[0]:.4f}")
    r = weights(0.12, 14.0, 300); check("C 300 K: anti-Stokes/Stokes = exp(-14 meV/kT) = 0.58", abs(r[-1]/r[1] - math.exp(-14/(KB*300))) < 1e-9, f"{r[-1]/r[1]:.4f}")
    r = weights(0.12, 4.5, 8); check("C CdSe 4.5 meV mode at 8 K: anti-Stokes < 1% of Stokes", r[-1]/r[1] < 0.01, f"{r[-1]/r[1]:.5f}; at 20 K {weights(0.12,4.5,20)[-1]/weights(0.12,4.5,20)[1]:.3f}, 30 K {weights(0.12,4.5,30)[-1]/weights(0.12,4.5,30)[1]:.3f}")
    print("INFO C distinct anti-Stokes maximum (single mode 14 meV, Lorentz HWHM g):")
    for g in (1.0, 2.0, 2.5, 2.75, 3.0, 5.0):
        for S in (0.06, 0.12, 0.25):
            row = [T for T in (2, 40, 70, 100, 140, 200, 300) if as_peak(S, 14.0, T, g)]
            print(f"INFO   g={g} meV S={S}: maximum present at T = {row}")
    # D Lamb scaling, p.5 frequencies and Fig. 3/4 radii
    si = [("Si87H76", 87, 8.6, 19.2), ("Si147H100", 147, 9.6, 15.0), ("Si281H172", 281, 11.9, 14.6), ("Si465H228", 465, 14.9, 14.0)]
    cdse = [("Cd43Se44", 87, 7.8, 18.7), ("Cd79Se68", 147, 9.6, 12.9), ("Cd135Se140", 275, 11.6, 9.2)]
    for lab, rows in (("Si CA", si), ("CdSe CA", cdse)):
        wr = [w*R for _, _, R, w in rows]
        print(f"INFO D {lab}: w*R (meV*A) = {[round(v,1) for v in wr]}; spread max/min = {max(wr)/min(wr):.3f}")
    wr = [w*R for _, _, R, w in si]
    check("D Si CA frequencies follow Lamb 1/R within 10%", max(wr)/min(wr) < 1.10, f"w*R spread {max(wr)/min(wr):.2f}; R 11.9->14.9 A predicts {14.6*11.9/14.9:.2f} meV, paper 14.0")
    # isotropic (Voigt-Reuss-Hill) Si sound speeds from C11, C12, C44 = 165.7, 63.9, 79.6 GPa, rho = 2329 kg/m3 (assumed literature values)
    C11, C12, C44, rho = 165.7e9, 63.9e9, 79.6e9, 2329.0
    K = (C11+2*C12)/3; GV = (C11-C12+3*C44)/5; GR = 5*(C11-C12)*C44/(4*C44+3*(C11-C12)); G = (GV+GR)/2
    vl = math.sqrt((K+4*G/3)/rho); vt = math.sqrt(G/rho); xi = lamb_xi(vl, vt)
    hbar = 6.582119569e-13  # meV s
    pred = [hbar*xi*vl/(R*1e-10) for _, _, R, _ in si]
    print(f"INFO D Lamb l=0, Si VRH vl={vl:.0f} m/s vt={vt:.0f} m/s xi={xi:.3f}: predicted {[round(p,1) for p in pred]} meV vs paper {[w for *_, w in si]}")
    # E bulk phonon values quoted on p.5
    print(f"INFO E Si Raman 520.7 cm-1 = {520.7*0.123984:.2f} meV (paper: bulk LO 63 meV); CdSe LO 213 cm-1 = {213*0.123984:.2f} meV (paper 26.4 meV)")

if "--inject" in sys.argv:
    res = []
    for v in ("swapped", "noexp"):
        w = run_A(v); res.append((f"Eq.(7) variant '{v}'", w > 1e-3, f"max |diff| = {w:.3e}"))
    sols, cls = toy((1, 2, 4)); res.append(("toy with w3 = 4 w1", not (len(sols) == 7 and cls == {1: 3, 2: 3, 3: 1}), f"{len(sols)} states, classes {cls}"))
    W = weights(0.12, 14.0, 300, nmax=2); res.append(("Boltzmann sum truncated at ne<=1", abs(W[-1]/W[1] - math.exp(-14/(KB*300))) > 0.05, f"ratio {W[-1]/W[1]:.3f} vs 0.582"))
    fake = [8.6*19.2/R for R in (8.6, 9.6, 11.9, 14.9)]; res.append(("ideal 1/R data passes Lamb test (negative of injection)", max(np.array(fake)*np.array([8.6,9.6,11.9,14.9]))/min(np.array(fake)*np.array([8.6,9.6,11.9,14.9])) < 1.10, "constructed w = 165.1/R"))
    for lab, det, d in res: print(f"INJECT {lab}: {'DETECTED/AS EXPECTED' if det else 'MISSED'} ({d})")
    print(f"INJECT summary: {sum(r[1] for r in res)}/{len(res)} behave as expected")
else:
    main(); print("FAILING CHECKS:", fails)
