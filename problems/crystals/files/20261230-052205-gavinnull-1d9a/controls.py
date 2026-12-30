"""Controls for stack.py (float64, not part of any proof)."""
import numpy as np
from stack import energy, direct_energy, delta, margin_terms, plane

d = 0.971230848          # FCC nearest-neighbour distance at 156d's reference scale (optimum is ~0.971234)
a = b = c = d * d
hh = d * np.sqrt(2.0 / 3.0)
P = np.array([1 / 3, 1 / 3])
print("layer formula vs 3D direct sum (direct sum cut at R=9, no tail):")
cases = {
    "FCC  (p,p,p)": ([P, P, P], [hh] * 3),
    "HCP ideal (p,-p)": ([P, -P], [hh] * 2),
    "9R   (p,-p,p)": ([P, -P, P], [hh] * 3),
    "dhcp (p,p,-p,-p)": ([P, P, -P, -P], [hh] * 4),
}
for name, (pf, h) in cases.items():
    E1 = energy(a, b, c, pf, h)
    E2 = direct_energy(a, b, c, pf, h, R=9.0)
    print(f"  {name:18s} layer {E1:.9f}  direct(R=9) {E2:.9f}  diff {E1-E2:.2e}")
rng = np.random.default_rng(1)
for t in range(3):
    a1 = rng.uniform(0.86, 1.03); b1 = rng.uniform(a1, 1.03); c1 = rng.uniform(b1, a1 + b1)
    pf = rng.uniform(0, 1, (3, 2)); h = rng.uniform(0.75, 0.9, 3)
    E1 = energy(a1, b1, c1, pf, h); E2 = direct_energy(a1, b1, c1, pf, h, R=9.0)
    print(f"  random{t}: layer {E1:.9f} direct(R=9) {E2:.9f} diff {E1-E2:.2e}")
    # Delta consistency: delta() vs energies
    u, v, A, Gs = plane(a1, b1, c1)
    EB = [energy(a1, b1, c1, [pf[j], -pf[j]], [h[j]] * 2) for j in range(3)]
    print(f"     A*(E - mean E_B) = {A*(E1-np.mean(EB)):.10f}   delta() = {delta(a1,b1,c1,pf,h):.10f}")
print("reference values: crystal.py energy fcc = -8.610200157 (dd6a); relaxed HCP -8.611070459")
print()
print("N=2: Bai's bound A*Delta >= (4S+69D^2)/100 on random points of his region")
worst = np.inf
for t in range(300):
    a1 = rng.uniform(0.855, 1.032); b1 = rng.uniform(a1, 1.032); c1 = rng.uniform(b1, a1 + b1)
    pf = rng.uniform(0, 1, (2, 2)); h = rng.uniform(0.62, 0.90, 2)
    dl = delta(a1, b1, c1, pf, h); S, D2 = margin_terms(a1, b1, c1, pf, h)
    worst = min(worst, dl / ((4 * S + 69 * D2) / 100))
print(f"  min ratio over 300 random points = {worst:.3f}  (ab57 found 6.76 by optimisation)")
