"""Wiedemann-Franz split of kappa for Teknetzi et al., Nanomaterials 2025, 15, 1676 (Sec. 3.2).

Part A uses only numbers printed in the text (pp. 12-14).
Part B uses this verifier's own digitization of Fig. 7b (dig7b.out.txt) and Fig. 7d (dig7d.out.txt),
values copied below. Run: python wf_share.py
"""
import math

L = 1.8e-8  # V^2 K^-2, p. 14


def kel(sigma_Scm, T, Lz=L):
    return Lz * sigma_Scm * 100 * T  # S/cm -> S/m


print("A. text values")
for T, s, k in [(310, 1623.7, 1.24), (423, 750, 1.08)]:
    e = kel(s, T)
    print(f"  T={T}: kel={e:.4f} klat={k - e:.4f} kel/k={e / k:.4f}")
e = kel(750, 423)
print(f"  423 K rounding box: kel/k in [{kel(749.5, 423) / 1.085:.4f}, {kel(750.5, 423) / 1.075:.4f}]")
print(f"  56% at 423 K needs sigma >= {0.56 * 1.08 / (L * 100 * 423):.1f} S/cm, "
      f"or kappa <= {e / 0.56:.4f}, or L >= {0.56 * 1.08 / (750 * 100 * 423):.4e}")
Lk = (1.5 + math.exp(-104.8 / 116)) * 1e-8  # Kim et al. 2015 empirical L(S), S(423 K) = -104.8 uV/K (p. 12)
print(f"  control, L(S) of Kim et al.: L={Lk:.4e}, kel/k={kel(750, 423, Lk) / 1.08:.4f}")
print(f"  negative control, L0=2.44e-8 at 310 K: kel={kel(1623.7, 310, 2.44e-8):.4f} vs kappa 1.24")

# own digitization (T, sigma from Fig.7b, kappa, kappa_lat, kappa_el inset from Fig.7d)
T = [308.4, 332.5, 352.0, 375.2, 423.1, 447.2, 470.7, 494.8, 518.8, 542.9]
sig = [1624.3, 1609.8, 1610.5, 1624.2, 750.0, 756.5, 762.3, 772.5, 794.4, 819.9]
kap = [1.2433, 1.2895, 1.3605, 1.4506, 1.0801, 1.0411, 1.0958, 1.0954, None, 1.1588]
klat = [0.3421, 0.3273, 0.3421, 0.3547, 0.5088, 0.4328, 0.4508, 0.4075, 0.4001, 0.3590]
kin = [0.9022, 0.9617, 1.0193, 1.0989, 0.5728, 0.6094, 0.6460, 0.6899, 0.7411, 0.7997]
print("B. figures (own digitization)")
print("     T   kappa  inset_kel  LsigT(7b)  kel+klat-k  kel/kappa  klat")
sh = []
for t, s, k, kl, ki in zip(T, sig, kap, klat, kin):
    w = kel(s, t)
    kk = k if k is not None else ki + kl  # 519 K circle hidden under square
    r = ki / kk
    sh.append((t, r, kl))
    cl = "   n/a " if k is None else f"{ki + kl - k:+.4f}"
    print(f"  {t:6.1f} {kk:.4f}{'*' if k is None else ' '} {ki:.4f}    {w:.4f}    {cl}    {r:.4f}   {kl:.4f}")
print("  * 519 K kappa taken as inset kel + klat")
for name, sel in [("all 10 points", sh), ("without 423 K", [x for x in sh if x[0] > 430 or x[0] < 400]),
                  ("without 375 and 423 K", [x for x in sh if x[0] > 430 or x[0] < 370])]:
    mn = min(sel, key=lambda x: x[1]); mx = max(sel, key=lambda x: x[1])
    print(f"  {name}: min share {mn[1]:.3f} at {mn[0]} K, max share {mx[1]:.3f} at {mx[0]} K, "
          f"klat range {min(x[2] for x in sel):.3f}-{max(x[2] for x in sel):.3f}")
