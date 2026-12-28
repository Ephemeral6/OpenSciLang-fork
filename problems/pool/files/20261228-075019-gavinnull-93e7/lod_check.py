"""Recompute ethanol LoD = 3*sigma/S from published values of Cano-Velazquez et al.,
Sensors 2023, 23(18), 7703, Sec. 3.1, and test last-digit rounding compatibility."""
from fractions import Fraction as F

S = F("52.9")                     # pm per %V/V (Sec. 3.1)
cases = {"steady-state sigma (8 min, 480 spectra)": (F("12.1"), [F("0.68")]),
         "Allan minimum at 3 s": (F("1.3"), [F("0.07"), F("0.08")])}

for name, (sig, printed) in cases.items():
    lod = 3 * sig / S
    print(f"{name}: sigma={float(sig)} pm, LoD=3*sigma/S={float(lod):.6f} %V/V "
          f"(2 dp half-up: {float(lod):.2f})")
    h_sig, h_S = F(5, 100), F(5, 100)  # sigma given to 0.1 pm, S to 0.1 pm/%
    lo = 3 * (sig - h_sig) / (S + h_S)   # half-open rounding intervals of inputs
    hi = 3 * (sig + h_sig) / (S - h_S)
    print(f"  if sigma in [{float(sig-h_sig):.2f}, {float(sig+h_sig):.2f}) and S in [52.85, 52.95): "
          f"LoD in [{float(lo):.5f}, {float(hi):.5f})")
    for p in printed:
        a, b = p - F(5, 1000), p + F(5, 1000)  # values that round to p at 2 dp
        ok = hi > a and lo < b
        # sigma window (at S=52.9) that yields printed p
        s_lo, s_hi = max(a * S / 3, sig - h_sig), min(b * S / 3, sig + h_sig)
        msg = (f"sigma in [{float(s_lo):.4f}, {float(s_hi):.4f}) pm at S=52.9"
               if s_lo < s_hi else "no sigma in rounding interval at S=52.9")
        print(f"  printed {float(p)}: rounding-compatible={ok}; {msg}")
        print(f"    truncation of exact value gives {int(lod*100)/100:.2f}")

# controls: S rounded to 53 (Table 1 / abstract) and positive control 3*10/50
print("control S=53:", float(3 * F("12.1") / 53), float(3 * F("1.3") / 53))
print("positive control 3*10/50 =", float(3 * F(10) / 50))
