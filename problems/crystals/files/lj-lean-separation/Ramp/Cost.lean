import Ramp.Data
import Mathlib.Data.Rat.Defs

/-! Exact cost, a failed one-unit strengthening, and a corrupted frequency test. -/
namespace Ramp.Cert
open LJ LJ.Dual

def scale : ℚ := 26 / 5

def term (s : Shell) : ℚ :=
  (s.A * s.n / q ^ 2) * ((scale ^ 12)⁻¹ / (s.n / q) ^ 12 - 2 * (scale ^ 6)⁻¹ / (s.n / q) ^ 6)

def prim (s : Shell) : ℚ :=
  (s.A / q) * ((scale ^ 12)⁻¹ / (10 * (s.n / q) ^ 10) - (scale ^ 6)⁻¹ / (2 * (s.n / q) ^ 4))

def cost : ℚ :=
  (S.map term).sum + (dBall / q) * ((scale ^ 12)⁻¹ / (9 * 6 ^ 9) - 2 * (scale ^ 6)⁻¹ / (3 * 6 ^ 3))
    + (P.map prim).sum - (Nn.map prim).sum

set_option maxRecDepth 100000

theorem bracket :
    -(2 * 9115897378 / 1000000000) < cost ∧ cost ≤ -(2 * 9115897377 / 1000000000) := by
  decide +kernel

end Ramp.Cert
#print axioms Ramp.Cert.bracket
