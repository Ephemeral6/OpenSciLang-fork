import Ramp.Spectrum
import Ramp.Bound

/-!
A concrete strict ceiling for the two-point method for the three-dimensional
Lennard-Jones potential. The supremum need not be attained.
-/
namespace Ramp

open LJ Cert
local notation "E" => EuclideanSpace ℝ (Fin 3)

theorem continuous_limit (H : E → ℝ) (hp : LJ.IsPD H) (hc : Continuous H)
    (hv : ∀ x, x ≠ 0 → H x ≤ 1 / ‖x‖ ^ 12 - 2 / ‖x‖ ^ 6) :
    -(H 0) / 2 ≤ -(9.115897377 : ℝ) :=
  Cert.from_certificate Cert.dpos (Cert.shellsOf Cert.initS) Cert.strict Cert.pairs
    Cert.spectrum H hp hc hv

theorem two_point_limit_all (H : E → ℝ)
    (hp : ∀ (n : ℕ) (y : Fin n → E) (c : Fin n → ℝ),
      0 ≤ ∑ i, ∑ j, c i * c j * H (y i - y j))
    (hv : ∀ x, x ≠ 0 → H x ≤ 1 / ‖x‖ ^ 12 - 2 / ‖x‖ ^ 6) :
    -(H 0) / 2 ≤ -(9.115897377 : ℝ) :=
  transfer continuous_limit H hp hv

theorem two_point_sup_limit :
    sSup twoPointValues ≤ -(9.115897377 : ℝ) :=
  twoPoint_sSup_le continuous_limit

theorem strict_ceiling : sSup twoPointValues < -(9.115582910 : ℝ) :=
  lt_of_le_of_lt two_point_sup_limit (by norm_num)

end Ramp

#print axioms Ramp.dual_limit
#print axioms Ramp.period_sound
#print axioms Ramp.continuous_limit
#print axioms Ramp.two_point_limit_all
#print axioms Ramp.two_point_sup_limit
#print axioms Ramp.strict_ceiling
