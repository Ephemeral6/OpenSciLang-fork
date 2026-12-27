import Ramp.Period
import Ramp.Rest

namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem covered : Covers 2 1902 := (Covers.join (Covers.join (Covers.join group0 group1) (Covers.join group2 (Covers.join group3 group4))) (Covers.join (Covers.join group5 group6) (Covers.join group7 (Covers.join group8 group9))))

theorem spectrum (κ : ℝ) (hκ : 0 ≤ κ) : 0 ≤ psi dBall S P Nn κ := by
  by_cases h : κ < 2
  · exact low hκ h
  by_cases he : 5466 ≤ κ
  · exact high he
  have hw : (P.map Shell.A).sum = (Nn.map Shell.A).sum := wtP.trans wtN.symm
  have hm : (S.map Shell.A).sum ≤ 72 * q := by rw [wtS]; decide +kernel
  have hP : ∀ p ∈ P, 2 ^ 24 ∣ p.n := by decide +kernel
  have hN : ∀ p ∈ Nn, 2 ^ 24 ∣ p.n := by decide +kernel
  refine period_sound (fun s hs => (shellsOf initS s hs).1) hm hP hN hw
    (K := 1902) (by norm_num) ?_ (by linarith only [h]) (le_of_not_ge he)
  intro x hx ht
  rcases lt_or_ge x 2 with hl | hl
  · exact low hx.le hl
  · exact covered x hl ht

#print axioms spectrum

end Ramp.Cert
