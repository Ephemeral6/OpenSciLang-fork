import LJCrystal.Certified
import LJCeiling.Main

/-!
# Rigorous lower bounds for the Lennard-Jones energy of FCC and HCP

`V(r) = r⁻¹² − 2 r⁻⁶` (`LJ.V`), every pair counted once, energy per particle in the lattice-sum
definition `energyPerParticle` (`Defs.lean`).

* `fcc_energy_ge`: FCC at every scale `s` has energy per particle `≥ −8.6126`.
* `hcp_energy_ge`: HCP with axial ratio `c/a = c ≥ 1`, at every scale, has energy per particle
  `≥ −8.62`.
* `fcc_summable`, `hcp_summable`: the lattice sums in the definition converge absolutely,
  so the `tsum`s are genuine sums.
* `crystals_above_ceiling`: both energies are `> −8.878496067952`.
* `two_point_below_crystals`: combined with `LJC.two_point_ceiling` (record
  20261226-143305-gavinnull-9e1c), every two-point lower bound `−H(0)/2` of that record's class
  lies strictly below the energy of FCC and of every HCP with `c/a ≥ 1`.
-/

open MeasureTheory
open scoped FourierTransform ComplexOrder

namespace LJX
open LJ

theorem fcc_energy_ge (s : ℝ) : -(86126 / 10000 : ℝ) ≤ fccEnergy s := by
  have := fcc_ge s
  norm_num at this ⊢
  linarith

theorem hcp_energy_ge (c s : ℝ) (hc : 1 ≤ c) : -(862 / 100 : ℝ) ≤ hcpEnergy c s := by
  have := hcp_ge c s (by simpa using hc)
  norm_num at this ⊢
  linarith

theorem fcc_summable (s : ℝ) (i j : Fin 1) :
    Summable (fun n : ℤ × ℤ × ℤ => if latPt fccBasis n + fccSites j - fccSites i = 0 then 0
      else V (s * ‖latPt fccBasis n + fccSites j - fccSites i‖)) := by
  have hij : ∀ n, latPt fccBasis n + fccSites j - fccSites i = latPt fccBasis n := by
    intro n; fin_cases i; fin_cases j; simp [fccSites]
  simp only [hij]
  have hz : ∀ n, latPt fccBasis n = 0 ↔ n = 0 := by
    intro n
    constructor
    · intro h
      by_contra hn
      have h1 := fsq_pos hn
      rw [← norm_sq_fcc, h] at h1
      simp at h1
    · rintro rfl; simp [latPt]
  have e : ∀ n, (if latPt fccBasis n = 0 then 0 else V (s * ‖latPt fccBasis n‖))
      = ((s ^ 6)⁻¹) ^ 2 * Ff 6 n - 2 * (s ^ 6)⁻¹ * Ff 3 n := by
    intro n
    simp only [Ff, hz, norm_sq_fcc]
    split_ifs <;> simp [V_mul, norm_sq_fcc]
  simp_rw [e]
  exact ((Ff_tail 1 le_rfl 6 (by norm_num)).1.mul_left _).sub
    ((Ff_tail 1 le_rfl 3 le_rfl).1.mul_left _)

theorem hcp_summable (c s : ℝ) (hc : 1 ≤ c) (i j : Fin 2) :
    Summable (fun n : ℤ × ℤ × ℤ => if latPt (hcpBasis c) n + hcpSites c j - hcpSites c i = 0 then 0
      else V (s * ‖latPt (hcpBasis c) n + hcpSites c j - hcpSites c i‖)) := by
  have hq : 1 ≤ c ^ 2 := by nlinarith
  have s3 := (Fs_tail 1 le_rfl 3 le_rfl hq).1
  have s6 := (Fs_tail 1 le_rfl 6 (by norm_num) hq).1
  have c3 := (Fc_tail 1 le_rfl 3 le_rfl hq).1
  have c6 := (Fc_tail 1 le_rfl 6 (by norm_num) hq).1
  have hz : ∀ n, latPt (hcpBasis c) n = 0 ↔ n = 0 := by
    intro n
    constructor
    · intro h
      by_contra hn
      have h1 := hsq_pos hq hn
      rw [← norm_sq_hcp, h] at h1
      simp at h1
    · rintro rfl; simp [latPt]
  have hsame : Summable (fun n : ℤ × ℤ × ℤ => if latPt (hcpBasis c) n = 0 then 0
      else V (s * ‖latPt (hcpBasis c) n‖)) := by
    have e : ∀ n, (if latPt (hcpBasis c) n = 0 then 0 else V (s * ‖latPt (hcpBasis c) n‖))
        = ((s ^ 6)⁻¹) ^ 2 * Fs 6 (c ^ 2) n - 2 * (s ^ 6)⁻¹ * Fs 3 (c ^ 2) n := by
      intro n
      simp only [Fs, hz, norm_sq_hcp]
      split_ifs <;> simp [V_mul, norm_sq_hcp]
    simp_rw [e]
    exact (s6.mul_left _).sub (s3.mul_left _)
  have hadd : Summable (fun n : ℤ × ℤ × ℤ =>
      if latPt (hcpBasis c) n + !₂[1 / 2, √3 / 6, c / 2] = 0 then 0
      else V (s * ‖latPt (hcpBasis c) n + !₂[1 / 2, √3 / 6, c / 2]‖)) := by
    have e : ∀ n, (if latPt (hcpBasis c) n + !₂[1 / 2, √3 / 6, c / 2] = 0 then 0
        else V (s * ‖latPt (hcpBasis c) n + !₂[1 / 2, √3 / 6, c / 2]‖))
        = ((s ^ 6)⁻¹) ^ 2 * Fc 6 (c ^ 2) n - 2 * (s ^ 6)⁻¹ * Fc 3 (c ^ 2) n := by
      intro n
      have hne : latPt (hcpBasis c) n + !₂[1 / 2, √3 / 6, c / 2] ≠ 0 := by
        intro h
        have h1 := hcq_pos n (show 0 ≤ c ^ 2 by positivity)
        rw [← norm_sq_hcp_add, h] at h1
        simp at h1
      rw [if_neg hne, V_mul, norm_sq_hcp_add]
      rfl
    simp_rw [e]
    exact (c6.mul_left _).sub (c3.mul_left _)
  have hsub : Summable (fun n : ℤ × ℤ × ℤ =>
      if latPt (hcpBasis c) n - !₂[1 / 2, √3 / 6, c / 2] = 0 then 0
      else V (s * ‖latPt (hcpBasis c) n - !₂[1 / 2, √3 / 6, c / 2]‖)) := by
    have e : ∀ n, (if latPt (hcpBasis c) n - !₂[1 / 2, √3 / 6, c / 2] = 0 then 0
        else V (s * ‖latPt (hcpBasis c) n - !₂[1 / 2, √3 / 6, c / 2]‖))
        = ((s ^ 6)⁻¹) ^ 2 * Fc 6 (c ^ 2) (-n) - 2 * (s ^ 6)⁻¹ * Fc 3 (c ^ 2) (-n) := by
      intro n
      have hne : latPt (hcpBasis c) n - !₂[1 / 2, √3 / 6, c / 2] ≠ 0 := by
        intro h
        have h1 := hcq_pos (-n) (show 0 ≤ c ^ 2 by positivity)
        rw [← norm_sq_hcp_sub, h] at h1
        simp at h1
      rw [if_neg hne, V_mul, norm_sq_hcp_sub]
      rfl
    simp_rw [e]
    exact (((Equiv.neg (ℤ × ℤ × ℤ)).summable_iff.2 c6).mul_left _).sub
      (((Equiv.neg (ℤ × ℤ × ℤ)).summable_iff.2 c3).mul_left _)
  fin_cases i <;> fin_cases j
  · simpa [hcpSites] using hsame
  · simpa [hcpSites] using hadd
  · simpa [hcpSites, sub_eq_add_neg] using hsub
  · simpa [hcpSites] using hsame

theorem crystals_above_ceiling (c s : ℝ) (hc : 1 ≤ c) :
    -(8878496067952 / 10 ^ 12 : ℝ) < fccEnergy s ∧
    -(8878496067952 / 10 ^ 12 : ℝ) < hcpEnergy c s := by
  have h1 := fcc_energy_ge s
  have h2 := hcp_energy_ge c s hc
  constructor <;> norm_num at h1 h2 ⊢ <;> linarith

/-- **The two-point method cannot reach FCC or HCP.**  For every `H` in the class of
`LJC.two_point_ceiling` (record 20261226-143305-gavinnull-9e1c), the two-point lower bound
`−H(0)/2` is strictly below the energy per particle of FCC at every scale and of HCP with
any axial ratio `c ≥ 1` at every scale. -/
theorem two_point_below_crystals (H : LJ.E3 → ℝ) (hcont : Continuous H) (hi : Integrable H)
    (hFi : Integrable (𝓕 (fun x => (H x : ℂ))))
    (hpos : ∀ ξ, 0 ≤ 𝓕 (fun x => (H x : ℂ)) ξ)
    (hle : ∀ x : LJ.E3, x ≠ 0 → H x ≤ LJ.V ‖x‖) (c s : ℝ) (hc : 1 ≤ c) :
    -H 0 / 2 < fccEnergy s ∧ -H 0 / 2 < hcpEnergy c s := by
  have h0 := LJC.two_point_ceiling H hcont hi hFi hpos hle
  obtain ⟨h1, h2⟩ := crystals_above_ceiling c s hc
  exact ⟨lt_of_le_of_lt h0 h1, lt_of_le_of_lt h0 h2⟩

end LJX
