import Ramp.Cells
import Ramp.Start
import Ramp.Ends

/-! Link the rational data to the initial, middle and final frequency tests. -/
namespace Ramp.Cert
open LJ LJ.Dual

set_option maxRecDepth 100000

def goodPairs : List Shell → List Shell → Bool
  | [], [] => true
  | p :: l, n :: r => decide (p.A = n.A ∧ 0 ≤ p.A ∧ 0 < p.n ∧ p.n ≤ n.n) && goodPairs l r
  | _, _ => false

lemma valid_of {l r : List Shell} (h : goodPairs l r = true) : Valid l r := by
  induction l generalizing r with
  | nil => cases r with
    | nil => exact List.Forall₂.nil
    | cons _ _ => simp [goodPairs] at h
  | cons p l ih => cases r with
    | nil => simp [goodPairs] at h
    | cons n r =>
      simp only [goodPairs, Bool.and_eq_true, decide_eq_true_eq] at h
      exact List.Forall₂.cons h.1 (ih h.2)

lemma pairs : Valid P Nn := valid_of (by decide +kernel)
lemma strict : ∀ s ∈ S, 0 < s.n := by decide +kernel
lemma initS : init S zS = true := by decide +kernel
lemma initP : init P zP = true := by decide +kernel
lemma initN : init Nn zNn = true := by decide +kernel
lemma initB : chk0 (6 * q) zBall = true ∧ cm zBall zBall = wBall := by decide +kernel
lemma dpos : 0 ≤ dBall := by decide +kernel
lemma wtS : (S.map Shell.A).sum = sShell := by decide +kernel
lemma wtP : (P.map Shell.A).sum = sP := by decide +kernel
lemma wtN : (Nn.map Shell.A).sum = sP := by decide +kernel
lemma bS : (S.map Shell.A).sum * (2 * U) * (6 * q) ^ N < 2 ^ 639 := by rw [wtS]; decide +kernel
lemma bP : (P.map Shell.A).sum * (2 * U) * (6 * q) ^ N < 2 ^ 639 := by rw [wtP]; decide +kernel
lemma bN : (Nn.map Shell.A).sum * (2 * U) * (6 * q) ^ N < 2 ^ 639 := by rw [wtN]; decide +kernel

lemma castW {L : List Shell} {x : ℤ} (h : (L.map Shell.A).sum = x) :
    (L.map fun s => (s.A : ℝ)).sum = x := by
  rw [← h, Int.cast_list_sum, List.map_map]; rfl

lemma shellsOf {L : List Shell} {Z : List (ℤ × ℤ)} (h : init L Z = true) :
    ∀ s ∈ L, ShellOK s := by
  intro s hs
  obtain ⟨i, hi, rfl⟩ := List.mem_iff_getElem.1 hs
  have t := List.forall₂_iff_get.1 (init_sound h)
  exact (t.2 i hi (t.1 ▸ hi)).1

lemma zGood : Good zBall ((6 * q : ℤ) / Q : ℝ) (3 * u) :=
  chk0_sound (by norm_num [q]) le_rfl initB.1

lemma wGood : Good wBall (2 * ((6 * q : ℤ) / Q : ℝ)) (9 * u) := initB.2 ▸ good_sq zGood

lemma first3 : (Ramp.zeroPoly dBall sShell sP sP S P Nn).take 3 = [0, 0, 0] := by decide +kernel
lemma near : testIv ((Ramp.zeroPoly dBall sShell sP sP S P Nn).drop 3) 0 1 2 1 = true :=
  by decide +kernel

lemma low {κ : ℝ} (hk : 0 ≤ κ) (h : κ < 2) : 0 ≤ psi dBall S P Nn κ :=
  Ramp.zero_sound dpos (castW wtS) (castW wtP) (castW wtN) (shellsOf initS)
    (shellsOf initP) (shellsOf initN) first3 near hk h

lemma high {κ : ℝ} (h : 5466 ≤ κ) : 0 ≤ psi dBall S P Nn κ :=
  Ramp.tail_sound dpos (castW wtS) (castW wtP) (castW wtN) (shellsOf initS)
    (shellsOf initP) (shellsOf initN) (K := 5466) (by norm_num)
    (by norm_num [sShell, sP, dBall, q]) h

abbrev Zs := List (ℤ × ℤ)
def At (M : ℤ) (z : ℤ × ℤ) (Z Y X : Zs) : Prop :=
  States S Z M (eM M) ∧ States P Y M (eM M) ∧ States Nn X M (eM M) ∧
    Good z (M * ((6 * q : ℤ) / Q : ℝ)) (eM M)

lemma small {M : ℤ} (h : M ≤ 10000) : eM M ≤ 1 / 100 := by
  have : (M : ℝ) ≤ 10000 := by exact_mod_cast h
  unfold eM u
  have h2 : 10 * ((M:ℝ) + 1) * (1 / 2 ^ 80) ≤ 10 * (10000 + 1) * (1 / 2 ^ 80) := by gcongr
  exact h2.trans (by norm_num)

lemma At.next {M : ℤ} {z z' : ℤ × ℤ} {Z Y X Z' Y' X' : Zs} (h : At M z Z Y X) (m : ℕ)
    (hM : 0 ≤ M) (hs : M + 2 * m ≤ 10000)
    (hl : adv wBall S m z Z = (z', Z') ∧ adv wBall P m z Y = (z', Y') ∧
        adv wBall Nn m z X = (z', X')) : At (M + 2 * m) z' Z' Y' X' := by
  have a := adv_sound wGood m M z Z hM (small hs) h.1 h.2.2.2
  have b := adv_sound wGood m M z Y hM (small hs) h.2.1 h.2.2.2
  have c := adv_sound wGood m M z X hM (small hs) h.2.2.1 h.2.2.2
  rw [hl.1] at a
  rw [hl.2.1] at b
  rw [hl.2.2] at c
  exact ⟨a.1, b.1, c.1, a.2⟩

lemma initial : At 3 a0 b0 c0 d0 := by
  have h : At 1 zBall zS zP zNn := by
    refine ⟨by simpa using init_sound initS, by simpa using init_sound initP,
      by simpa using init_sound initN, ?_⟩
    have := zGood
    unfold Good at this ⊢
    rw [Int.cast_one, one_mul]
    refine this.trans ?_
    have hu : 0 < u := by unfold u; positivity
    unfold eM; push_cast; linarith
  exact h.next 1 (by decide) (by decide) first

def Covers (a b : ℝ) : Prop := ∀ κ : ℝ, a ≤ κ → κ ≤ b → 0 ≤ psi dBall S P Nn κ

lemma Covers.join {a b c : ℝ} (h : Covers a b) (j : Covers b c) : Covers a c := by
  intro κ hκ h'
  rcases le_total κ b with h1 | h1
  · exact h κ hκ h1
  · exact j κ h1 h'

lemma At.cells {M : ℤ} {z : ℤ × ℤ} {Z Y X : Zs} (h : At M z Z Y X) (m : ℕ)
    (hm : m ≠ 0) (hM : 0 ≤ M) (hs : M + 2 * m ≤ 10000)
    (hr : Ramp.check dBall sShell sP sP wBall S P Nn m M z Z Y X = true) :
    Covers (M - 1) (M + 2 * m - 1) :=
  fun κ ha hb => Ramp.check_sound dpos (castW wtS) bS (castW wtP) (castW wtN) bP bN wGood
    m M z Z Y X hM (small hs) h.2.1 h.2.2.1 h.1 h.2.2.2 hr κ ha hb hm

end Ramp.Cert
