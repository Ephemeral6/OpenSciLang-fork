import Edge
import Angular
import Color
open LJ LJ.Shell LJ.Dirs Finset
open scoped RealInnerProductSpace Classical
noncomputable section
namespace WC
variable {N : ℕ}

def dirAt (o p : E3) := (dist p o)⁻¹ • (p - o)

lemma unitAt {o p : E3} (hp : 0.948 ≤ dist p o) : ‖dirAt o p‖ = 1 := by
  have h : 0 < dist p o := by linarith
  rw [dirAt, norm_smul, ← dist_eq_norm, Real.norm_of_nonneg (by positivity), inv_mul_cancel₀ h.ne']

lemma dc {o p q : E3} (hp : 0.948 ≤ dist p o) (hq : 0.948 ≤ dist q o) :
    dist p q ^ 2 = dist p o ^ 2 + dist q o ^ 2 -
      2 * ⟪dirAt o p, dirAt o q⟫ * dist p o * dist q o := by
  have h : dist p q ^ 2 = dist p o ^ 2 + dist q o ^ 2 - 2 * ⟪p-o,q-o⟫ := by
    rw [dist_eq_norm, show p-q = (p-o)-(q-o) by abel, norm_sub_sq_real,
      ← dist_eq_norm, ← dist_eq_norm]
    ring
  have hx : 0 < dist p o := by linarith
  have hy : 0 < dist q o := by linarith
  rw [h, dirAt, dirAt, real_inner_smul_left, real_inner_smul_right]
  field_simp

lemma small_dot {o p q : E3} (hp : 0.948 ≤ dist p o) (hq : 0.948 ≤ dist q o) :
    small (dist p o) (dist q o) (dist p q ^ 2) ↔ 0.544639 < ⟪dirAt o p,dirAt o q⟫ := by
  have hx : 0 < dist p o := by linarith
  have hy : 0 < dist q o := by linarith
  rw [small, dc hp hq, sub_lt_sub_iff_left, mul_lt_mul_iff_left₀ hy,
    mul_lt_mul_iff_left₀ hx, mul_lt_mul_iff_right₀ (by norm_num : (0:ℝ) < 2)]

lemma dc_bound {x y : ℝ} (hx : 0.948 ≤ x ∧ x ≤ 1.017)
    (hy : 0.948 ≤ y ∧ y ≤ 1.017) :
    x^2 + y^2 - 2 * 0.6 * x * y < 0.91^2 := by
  have a := mul_nonneg (sub_nonneg.mpr hx.2)
    (show 0 ≤ 1.017 + x - 2*0.6*y by linarith [hx.1, hy.2])
  have b := mul_nonneg (sub_nonneg.mpr hy.2)
    (show 0 ≤ 1.017 + y - 2*0.6*1.017 by linarith [hy.1])
  linarith only [a,b]

lemma dot6 {o p q : E3} (hp : 0.948 ≤ dist p o ∧ dist p o ≤ 1.017)
    (hq : 0.948 ≤ dist q o ∧ dist q o ≤ 1.017) (hs : 0.91 < dist p q) :
    ⟪dirAt o p,dirAt o q⟫ ≤ 0.6 := by
  have hx : 0 < dist p o := by linarith [hp.1]
  have hy : 0 < dist q o := by linarith [hq.1]
  by_contra! h
  have hu := mul_lt_mul_of_pos_right (mul_lt_mul_of_pos_right
    (mul_lt_mul_of_pos_left h (by norm_num : (0:ℝ) < 2)) hx) hy
  have hr := (sq_lt_sq₀ (by norm_num) dist_nonneg).mpr hs
  linarith only [hr,dc hp.1 hq.1,dc_bound hp hq,hu]

theorem pack18 (o : E3) (x : Fin N → E3) (I : Finset (Fin N))
    (hb : ∀ i ∈ I, 0.948 ≤ dist (x i) o ∧ dist (x i) o ≤ 1.017)
    (hs : ∀ i ∈ I, ∀ n ∈ I, i ≠ n → 0.91 < dist (x i) (x n)) :
    I.card ≤ 18 :=
  cap18 (fun i => dirAt o (x i)) I (fun i hi => unitAt (hb i hi).1)
    (fun i hi j hj h => dot6 (hb i hi) (hb j hj) (hs i hi j hj h))

theorem packColor (o : E3) (x : Fin N → E3) (I : Finset (Fin N))
    (hb : ∀ i ∈ I, 0.948 ≤ dist (x i) o ∧ dist (x i) o ≤ 1.017)
    (hs : ∀ i ∈ I, ∀ n ∈ I, i ≠ n → 0.91 < dist (x i) (x n)) :
    ∃ c : Fin N → Fin 6, ∀ i ∈ I, ∀ j ∈ I, i ≠ j ∧
      small (dist (x i) o) (dist (x j) o) (dist (x i) (x j) ^ 2) → c i ≠ c j := by
  obtain ⟨c,hc⟩ := color6 (fun i => dirAt o (x i)) I (fun i hi => unitAt (hb i hi).1)
    (fun i hi j hj h => dot6 (hb i hi) (hb j hj) (hs i hi j hj h))
  exact ⟨c,fun i hi j hj h => hc i hi j hj h.1 ((small_dot (hb i hi).1 (hb j hj).1).mp h.2)⟩

theorem pack14 (o : E3) (x : Fin N → E3) (I : Finset (Fin N))
    (hb : ∀ i ∈ I, 0.948 ≤ dist (x i) o ∧ dist (x i) o ≤ 1.017)
    (hs : ∀ i ∈ I, ∀ j ∈ I, i ≠ j → ¬ (conflict (dist (x i) o) (dist (x j) o)
      (dist (x i) (x j) ^ 2) ∧ ¬ 1.42 < dist (x i) (x j))) :
    I.card ≤ 14 := by
  refine cap14 (fun i => dirAt o (x i)) I (fun i hi => unitAt (hb i hi).1) ?_
  intro i hi j hj hij
  have hp := hb i hi
  have hq := hb j hj
  by_contra! hh
  have hh' := (small_dot hp.1 hq.1).mpr (lt_trans (by norm_num) hh)
  apply hs i hi j hj hij ⟨Or.inl hh', ?_⟩
  intro hr
  have hz := (sq_lt_sq₀ (by norm_num) dist_nonneg).mpr hr
  unfold small at hh'
  have h0 : dist (x i) o * dist (x j) o ≤ (1.017:ℝ)^2 := by
    rw [sq]; exact mul_le_mul hp.2 hq.2 dist_nonneg (by norm_num)
  linarith only [dc_bound hp hq, h0, hh', hz]

theorem pack10 (hT : TenDirections) (o : E3) (x : Fin N → E3) (I : Finset (Fin N))
    (hb : ∀ i ∈ I, 0.948 ≤ dist (x i) o ∧ dist (x i) o ≤ 1.017)
    (hs : ∀ i ∈ I, ∀ j ∈ I, i ≠ j → ¬ conflict (dist (x i) o) (dist (x j) o)
      (dist (x i) (x j) ^ 2)) : I.card ≤ 10 := by
  by_contra! h
  obtain ⟨f,hf,hm⟩ := pick I h
  refine hT (fun i => dirAt o (x (f i))) (fun i => unitAt (hb _ (hm i)).1) ?_
  intro i j hij
  have hp := (hb _ (hm i)).1
  have hq := (hb _ (hm j)).1
  have hc := hs _ (hm i) _ (hm j) (hf.ne hij)
  have hu := le_of_not_gt (fun ht => hc (Or.inl ((small_dot hp hq).mpr ht)))
  have hx : 0 < dist (x (f i)) o := by linarith
  have hy : 0 < dist (x (f j)) o := by linarith
  let v := ⟪dirAt o (x (f i)),dirAt o (x (f j))⟫
  change nearT v ∨ farT v
  change v ≤ 0.544639 at hu
  unfold nearT farT
  by_cases hn : 0.453991 ≤ v
  · left; constructor <;> linarith
  by_cases hf' : v ≤ -0.104529
  · right; linarith
  exfalso
  apply hc
  right
  rw [wide, dc hp hq]
  have ht (a b : ℝ) (h : a < b) := mul_lt_mul_of_pos_right
    (mul_lt_mul_of_pos_right (mul_lt_mul_of_pos_left h (by norm_num : (0:ℝ) < 2)) hx) hy
  exact ⟨sub_lt_sub_left (ht _ _ (lt_of_not_ge hn)) _,
    by dsimp [v] at *; linarith only [ht _ _ (lt_of_not_ge hf')]⟩

#print axioms pack18
#print axioms packColor
#print axioms pack14
#print axioms pack10
end WC
end
