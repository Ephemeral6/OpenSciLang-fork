import Rows
import Spectral
open LJ LJ.Shell Finset
namespace WC

set_option maxHeartbeats 3000000 in
theorem rows96_good : ∀ r ∈ rows96, Good r.layer ∧ 0 ≤ r.w := by
  intro r hr
  simp only [rows96, List.mem_cons, List.not_mem_nil, or_false] at hr
  rcases hr with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl <;>
    constructor
  all_goals try apply Good.mk
  all_goals norm_num [LayerData.layer, Layer.A, Layer.M, Layer.Z, Layer.s, Layer.k, max_def]

theorem cost96 :
    ((orig (0 :: 0 :: poly96) 0 : ℝ) / (2 * den96)) +
       (10 * (rows96.map (fun r => (r.w:ℝ))).sum / 2^50) / 2 ≤ 9.109469743212 := by
  rw [value96]
  norm_num [den96,rows96]

#print axioms rows96_good
#print axioms cost96
end WC
