import Quartic

namespace WC
open LJ LJ.Shell Finset
open scoped RealInnerProductSpace

/-- Radii in units of 10⁻⁴, multiplier in units of 2⁻⁵⁰. -/
structure LayerData where
  a : ℤ
  m : ℤ
  b : ℤ
  y : ℤ
  w : ℤ

noncomputable def LayerData.layer (r : LayerData) : Layer :=
  ⟨(r.a : ℝ) / 10000, (r.m : ℝ) / 10000, (r.b : ℝ) / 10000, (r.y : ℝ) / 10000⟩

noncomputable def Gsum (rows : List LayerData) (t : ℝ) : ℝ :=
  (rows.map (fun r => (r.w : ℝ) * r.layer.g t)).sum

/-- Exact integer rescaling of the layers of solution96.json. -/
def rows96 : List LayerData :=
  [⟨9600, 9730, 9950, 10170, 70909700073⟩,
   ⟨9580, 9730, 9950, 10170, 2039998663703⟩,
   ⟨9560, 9730, 9950, 10170, 487394684120⟩,
   ⟨9610, 9740, 9880, 10170, 691774152929⟩,
   ⟨9610, 9740, 9900, 10170, 289352130958⟩,
   ⟨9610, 9740, 9920, 10150, 355633800742⟩,
   ⟨9610, 9740, 9940, 10150, 833714966720⟩,
   ⟨9540, 9750, 9950, 10150, 1509882922486⟩,
   ⟨9540, 9750, 9950, 10170, 8725752350013⟩]

#print axioms rows96
#print axioms Gsum
end WC
