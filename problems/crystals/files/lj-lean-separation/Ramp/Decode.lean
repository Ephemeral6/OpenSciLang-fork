import Ramp.Data

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

def decode : ℕ → ℕ → List (ℤ × ℤ)
  | 0, _ => []
  | k+1, n =>
    let a : ℤ := (n % 2^82 : ℕ)
    let b : ℤ := ((n >>> 82) % 2^82 : ℕ)
    (a - 2^81, b - 2^81) :: decode k (n >>> 164)

end Ramp.Cert
