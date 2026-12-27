import Mathlib.Data.Int.Init
namespace LJ

def add : List ℤ → List ℤ → List ℤ
  | [], q => q
  | p, [] => p
  | a :: p, b :: q => (a + b) :: add p q

def smul (c : ℤ) : List ℤ → List ℤ
  | [] => []
  | a :: p => (c * a) :: smul c p

def mul : List ℤ → List ℤ → List ℤ
  | [], _ => []
  | a :: p, q => add (smul a q) (0 :: mul p q)

end LJ
