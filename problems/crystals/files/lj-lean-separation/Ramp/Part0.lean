import Ramp.Bench
import Ramp.Core
import Ramp.Start
import Ramp.State0

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem link0 : adv wBall S 10 a0 b0 = (a1, b1) ∧
    adv wBall P 10 a0 c0 = (a1, c1) ∧
    adv wBall Nn 10 a0 d0 = (a1, d1) := by decide +kernel

end Ramp.Cert
