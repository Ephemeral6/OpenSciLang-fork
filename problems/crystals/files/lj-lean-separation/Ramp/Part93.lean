import Ramp.Core
import Ramp.State8
import Ramp.State9

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run93 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1863 a93 b93 c93 d93 = true := by decide +kernel
theorem link93 : adv wBall S 10 a93 b93 = (a94, b94) ∧
    adv wBall P 10 a93 c93 = (a94, c94) ∧
    adv wBall Nn 10 a93 d93 = (a94, d94) := by decide +kernel

end Ramp.Cert
