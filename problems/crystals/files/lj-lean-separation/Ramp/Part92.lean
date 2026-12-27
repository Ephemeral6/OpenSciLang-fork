import Ramp.Core
import Ramp.State8
import Ramp.State9

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run92 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1843 a92 b92 c92 d92 = true := by decide +kernel
theorem link92 : adv wBall S 10 a92 b92 = (a93, b93) ∧
    adv wBall P 10 a92 c92 = (a93, c93) ∧
    adv wBall Nn 10 a92 d92 = (a93, d93) := by decide +kernel

end Ramp.Cert
