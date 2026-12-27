import Ramp.Core
import Ramp.State2
import Ramp.State3

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run39 : Ramp.check dBall sShell sP sP wBall S P Nn 10 783 a39 b39 c39 d39 = true := by decide +kernel
theorem link39 : adv wBall S 10 a39 b39 = (a40, b40) ∧
    adv wBall P 10 a39 c39 = (a40, c40) ∧
    adv wBall Nn 10 a39 d39 = (a40, d40) := by decide +kernel


end Ramp.Cert
