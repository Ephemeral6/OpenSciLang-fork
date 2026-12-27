import Ramp.Core
import Ramp.State4
import Ramp.State5

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run55 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1103 a55 b55 c55 d55 = true := by decide +kernel
theorem link55 : adv wBall S 10 a55 b55 = (a56, b56) ∧
    adv wBall P 10 a55 c55 = (a56, c56) ∧
    adv wBall Nn 10 a55 d55 = (a56, d56) := by decide +kernel

end Ramp.Cert
