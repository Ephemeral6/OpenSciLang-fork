import Ramp.Core
import Ramp.State4
import Ramp.State5

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run58 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1163 a58 b58 c58 d58 = true := by decide +kernel
theorem link58 : adv wBall S 10 a58 b58 = (a59, b59) ∧
    adv wBall P 10 a58 c58 = (a59, c59) ∧
    adv wBall Nn 10 a58 d58 = (a59, d59) := by decide +kernel

end Ramp.Cert
