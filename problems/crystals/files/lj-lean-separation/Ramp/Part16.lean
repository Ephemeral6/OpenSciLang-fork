import Ramp.Core
import Ramp.State0
import Ramp.State1

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run16 : Ramp.check dBall sShell sP sP wBall S P Nn 10 323 a16 b16 c16 d16 = true := by decide +kernel
theorem link16 : adv wBall S 10 a16 b16 = (a17, b17) ∧
    adv wBall P 10 a16 c16 = (a17, c17) ∧
    adv wBall Nn 10 a16 d16 = (a17, d17) := by decide +kernel

end Ramp.Cert
