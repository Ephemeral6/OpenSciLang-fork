import Ramp.Core
import Ramp.State8
import Ramp.State9

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run94 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1883 a94 b94 c94 d94 = true := by decide +kernel

end Ramp.Cert
