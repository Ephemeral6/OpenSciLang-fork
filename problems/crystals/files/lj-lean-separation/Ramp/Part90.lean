import Ramp.Core
import Ramp.State8
import Ramp.State9

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run90 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1803 a90 b90 c90 d90 = true := by decide +kernel
theorem link90 : adv wBall S 10 a90 b90 = (a91, b91) ∧
    adv wBall P 10 a90 c90 = (a91, c91) ∧
    adv wBall Nn 10 a90 d90 = (a91, d91) := by decide +kernel

end Ramp.Cert
