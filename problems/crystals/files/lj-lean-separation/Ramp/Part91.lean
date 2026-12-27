import Ramp.Core
import Ramp.State8
import Ramp.State9

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run91 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1823 a91 b91 c91 d91 = true := by decide +kernel
theorem link91 : adv wBall S 10 a91 b91 = (a92, b92) ∧
    adv wBall P 10 a91 c91 = (a92, c92) ∧
    adv wBall Nn 10 a91 d91 = (a92, d92) := by decide +kernel

end Ramp.Cert
