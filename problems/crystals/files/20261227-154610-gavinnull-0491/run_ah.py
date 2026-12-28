"""Long-wave ratio Q/G along e_x at several reference (a, h); run with and without
HCPV_SHARP=1 HCPV_R=14 HCPV_W=1e-6 (sharp cutoff at 14, no tail)."""
import sys
sys.path.insert(0, '.')
import hcpv as H

for name, a, h in [('lj-hcp-waves reference', 0.971273859360120079, 0.792930158304216437),
                   ('rc=28 values quoted in the record text', 0.9712754, 0.7929312),
                   ('rc=14 optimum printed in hcp_harm-output.txt', 0.971284928, 0.792939097)]:
    hm = H.Harm(a, h)
    r = [hm.ratio([k, 0, 0])[0] for k in (1e-2, 1e-3)]
    print(f'R={H.R0} sharp={H.OMG.any() == False}  {name}: a={a} h={h}  p=1e-2 e_x {r[0]:.6f}  p=1e-3 e_x {r[1]:.6f}')
