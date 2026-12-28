import sys, os
import numpy as np
sys.path.insert(0, '.')
import hcpv as H

aw, hw = 0.971273859360120079, 0.792930158304216437
print(f'R={H.R0} w={H.W0} sharp={bool(os.environ.get("HCPV_SHARP"))}')
if not os.environ.get('HCPV_SHARP'):
    (a, h), e, g = H.ref()
    print(f'own optimum a={a:.10f} h={h:.10f} e*={e:.11f}')
    print(f'at lj-hcp-waves a,h: e={H.energy(aw, hw):.11f} (record -8.611070459371386)')
hm = H.Harm(aw, hw)
for k in (1e-2, 1e-3):
    print(f'p={k:g} e_x: ratio {hm.ratio([k, 0, 0])[0]:.6f}')
print('zero class min:', round(hm.zero_class()[0][0], 4))
