# Figure: Q(alpha) for three reference-model variants and the 2S25 s=2 shear kernel. Run in a directory holding vbg_*_summary.json and kern_*.json.
import sys, json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
runs = [('ti', 'TI PREM + dispersion', '#1f4e9c', '-'), ('8_25', 'isotropic PREM + dispersion', '#c2571a', '--'), ('nodisp', 'isotropic PREM, no dispersion', '#6b6b6b', ':')]
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
al = np.linspace(0, 0.5, 51)
for key, lab, col, ls in runs:
    s = json.load(open(f'vbg_{key}_summary.json'))
    ax[0].plot(al, 0.005772 + al * s['slope_Q'], color=col, ls=ls, label=f"Q, {lab}: zero {s['stoneley-depth']['alpha_Q0']:.3f}")
ax[0].plot(al, 0.00577156 - 0.02336651 * al, color='k', lw=0.8, alpha=0.6, label='stoneley-depth README linear fit: zero 0.247')
ax[0].axhline(0, color='k', lw=0.5); ax[0].set_xlabel('alpha (fraction of SP12RTS -> TX2011 velocity change)'); ax[0].set_ylabel('Q = Delta_raised - Delta_fixed')
ax[0].legend(fontsize=7); ax[0].set_title('degree-2, equal weights, fixed denominators')
for key, lab, col, ls in runs:
    k = json.load(open(f'kern_{key}.json'))['2S25']
    h = np.array(k['r_km']) - 3480; o = np.argsort(h)
    ax[1].plot(np.array(k['Kb2'])[o] * 1e3, h[o], color=col, ls=ls, label=f"2S25 {lab}, f={k['f']:.2f} uHz")
ax[1].set_ylim(0, 1500); ax[1].set_xlabel('K_beta,2 (uHz per unit dlnVs_20 per km)'); ax[1].set_ylabel('height above CMB (km)')
ax[1].legend(fontsize=7); ax[1].set_title('2S25 shear-velocity kernel, s=2')
plt.tight_layout(); plt.savefig('crossover.png', dpi=110)
