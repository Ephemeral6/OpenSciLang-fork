"""Compare the density-VS trade-off ratio of the body tide (tide_vs.json, this record) with
that of nine Stoneley modes (kern_*.json from record 20261227-013009-gavinnull-9748).

a(d) = [sum of density response over 0-d km] / [sum of VS response over 0-d km]
     = VS change (in %) that reproduces the first-order signal of +1 % density in 0-d km.
Usage: python compare.py tide_vs.json KERNDIR > compare_out.txt
"""
import sys, json, os

tide = json.load(open(sys.argv[1]))
kd = sys.argv[2]
H = tide['H']
K = tide['kern']['0.001']
K4 = tide['kern']['0.0001']
modes = ['1S11', '1S12', '1S13', '1S14', '2S15', '2S16', '2S17', '2S25', '3S26']
D = [100, 191, 391]
n = {d: H.index(d) for d in D}            # number of sublayers in 0-d
LP = {100: 0.49, 191: 0.3168, 391: 0.32}  # 9748: LP-optimal same-layer VS (%), no topography; 391 rounded from 0.3207
LS = {191: 0.3248}                        # 9748: least-squares value at 191 km


def s(lst, d):
    return sum(lst[:n[d]])


print('== 1. Controls')
print('base h2 %.10f k2 %.10f' % (tide['base']['h2'], tide['base']['k2']))
mx = 0.0
for p in ('rho', 'vs', 'vp'):
    for x in ('h2', 'k2'):
        for a, b in zip(K[p][x], K4[p][x]):
            mx = max(mx, abs(a - b)/max(abs(a), 1e-30) if abs(a) > 1e-6 else 0.0)
print('max relative difference eps=1e-3 vs 1e-4 (entries with |K|>1e-6): %.2e' % mx)
for x in ('h2', 'k2'):
    rec = s(K['rho'][x], 100) - 0.5*s(K['vs'][x], 100) - 0.5*s(K['vp'][x], 100)
    print('%s 0-100 km fixed-moduli density: K_rho - (K_VS+K_VP)/2 = %.9f ; direct re-solve = %.9f'
          % (x, rec, K['rho_modfix_0_100'][x]))
print('published by 2a0b (kernel_moduli_fixed_summary.json, eps=1e-3): h2 0.007490561734, k2 0.003606063513')
print('h2 0-100 km fixed-velocity density, sum of sublayers: %.9f (2a0b: -0.020131051)' % s(K['rho']['h2'], 100))
print('signs: VS kernel of k2 all negative:', all(v < 0 for v in K['vs']['k2']),
      '; VP kernel of k2 all negative:', all(v < 0 for v in K['vp']['k2']))

print('\n== 2. Sublayer kernels (per unit fractional change, integrated over sublayer)')
print('%-9s' % 'h km' + ''.join('%11s' % c for c in ('rho h2', 'VS h2', 'VP h2', 'rho k2', 'VS k2', 'VP k2')))
for i in range(len(H) - 1):
    print('%-9s' % ('%d-%d' % (H[i], H[i+1])) + ''.join('%11.6f' % K[p][x][i]
          for x in ('h2', 'k2') for p in ('rho', 'vs', 'vp')))

print('\n== 3. Trade-off ratio a(d) = (VS %% equivalent to +1 %% density in 0-d km)')
print('%-8s' % 'obs' + ''.join('%14s' % ('d=%d s=%s' % (d, sd)) for d in D for sd in ('0', '2')))
for x in ('h2', 'k2'):
    a = [s(K['rho'][x], d)/s(K['vs'][x], d) for d in D]
    print('%-8s' % ('tide ' + x) + ''.join('%14.4f%14s' % (v, '-') for v in a))
allr = {d: {'0': [], '2': []} for d in D}
for m in modes:
    j = json.load(open(os.path.join(kd, 'kern_%s.json' % m)))
    row = []
    for d in D:
        for sd in ('0', '2'):
            r = s(j['B' + sd], d)/s(j['S' + sd], d)
            allr[d][sd].append(r)
            row.append(r)
    print('%-8s' % m + ''.join('%14.4f' % v for v in row))
for d in D:
    for sd in ('0', '2'):
        v = allr[d][sd]
        print('Stoneley d=%d s=%s: min %.4f max %.4f' % (d, sd, min(v), max(v)))
print('9748 joint fit (s=2-10, SP12RTS mask, 220 coefficients): LP', LP, 'LSQ', LS)

print('\n== 4. Tidal signal of the 9748 substitutes (first order and finite amplitude)')
for d in D:
    for x, ix in (('h2', 0), ('k2', 1)):
        rho = s(K['rho'][x], d)*0.01
        for lab, a in (('LP', LP.get(d)), ('LSQ', LS.get(d))):
            if a is None:
                continue
            vs = s(K['vs'][x], d)*a/100
            print('d=%d %s %s VS +%.4f%%: dX(rho+1%%)=%.4e dX(VS)=%.4e  retained (rho+1%%, VS-%.4f%%) = %.3f'
                  % (d, x, lab, a, rho, vs, a, (rho - vs)/rho))
    b = tide['block'][str(d)]
    for key, val in b.items():
        print('   finite d=%d %-16s dh2=%.4e dk2=%.4e' % (d, key, val[0], val[1]))
print('\n== 5. Identity a = 1/2 + (R_mod + P/2)/S, R_mod = R - S/2 - P/2 (density at fixed moduli)')
for d in D:
    for x in ('h2', 'k2'):
        R, S, P = (s(K[p][x], d) for p in ('rho', 'vs', 'vp'))
        print('d=%d tide %s: R=%.6f S=%.6f P=%.6f R_mod=%.6f (R_mod+P/2)/S=%.4f'
              % (d, x, R, S, P, R - S/2 - P/2, (R - S/2)/S))
    for m in ('1S11', '2S25', '3S26'):
        j = json.load(open(os.path.join(kd, 'kern_%s.json' % m)))
        R, S, P = (s(j[k], d) for k in ('B2', 'S2', 'P2'))
        print('d=%d %s s=2: R=%.4f S=%.4f P=%.4f R_mod=%.4f (R_mod+P/2)/S=%.4f'
              % (d, m, R, S, P, R - S/2 - P/2, (R - S/2)/S))

print('\n== 6. 0-25 km VP substitute of 9748 (no topography), tidal signal')
# 0-25 km VP substitute of 9748 (no topography): +0.89 % (191 km), +2.73 % (391 km)
for d, a in ((191, 0.89), (391, 2.73)):
    for x in ('h2', 'k2'):
        rho = s(K['rho'][x], d)*0.01
        vp = K['vp'][x][0]*a/100
        print('d=%d %s: 0-25 km VP +%.2f%% gives %.3e = %.4f of the +1%% density signal %.3e'
              % (d, x, a, vp, vp/rho, rho))
