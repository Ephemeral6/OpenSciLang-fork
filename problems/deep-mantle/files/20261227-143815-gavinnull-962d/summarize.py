import json, glob, sys
rows = []
for fn in sorted(glob.glob(sys.argv[1] + '/*.json')):
    r = json.load(open(fn))
    rows.append(r)
print('%-5s %-8s %3s %10s %5s %6s | %-3s %9s %9s %9s %9s %7s %7s' % ('mode', 'variant', 'h', 'f_uHz', 'Efr', 'ovmin', 'm', 'I(-100,0)', 'I(0-100)', 'I(100-391)', 'I(0-391)', 'w100', 'w50'))
for r in rows:
    for m in ('fd', 'hf'):
        d = r[m]
        print('%-5s %-8s %3g %10.3f %5.3f %6.3f | %-3s %9.3f %9.3f %9.3f %9.3f %7.4f %7.4f' % (
            r['label'], r['variant'], r['hfine'], r['f_uHz'], r['cmb_energy_frac'], r['overlap_min'], m,
            d['h-100_0'], d['h0_100'], d['h100_391'], d['h0_391'], d['w100'], d['w50']))
print()
print('HF profile (uHz per 100% over bin), hfine=5:')
for r in rows:
    if r['hfine'] == 5:
        print(r['label'], r['variant'], ' '.join('%g-%g:%.2f' % tuple(p) for p in r['hf_profile']))
print()
for r in rows:
    if r['hfine'] == 10 and r['variant'] == 'full':
        print(r['label'], 'other modes in +-3% window (uHz):', ['%.2f' % x for x in r['others_in_window_uHz']])
