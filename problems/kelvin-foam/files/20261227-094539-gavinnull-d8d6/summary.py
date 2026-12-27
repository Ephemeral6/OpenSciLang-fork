# Summarise pd.py outputs: flat S, comparison with the curved catalog (cost_extrapolated),
# ranking, jitter repeats, singular values of the stretch G.
import json, csv, glob, sys, os
import numpy as np

d = sys.argv[1] if len(sys.argv) > 1 else '.'
cat = {r['id']: r for r in csv.DictReader(open(os.path.join(d, 'data/tcp_foam_catalog.csv')))}
names = ['Phys27', 'Phys26', 'Phys25', 'E11', 'N53', 'N54', 'E09', 'E06', 'Phys18', 'N51', 'Phys20',
         'N40', 'Phys14', 'Phys12', 'N02']
rows = []
for nm in names:
    r = json.load(open(os.path.join(d, 'out/n20_%s.json' % nm)))
    G = np.array(r['G'])
    sv = np.linalg.svd(G, compute_uv=False)
    reps = []
    for f in sorted(glob.glob(os.path.join(d, 'out/n20_%s-j*.json' % nm))):
        rj = json.load(open(f))
        ok = rj['vol_rel_spread'] < 1e-10 and rj['faces_match'] and rj['valid125']
        reps.append('%s:%s' % (os.path.basename(f)[len('n20_%s-' % nm):-5], '%.13f' % rj['S'] if ok else 'FAILED(start not solvable)'))
    cur = float(cat['n20:' + nm]['cost_extrapolated'])
    rows.append((nm, cat['n20:' + nm]['phase'], r['n'], r['S'], r['S_hull'], cur, sv / sv.max(), r['faces_match'],
                 r['nbrs_match_catalog'], r['valid125'], r['vol_rel_spread'], reps))
A15 = rows[0][3]
print('%-7s %-22s %3s %-16s %-10s %-9s %-9s %-26s %s' % ('name', 'phase', 'n', 'S_flat', 'S-S_A15', 'curved', 'flat-cur', 'G sing. ratios', 'checks'))
for nm, ph, n, S, Sh, cur, sv, fm, nb, va, vs, reps in rows:
    print('%-7s %-22s %3d %.13f %.3e %.6f %.6f %-26s faces=%s nbrs_cat=%s valid=%s volspread=%.1e |S-S_hull|=%.1e'
          % (nm, ph[:22], n, S, S - A15, cur, S - cur, ' '.join('%.8f' % x for x in sorted(sv, reverse=True)), fm, nb, va, vs, abs(S - Sh)))
    if reps:
        print('        jitter restarts: ' + ', '.join(reps))
fl = [r[0] for r in sorted(rows, key=lambda r: r[3])]
cu = [r[0] for r in sorted(rows, key=lambda r: r[5])]
print('flat order  :', ' < '.join(fl))
print('curved order:', ' < '.join(cu))
print('positions differing:', [(i, a, b) for i, (a, b) in enumerate(zip(fl, cu)) if a != b])
S12 = {r[0]: r[3] for r in rows}
print('S(Phys12)-S(Phys14) = %.3e' % (S12['Phys12'] - S12['Phys14']))
for k in ('kelvin', 'n20_Phys18-nostretch'):
    r = json.load(open(os.path.join(d, 'out/%s.json' % k)))
    print('%s S=%.13f' % (k, r['S']))
