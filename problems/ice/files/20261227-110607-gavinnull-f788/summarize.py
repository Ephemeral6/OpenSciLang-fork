import json, glob
for f in sorted(glob.glob('out/*.json')):
    d = json.load(open(f))
    st = d['steps']
    kinds = [s['kind'][:4] for s in st]
    last = st[-1]['t'] if st else 0
    print(f, 'start', round(d['e_start_relaxed'], 4), 'final', round(d['e_final'], 4), 'tries', d['tries'],
          'accepted', len(st), 'cycles', kinds.count('cycl'), 'paths', kinds.count('path'), 'last accept t', last, 'core', d['core'], 'Oshift', round(d['o_shift_max'], 3))
