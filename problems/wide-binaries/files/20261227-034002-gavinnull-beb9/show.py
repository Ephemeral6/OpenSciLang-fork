"""Print the single-eta grid of apply.py next to the direct per-sample sums of kernel.py (check 4).
Usage: python show.py RESULT.json KERNEL_JSON_DIR"""
import sys, json
r = json.load(open(sys.argv[1]))
for k, d in r['eta_grid'].items():
    kj = json.load(open(f'{sys.argv[2]}/{k}.json'))['direct']
    for e, v in d.items():
        dj = kj[e]
        print(k, 'eta', e, 'retain %.5f (direct %.5f)' % (v['retain_abs'], dj['retain_sum']),
              'P1 %.5f (direct %.5f)' % (v['P1'], dj['P1']), 'P12 %.6f (direct %.6f)' % (v['P12'], dj['P12']),
              'dP1 %+.4f dP12 %+.4f' % (v['dP1'], v['dP12']),
              'medx %.4f/%.4f' % (v['medx'], v['medx_base']), 'med u %.4f/%.4f' % (v['med'], v['med_base']))
