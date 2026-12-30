import json, sys
keys = ('x0', 'lam_min_G0_lower', 'eig_q2', 'q2_rad_frob', 'q2_negdef', 'E3', 'E6', 'RF', 'frob_q3', 'frob_q4',
        'K5', 'C5', 'sphere_boxes', 'sphere_depth', 'sphere_fail', 'LOCAL_LEMMA_OK')
for line in open(sys.argv[1]):
    if line.startswith('{'):
        d = json.loads(line)
        print({k: d[k] for k in keys})
    else:
        print(line.rstrip())
