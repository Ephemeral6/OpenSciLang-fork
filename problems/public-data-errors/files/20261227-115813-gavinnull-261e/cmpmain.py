import csv, io, re, sys, math
d = open('main18.csv', encoding='utf8').read()
print([l for l in d.splitlines() if l.startswith('# Date')])
rows = list(csv.DictReader(io.StringIO('\n'.join(l for l in d.splitlines() if not l.startswith('#')))))
for r in rows:
    t = open('mirror/%s.cif' % r['file'], encoding='utf8', errors='replace').read()
    rev = re.search(r'Revision: (\d+)', t).group(1)
    def g(tag):
        return re.search(r'^' + tag + r'\s+(\S+)', t, re.M).group(1).split('(')[0]
    same = all(abs(float(r[k]) - float(g(tag))) < 1e-9 for k, tag in (('a', '_cell_length_a'), ('b', '_cell_length_b'), ('c', '_cell_length_c'), ('alpha', '_cell_angle_alpha'), ('beta', '_cell_angle_beta'), ('gamma', '_cell_angle_gamma'), ('vol', '_cell_volume')))
    print(r['file'], 'main_svnrev', r['svnrevision'], 'mirror_cif_rev', rev, 'main_vol', r['vol'], 'cell+vol identical to mirror CIF:', same)
print(len(rows))
