# Scan the COD SQL table (via the public search CSV export) for entries whose
# reported cell volume disagrees with the volume computed from a,b,c,alpha,beta,gamma.
# Usage: python -I codscan.py BASE_URL OUT_PREFIX
#   BASE_URL e.g. https://qiserver.ugr.es/cod/result.php  (COD mirror) or
#                 https://www.crystallography.net/cod/result.php
import sys, csv, io, math, time, urllib.request, json
base, out = sys.argv[1], sys.argv[2]

def vol(a, b, c, al, be, ga):
    ca, cb, cg = (math.cos(math.radians(x)) for x in (al, be, ga))
    g = 1 - ca*ca - cb*cb - cg*cg + 2*ca*cb*cg
    return a*b*c*math.sqrt(g) if g > 0 else float('nan')

def get(url):
    for i in range(10):
        try:
            return urllib.request.urlopen(url, timeout=300).read().decode('utf8', 'replace')
        except Exception as e:
            print('retry', i, url, e, file=sys.stderr, flush=True); time.sleep(15)
    raise RuntimeError(url)

edges = [0]
v = 0.0
while v < 1e6:
    step = 25 if v < 6000 else 200 if v < 20000 else 2000 if v < 100000 else 50000
    v += step; edges.append(v)
edges.append(1e12)
stats = dict(rows=0, bad_parse=0, nonpos=0, gt1pct=0, gt01pct=0, chunks=0)
seen = set()
with open(out + '_flagged.csv', 'w', newline='') as fo:
    w = csv.writer(fo)
    w.writerow(['file', 'a', 'b', 'c', 'alpha', 'beta', 'gamma', 'vol', 'vcalc', 'ratio', 'sg', 'svnrevision', 'date'])
    for lo, hi in zip(edges[:-1], edges[1:]):
        d = get('%s?format=csv&vmin=%r&vmax=%r' % (base, lo, hi))
        lines = [l for l in d.splitlines() if not l.startswith('#')]
        stats['chunks'] += 1
        n = 0
        for r in csv.DictReader(io.StringIO('\n'.join(lines))):
            if r['file'] in seen: continue
            seen.add(r['file']); n += 1
            stats['rows'] += 1
            try:
                p = [float(r[k]) for k in ('a', 'b', 'c', 'alpha', 'beta', 'gamma', 'vol')]
            except ValueError:
                stats['bad_parse'] += 1; continue
            vc = vol(*p[:6])
            if not (vc > 0 and p[6] > 0):
                stats['nonpos'] += 1; continue
            ratio = p[6] / vc
            if abs(ratio - 1) > 1e-3: stats['gt01pct'] += 1
            if abs(ratio - 1) > 1e-2:
                stats['gt1pct'] += 1
                w.writerow([r['file']] + [r[k] for k in ('a', 'b', 'c', 'alpha', 'beta', 'gamma', 'vol')] + ['%.4f' % vc, '%.6f' % ratio, r['sg'], r['svnrevision'], r['date']])
        fo.flush()
        print(lo, hi, n, stats['rows'], flush=True)
        time.sleep(0.5)
json.dump(stats, open(out + '_stats.json', 'w'), indent=1)
print(stats)
