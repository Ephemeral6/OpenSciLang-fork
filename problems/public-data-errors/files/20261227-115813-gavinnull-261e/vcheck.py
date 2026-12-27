# Independent check of COD cell-volume consistency for a list of COD IDs.
# Usage: python -I vcheck.py OUTDIR ID [ID ...]
import sys, os, re, math, time, urllib.request

def num(s):
    if s is None: return None
    m = re.match(r'^[-+]?[0-9.]+(?:[eE][-+]?\d+)?', s.strip().strip("'\""))
    return float(m.group(0)) if m else None

def vol(a, b, c, al, be, ga):
    ca, cb, cg = (math.cos(math.radians(x)) for x in (al, be, ga))
    return a*b*c*math.sqrt(1 - ca*ca - cb*cb - cg*cg + 2*ca*cb*cg)

def tags(txt):
    d = {}
    for m in re.finditer(r'^(_[A-Za-z0-9_\[\]\.]+)[ \t]+(\S[^\n]*)$', txt, re.M):
        d.setdefault(m.group(1).lower(), m.group(2).strip())
    return d

def comments(txt):
    out = []
    for m in re.finditer(r'^(_cod_\w*comments?)\s*\n;(.*?)\n;', txt, re.M | re.S):
        out.append((m.group(1), ' '.join(m.group(2).split())))
    # changelog loop: "<id> '<author>' <date>\n;<text>\n;"  (author not printed)
    for m in re.finditer(r"^(\d+)\s+'[^'\n]*'\s+(\S+)\s*\n;(.*?)\n;", txt, re.M | re.S):
        out.append(('changelog#%s %s' % (m.group(1), m.group(2)[:10]), ' '.join(m.group(3).split())))
    return out

def fetch(url, tries=20):
    for i in range(tries):
        try:
            return urllib.request.urlopen(url, timeout=120).read()
        except Exception as e:
            print('  retry', i, e, file=sys.stderr); time.sleep(20)
    raise RuntimeError('download failed: ' + url)

outdir = sys.argv[1]; os.makedirs(outdir, exist_ok=True)
for cid in sys.argv[2:]:
    p = os.path.join(outdir, cid + '.cif')
    if not os.path.exists(p):
        data = fetch('https://www.crystallography.net/cod/%s.cif' % cid)
        open(p, 'wb').write(data)
    txt = open(p, encoding='utf8', errors='replace').read()
    hdr = re.search(r'#\$Date: (.*?) \$', txt); rev = re.search(r'#\$Revision: (\d+)', txt)
    t = tags(txt)
    a, b, c = (num(t.get('_cell_length_' + k)) for k in 'abc')
    al, be, ga = (num(t.get('_cell_angle_' + k)) for k in ('alpha', 'beta', 'gamma'))
    V = num(t.get('_cell_volume')); Vo = num(t.get('_cod_original_cell_volume'))
    Vc = vol(a, b, c, al, be, ga)
    print('=== %s  svn-date %s rev %s' % (cid, hdr.group(1) if hdr else '?', rev.group(1) if rev else '?'))
    print('  cell a=%s b=%s c=%s al=%s be=%s ga=%s  sys=%s sg=%s' % (a, b, c, al, be, ga, t.get('_space_group_crystal_system') or t.get('_symmetry_cell_setting'), t.get('_symmetry_space_group_name_h-m') or t.get('_space_group_name_h-m_alt')))
    print('  V_rep=%s V_calc=%.3f ratio=%.5f  V_orig=%s  Vorig/Vcalc=%s' % (V, Vc, V/Vc, Vo, '%.5f' % (Vo/Vc) if Vo else '-'))
    for k in sorted(t):
        if k.startswith('_cod_original_cell') or k.startswith('_cell_measurement_temperature'):
            print('  %s %s' % (k, t[k]))
    # candidate: each subset of angles reset to 90
    best = []
    for mask in range(1, 8):
        ang = [al, be, ga]
        for i in range(3):
            if mask >> i & 1: ang[i] = 90.0
        if ang == [al, be, ga]: continue
        v = vol(a, b, c, *ang)
        best.append((abs(v/V - 1), 'angles->' + ','.join('%g' % x for x in ang), v))
    best.sort()
    if best: print('  best angle-reset candidate: %s V=%.3f reldiff=%.2e' % (best[0][1], best[0][2], best[0][0]))
    for k, cm in comments(txt):
        print('  %s: %s' % (k, cm[:900]))
