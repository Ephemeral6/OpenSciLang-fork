# Classify entries flagged by codscan.py (|V_rep/V_calc-1|>1%): fetch each CIF from
# the given COD mirror base and report whether it carries a COD comment/changelog
# entry about changing a _cell_length_* / _cell_angle_* value, and whether the
# reported volume matches the original volume field.
# Usage: python -I classify.py FLAGGED_CSV CIF_BASE_URL CIFDIR LISTED_IDS_COMMA
import sys, csv, re, os, time, urllib.request
flag, base, cdir, listed = sys.argv[1], sys.argv[2], sys.argv[3], set(sys.argv[4].split(','))
os.makedirs(cdir, exist_ok=True)
def fetch(cid):
    p = os.path.join(cdir, cid + '.cif')
    if not os.path.exists(p) or os.path.getsize(p) == 0:
        for i in range(8):
            try:
                open(p, 'wb').write(urllib.request.urlopen('%s/%s.cif' % (base, cid), timeout=200).read()); break
            except Exception as e:
                print('retry', cid, e, file=sys.stderr); time.sleep(10)
    return open(p, encoding='utf8', errors='replace').read()
rows = list(csv.DictReader(open(flag)))
pat = re.compile(r"(_cell_(?:length|angle)_\w+[^;]{0,200}?(?:chang|correct)|(?:chang|correct)\w*[^;]{0,200}?_cell_(?:length|angle)_\w+|parameter of the unit cell has been changed)", re.I | re.S)
n_cmt = 0
print('file,ratio,listed,cell_edit_comment,orig_vol,orig_over_calc,sg,comment_snippet')
for r in rows:
    t = fetch(r['file'])
    m = pat.search(t)
    o = re.search(r'^_cod_original_cell_volume\s+([0-9.]+)', t, re.M)
    ov = float(o.group(1)) if o else None
    snip = ' '.join(m.group(0).split())[:160].replace(',', ';') if m else ''
    n_cmt += bool(m)
    print('%s,%s,%s,%s,%s,%s,%s,%s' % (r['file'], r['ratio'], r['file'] in listed, bool(m), ov,
          '%.5f' % (ov / float(r['vcalc'])) if ov else '', r['sg'].replace(',', ';'), snip))
print('# flagged', len(rows), 'with cell-edit comment', n_cmt, 'listed found', len(listed & {r['file'] for r in rows}), file=sys.stderr)
