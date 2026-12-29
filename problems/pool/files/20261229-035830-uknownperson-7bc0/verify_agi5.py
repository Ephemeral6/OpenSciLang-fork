"""Independent pure-stdlib verification of Hartl et al. (2026) AGI5 claims (legacy-dfb272cc4a6f).

Reads directly from the official PANGAEA archives (GI5_vector_files.zip,
vanishing_glaciers.geojson, GI_3_2026.zip) and performs NO execution of author code.
"""
from collections import defaultdict
from fractions import Fraction as F
import json
import math
import os
import statistics
import struct
import sys
import zipfile


def check(cond, msg):
    if not cond:
        raise ValueError(msg)


# ---------------------------------------------------------------------------
# Pure-stdlib DBF & SHP reader (sufficient for GI_3_2026 polygon shapefiles)
# ---------------------------------------------------------------------------
def read_dbf_bytes(data):
    nrec = struct.unpack('<I', data[4:8])[0]
    hlen = struct.unpack('<H', data[8:10])[0]
    rlen = struct.unpack('<H', data[10:12])[0]
    fields = []
    pos = 32
    while data[pos] != 0x0D:
        name = data[pos:pos + 11].split(b'\x00', 1)[0].decode('latin1').strip()
        ftype = chr(data[pos + 11])
        flen = data[pos + 16]
        fields.append((name, ftype, flen))
        pos += 32
    rows = []
    off = hlen
    for _ in range(nrec):
        rec = data[off:off + rlen]
        off += rlen
        if rec[0:1] == b'*':
            continue
        row = {}
        c = 1
        for name, ftype, flen in fields:
            raw = rec[c:c + flen].decode('latin1').strip()
            c += flen
            if ftype in ('N', 'F'):
                if raw == '':
                    row[name] = None
                else:
                    try:
                        v = float(raw)
                        row[name] = int(v) if v.is_integer() and '.' not in raw else v
                    except ValueError:
                        row[name] = raw
            else:
                row[name] = raw
        rows.append(row)
    return [f[0] for f in fields], rows


def read_shp_polygons(data):
    """Returns list of list-of-rings (each ring is list of (x, y) tuples)."""
    pos = 100
    n = len(data)
    geoms = []
    while pos < n:
        rnum, clen = struct.unpack('>II', data[pos:pos + 8])
        pos += 8
        rec = data[pos:pos + clen * 2]
        pos += clen * 2
        stype = struct.unpack('<I', rec[0:4])[0]
        if stype == 0:
            geoms.append([])
            continue
        # Polygon (5), PolygonZ (15), PolygonM (25)
        nparts, npts = struct.unpack('<II', rec[36:44])
        parts = list(struct.unpack(f'<{nparts}I', rec[44:44 + 4 * nparts]))
        pts_off = 44 + 4 * nparts
        pts = [struct.unpack('<dd', rec[pts_off + 16 * i:pts_off + 16 * i + 16]) for i in range(npts)]
        rings = []
        for i in range(nparts):
            a = parts[i]
            b = parts[i + 1] if i + 1 < nparts else npts
            rings.append(pts[a:b])
        geoms.append(rings)
    return geoms


def shoelace_signed_area(ring):
    s = 0.0
    n = len(ring)
    if n < 3:
        return 0.0
    x0, y0 = ring[0]
    for i in range(1, n - 1):
        x1, y1 = ring[i]
        x2, y2 = ring[i + 1]
        s += (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0)
    return 0.5 * s


def rings_area(rings):
    # ESRI shapefile rule: outer rings are clockwise (negative signed area),
    # holes are counter-clockwise (positive signed area). Use sum(-shoelace).
    total = 0.0
    for r in rings:
        total += -shoelace_signed_area(r)
    return abs(total)


# ---------------------------------------------------------------------------
# Bessel 1841 Transverse Mercator inverse (MGI GK) -> EPSG:31287 (Austria LCC)
# ---------------------------------------------------------------------------
BESSEL_A = 6377397.155
BESSEL_F = 1.0 / 299.1528128
BESSEL_E2 = 2 * BESSEL_F - BESSEL_F * BESSEL_F

# EPSG:31287 Austria Lambert (Bessel 1841, 2SP: 46, 49, lat0=47.5, lon0=13.333333..., FE=400000, FN=400000)
def mgi_tm_inv(x, y, lon0_deg):
    a = BESSEL_A
    e2 = BESSEL_E2
    e4 = e2 * e2
    e6 = e4 * e2
    e1 = (1.0 - math.sqrt(1.0 - e2)) / (1.0 + math.sqrt(1.0 - e2))
    mu = y / (a * (1.0 - e2 / 4.0 - 3.0 * e4 / 64.0 - 5.0 * e6 / 256.0))
    phi1 = (mu
            + (3.0 * e1 / 2.0 - 27.0 * e1 ** 3 / 32.0) * math.sin(2.0 * mu)
            + (21.0 * e1 ** 2 / 16.0 - 55.0 * e1 ** 4 / 32.0) * math.sin(4.0 * mu)
            + (151.0 * e1 ** 3 / 96.0) * math.sin(6.0 * mu)
            + (1097.0 * e1 ** 4 / 512.0) * math.sin(8.0 * mu))
    sp = math.sin(phi1)
    cp = math.cos(phi1)
    tp = math.tan(phi1)
    ep2 = e2 / (1.0 - e2)
    C1 = ep2 * cp * cp
    T1 = tp * tp
    N1 = a / math.sqrt(1.0 - e2 * sp * sp)
    R1 = a * (1.0 - e2) / ((1.0 - e2 * sp * sp) ** 1.5)
    D = x / N1
    lat = phi1 - (N1 * tp / R1) * (
        D * D / 2.0
        - (5.0 + 3.0 * T1 + 10.0 * C1 - 4.0 * C1 * C1 - 9.0 * ep2) * D ** 4 / 24.0
        + (61.0 + 90.0 * T1 + 298.0 * C1 + 45.0 * T1 * T1 - 252.0 * ep2 - 3.0 * C1 * C1) * D ** 6 / 720.0
    )
    lon = math.radians(lon0_deg) + (
        D
        - (1.0 + 2.0 * T1 + C1) * D ** 3 / 6.0
        + (5.0 - 2.0 * C1 + 28.0 * T1 - 3.0 * C1 * C1 + 8.0 * ep2 + 24.0 * T1 * T1) * D ** 5 / 120.0
    ) / cp
    return lat, lon


def _lcc_params():
    a = BESSEL_A
    e = math.sqrt(BESSEL_E2)
    p1, p2 = math.radians(46.0), math.radians(49.0)
    p0 = math.radians(47.5)
    l0 = math.radians(13.0 + 1.0 / 3.0)
    def m(p): return math.cos(p) / math.sqrt(1.0 - BESSEL_E2 * math.sin(p) ** 2)
    def t(p): return math.tan(math.pi / 4.0 - p / 2.0) / (((1.0 - e * math.sin(p)) / (1.0 + e * math.sin(p))) ** (e / 2.0))
    n = (math.log(m(p1)) - math.log(m(p2))) / (math.log(t(p1)) - math.log(t(p2)))
    F_ = m(p1) / (n * (t(p1) ** n))
    rho0 = a * F_ * (t(p0) ** n)
    return a, e, l0, n, F_, rho0, t

LCC_A, LCC_E, LCC_L0, LCC_N, LCC_F, LCC_RHO0, LCC_T = _lcc_params()

def lcc_fwd(lat, lon):
    rho = LCC_A * LCC_F * (LCC_T(lat) ** LCC_N)
    theta = LCC_N * (lon - LCC_L0)
    return 400000.0 + rho * math.sin(theta), 400000.0 + LCC_RHO0 - rho * math.cos(theta)


def parse_gk_params(prj_text):
    import re
    m_cm = re.search(r'PARAMETER\["Central_Meridian",([0-9.\-]+)\]', prj_text)
    m_fe = re.search(r'PARAMETER\["False_Easting",([0-9.\-]+)\]', prj_text)
    m_fn = re.search(r'PARAMETER\["False_Northing",([0-9.\-]+)\]', prj_text)
    cm = float(m_cm.group(1))
    fe = float(m_fe.group(1))
    fn = float(m_fn.group(1))
    return cm, fe, fn


def geojson_geom_area(geom):
    gtype = geom['type']
    def ring_a(r):
        s = 0.0
        if len(r) < 3:
            return 0.0
        x0, y0 = r[0][0], r[0][1]
        for i in range(1, len(r) - 1):
            s += (r[i][0] - x0) * (r[i + 1][1] - y0) - (r[i + 1][0] - x0) * (r[i][1] - y0)
        return abs(0.5 * s)
    def poly_a(coords):
        return ring_a(coords[0]) - sum(ring_a(h) for h in coords[1:])
    if gtype == 'Polygon':
        return poly_a(geom['coordinates'])
    if gtype == 'MultiPolygon':
        return sum(poly_a(p) for p in geom['coordinates'])
    raise ValueError(f'Unexpected geom type: {gtype}')


def main():
    base = sys.argv[1]

    # 1. Parse GI5_vector_files.zip
    gi5_rows = {}
    gi5_region_counts = {}
    with zipfile.ZipFile(os.path.join(base, 'GI5_vector_files.zip')) as z:
        gjs = sorted(n for n in z.namelist() if n.endswith('.geojson'))
        for name in gjs:
            data = json.loads(z.read(name).decode('utf-8'))
            reg = os.path.basename(name).replace('_GI5_proc2.geojson', '')
            gi5_region_counts[reg] = len(data['features'])
            for f in data['features']:
                p = f['properties']
                gid = int(p['id'])
                geom_area = geojson_geom_area(f['geometry'])
                check(gid not in gi5_rows, f'Duplicate GI5 id {gid}')
                gi5_rows[gid] = {
                    'id': gid,
                    'region': reg,
                    'name': p.get('name', ''),
                    'area': geom_area,
                    'attr_area': float(p.get('area', geom_area)),
                    'year': int(float(p['year'])),
                    'src_date': str(p.get('src_date', '')),
                    'outline_qf': int(p['outline_qf']),
                    'debris': int(p['debris']),
                    'crevs': int(p['crevs']),
                    'median_elev': float(p['median_elev']),
                    'min_elev': float(p['min_elev']),
                    'max_elev': float(p['max_elev']),
                }

    print(f'GI5 features: {len(gi5_rows)} across {len(gi5_region_counts)} GeoJSON files')
    tot_a5 = sum(r['area'] for r in gi5_rows.values()) / 1e6
    print(f'GI5 total area (EPSG:31287): {tot_a5:.6f} km^2')

    # Check Arvental Kees S (id=6013)
    ar = gi5_rows[6013]
    print(f'Arvental Kees S (6013): region={ar["region"]}, year={ar["year"]}, src_date={ar["src_date"]!r}, area={ar["area"]/1e6:.6f} km^2')

    # 2. Parse vanishing_glaciers.geojson
    van = json.loads(open(os.path.join(base, 'vanishing_glaciers.geojson'), encoding='utf-8').read())
    van_rows = {}
    for f in van['features']:
        p = f['properties']
        van_rows[int(p['id'])] = p
    print(f'Vanishing GeoJSON features: {len(van_rows)}')

    # 3. Parse GI_3_2026.zip directly (binary SHP/DBF) & detect schema/ID defects
    gi3_raw_rows = []
    gi3_defects = []
    gi3_by_fixed_id = {}
    with zipfile.ZipFile(os.path.join(base, 'GI_3_2026.zip')) as z:
        shps = sorted(n for n in z.namelist() if n.endswith('.shp'))
        for spath in shps:
            stem = spath[:-4]
            reg = os.path.basename(stem)
            cols, rows = read_dbf_bytes(z.read(stem + '.dbf'))
            prj = z.read(stem + '.prj').decode('latin1')
            cm, fe, fn = parse_gk_params(prj)
            geoms = read_shp_polygons(z.read(spath))
            check(len(rows) == len(geoms), f'Row/geom mismatch in {reg}')
            if 'Yahr' in cols:
                gi3_defects.append(f'{reg}: misspelled column Yahr (cols={cols})')
            for r, g in zip(rows, geoms):
                raw_id = r.get('nr', r.get('ID'))
                id_col = 'nr' if 'nr' in r else 'ID'
                yr = r.get('Jahr', r.get('Year', r.get('Yahr')))
                name = r.get('Gletschern', r.get('name', ''))
                # Reproject rings to EPSG:31287
                reproj_rings = []
                for ring in g:
                    rr = []
                    for x, y in ring:
                        lat, lon = mgi_tm_inv(x - fe, y - fn, cm)
                        rr.append(lcc_fwd(lat, lon))
                    reproj_rings.append(rr)
                a_m2 = rings_area(reproj_rings)
                gi3_raw_rows.append((reg, id_col, raw_id, name, yr, a_m2))
                # Record raw defects
                if reg == 'Allgaeuer_Alpen' and int(raw_id) == 18009:
                    gi3_defects.append(f'{reg}: col={id_col} value={raw_id} name={name!r} (expected 1800900 per Change_History_2026)')
                if reg == 'Zillertaler_Alpen' and int(raw_id) == 9032:
                    gi3_defects.append(f'{reg}: duplicate nr={raw_id} name={name!r}')
                if reg == 'Karnische_Alpen' and int(raw_id) == 2000:
                    gi3_defects.append(f'{reg}: nr={raw_id} name={name!r} (GI5 id=20001)')
                # Apply the 3 manual ID fixes for exact replication
                fid = int(raw_id)
                if reg == 'Allgaeuer_Alpen' and fid == 18009:
                    fid = 1800900
                elif reg == 'Zillertaler_Alpen' and fid == 9032 and 'N2' in str(name):
                    fid = 9033
                elif reg == 'Karnische_Alpen' and fid == 2000:
                    fid = 20001
                gi3_by_fixed_id.setdefault(fid, {'id': fid, 'region': reg, 'year': int(yr), 'area': 0.0, 'name': name})
                gi3_by_fixed_id[fid]['area'] += a_m2

    raw_ids = [int(x[2]) for x in gi3_raw_rows]
    print(f'\nGI_3_2026 rows: {len(gi3_raw_rows)}, unique raw IDs: {len(set(raw_ids))}, fixed IDs: {len(gi3_by_fixed_id)}')
    print('GI_3_2026 schema/ID defects:')
    for d in gi3_defects:
        print('  -', d)

    # Check reprojection accuracy vs vanishing_glaciers.geojson area_GI3
    max_abs = 0.0
    max_rel = 0.0
    for vid, vp in van_rows.items():
        if 'area_GI3' in vp and vid in gi3_by_fixed_id:
            a_rep = gi3_by_fixed_id[vid]['area']
            a_ref = float(vp['area_GI3'])
            err = abs(a_rep - a_ref)
            rel = err / a_ref if a_ref else 0.0
            max_abs = max(max_abs, err)
            max_rel = max(max_rel, rel)
    print(f'Reprojection check vs vanishing_glaciers.geojson area_GI3: max_abs={max_abs:.6f} m^2, max_rel={max_rel:.3e}')

    # 4. Exact 894-glacier join & baseline checks
    tot_a3 = sum(r['area'] for r in gi3_by_fixed_id.values()) / 1e6
    print(f'\n=== PASSING CONTROLS ===')
    print(f'AGI3 total area (reprojected): {tot_a3:.6f} km^2 (n={len(gi3_by_fixed_id)})')
    print(f'AGI5 total area:               {tot_a5:.6f} km^2 (n={len(gi5_rows)})')
    print(f'Net loss (AGI5 - AGI3):        {tot_a5 - tot_a3:.6f} km^2 ({100*(tot_a5-tot_a3)/tot_a3:.4f}%)')

    # Per-glacier rates (GI3 -> GI5) with fillna(2023)
    all_ids = sorted(set(gi3_by_fixed_id) | set(gi5_rows))
    check(len(all_ids) == 894, f'Expected 894 total IDs, got {len(all_ids)}')
    records = []
    van_2022_regions = []
    reg_years_gi5 = defaultdict(set)
    for r in gi5_rows.values():
        reg_years_gi5[r['region']].add(r['year'])
    # Map GI3 region aliases to GI5 region names (Salzburger_Kalkalpen -> Hochkoenig, Sonnblickgruppe -> Goldberggruppe)
    REG_MAP = {
        'Salzburger_Kalkalpen': 'Hochkoenig',
        'Sonnblickgruppe': 'Goldberggruppe',
    }
    for gid in all_ids:
        g3 = gi3_by_fixed_id[gid]
        g5 = gi5_rows.get(gid)
        reg5 = REG_MAP.get(g3['region'], g3['region'])
        a3 = g3['area']
        y3 = g3['year']
        if g5 is not None:
            a5 = g5['area']
            y5 = g5['year']
            vanished = False
        else:
            a5 = 0.0
            y5 = 2023
            vanished = True
            if reg_years_gi5[reg5] == {2022}:
                van_2022_regions.append((gid, reg5, y3))
        rate = 100.0 * ((a3 - a5) / (y3 - y5) / a3)
        kmrate = 1e-6 * (a3 - a5) / (y3 - y5)
        records.append({
            'id': gid, 'region': reg5, 'a3': a3, 'a5': a5, 'y3': y3, 'y5': y5,
            'rate': rate, 'kmrate': kmrate, 'vanished': vanished
        })
    med_all = statistics.median(r['rate'] for r in records)
    med_surv = statistics.median(r['rate'] for r in records if not r['vanished'])
    sum_km_all = sum(r['kmrate'] for r in records)
    sum_km_surv = sum(r['kmrate'] for r in records if not r['vanished'])
    print(f'AGI3-AGI5 median rate (all 894):  {med_all:.6f} %/yr (Table 4: -3.36)')
    print(f'AGI3-AGI5 median rate (surv 799): {med_surv:.6f} %/yr (shift = {med_surv-med_all:+.6f})')
    print(f'AGI3-AGI5 sum KMrate (all 894):   {sum_km_all:.6f} km^2/yr (Table 4: -8.760)')
    print(f'AGI3-AGI5 sum KMrate (surv 799):  {sum_km_surv:.6f} km^2/yr (shift = {sum_km_surv-sum_km_all:+.6f})')

    # C1: pd.cut binning check
    print(f'\n=== C1: BINNING & pd.cut(include_lowest=False) ===')
    edges = [0.0, 0.01, 0.05, 0.1, 0.5, 1.0, 5.0, 18.0]
    def cut(val, incl_low):
        for i in range(len(edges) - 1):
            lo, hi = edges[i], edges[i + 1]
            if i == 0 and incl_low:
                if lo <= val <= hi:
                    return f'({lo},{hi}]' if not incl_low else f'[{lo},{hi}]'
            else:
                if lo < val <= hi:
                    return f'({lo},{hi}]'
        return None
    for lbl, incl in [('excl_lowest (bug)', False), ('incl_lowest (caption)', True)]:
        print(f'  Binning by area_GI5, {lbl}:')
        for i in range(len(edges) - 1):
            lo, hi = edges[i], edges[i + 1]
            vals = [r['rate'] for r in records if ((lo <= r['a5']/1e6 <= hi) if (i == 0 and incl) else (lo < r['a5']/1e6 <= hi))]
            print(f'    {lo}-{hi:4}: n={len(vals):3d}, median={statistics.median(vals):.4f} %/yr')
    # Combined >0.01-0.1
    v_01_1 = [r['rate'] for r in records if 0.01 < r['a5']/1e6 <= 0.1]
    print(f'    >0.01-0.1 combined (GI5): n={len(v_01_1)}, median={statistics.median(v_01_1):.4f} %/yr')
    print('  Binning by initial area_GI3 (all 894 / surviving 799):')
    for lo, hi in [(0,0.01),(0.01,0.05),(0.05,0.1),(0.01,0.1),(0.1,0.5),(0.5,1.0),(1.0,5.0),(5.0,18.0)]:
        va = [r['rate'] for r in records if lo < r['a3']/1e6 <= hi]
        vs = [r['rate'] for r in records if (not r['vanished']) and lo < r['a3']/1e6 <= hi]
        print(f'    {lo}-{hi:4}: all n={len(va):3d} ({statistics.median(va):.4f}) | surv n={len(vs):3d} ({statistics.median(vs):.4f})')

    # Vanished binned by area_GI3
    van_recs = [r for r in records if r['vanished']]
    print(f'  Vanished count by area_GI3: <=0.01: {sum(r["a3"]/1e6<=0.01 for r in van_recs)}, '
          f'(0.01,0.1]: {sum(0.01<r["a3"]/1e6<=0.1 for r in van_recs)}, '
          f'(0.1,0.5]: {sum(0.1<r["a3"]/1e6<=0.5 for r in van_recs)}')

    # C2: Exact half-ULP arithmetic & debris==4 check
    print(f'\n=== C2: DEBRIS BUFFER UNCERTAINTY & debris==4 ===')
    A_frac = F(round(tot_a5 * 1e6), 1_000_000)
    for unc, rep in [(F(205, 10), F(59, 10)), (F(139, 10), F(48, 10)), (F(65, 10), F(23, 10)), (F(5825, 100), F(20, 1))]:
        exact_pct = float(100 * unc / A_frac)
        lo_pct = float(100 * (unc - F(1, 20)) / (F(28555, 100)))
        hi_pct = float(100 * (unc + F(1, 20)) / (F(28545, 100)))
        print(f'  +-{float(unc):.2f} km^2 vs printed +-{float(rep):.1f}%: exact={exact_pct:.4f}%, half-ULP box=[{lo_pct:.4f}%, {hi_pct:.4f}%]')
    d4 = [r for r in gi5_rows.values() if r['debris'] == 4]
    d23 = [r for r in gi5_rows.values() if r['debris'] in (2, 3)]
    print(f'  debris==4 count: {len(d4)}, area: {sum(r["area"] for r in d4)/1e6:.4f} km^2')
    print(f'  debris in (2,3) count: {len(d23)}, area: {sum(r["area"] for r in d23)/1e6:.4f} km^2')

    # C3: Table S3 mean vs median of median_elev
    print(f'\n=== C3: TABLE S3 MEAN VS MEDIAN OF median_elev ===')
    all_g = list(gi5_rows.values())
    non_int = [r['median_elev'] for r in all_g if not r['median_elev'].is_integer()]
    print(f'  Non-integer median_elev count: {len(non_int)}')
    groups = [
        ('All', all_g),
        ('Good (qf=0)', [r for r in all_g if r['outline_qf'] == 0]),
        ('Medium (qf=1)', [r for r in all_g if r['outline_qf'] == 1]),
        ('Uncertain (qf=2)', [r for r in all_g if r['outline_qf'] == 2]),
        ('Very uncertain (qf=3)', [r for r in all_g if r['outline_qf'] == 3]),
        ('No debris (0)', [r for r in all_g if r['debris'] == 0]),
        ('Partial debris (1)', [r for r in all_g if r['debris'] == 1]),
        ('Mostly debris (2)', [r for r in all_g if r['debris'] == 2]),
        ('Fully debris (3)', [r for r in all_g if r['debris'] == 3]),
        ('Crevasses (1)', [r for r in all_g if r['crevs'] == 1]),
        ('No crevasses (0)', [r for r in all_g if r['crevs'] == 0]),
    ]
    for gname, gs in groups:
        vals = [r['median_elev'] for r in gs]
        mn = statistics.mean(vals)
        md = statistics.median(vals)
        print(f'  {gname:22s}: n={len(gs):3d} mean={mn:.2f} (round {round(mn)})  median={md:.1f}  diff(mean-med)={mn-md:+.2f}')

    # C4: 16 vanished glaciers in strictly 2022-surveyed regions
    print(f'\n=== C4: HARDCODED 2023 ON 2022-ONLY REGIONS ===')
    by_reg = defaultdict(int)
    for _, reg, _ in van_2022_regions:
        by_reg[reg] += 1
    print(f'  Vanished in strictly 2022-surveyed regions: total={len(van_2022_regions)}, by_reg={dict(by_reg)}')
    # Recompute rates using 2022 for those 16
    rates_2022 = []
    km_2022 = []
    for r in records:
        y5 = 2022 if (r['vanished'] and reg_years_gi5[r['region']] == {2022}) else r['y5']
        rates_2022.append(100.0 * ((r['a3'] - r['a5']) / (r['y3'] - y5) / r['a3']))
        km_2022.append(1e-6 * (r['a3'] - r['a5']) / (r['y3'] - y5))
    print(f'  Median rate (2022 fixed): {statistics.median(rates_2022):.6f} %/yr (diff={statistics.median(rates_2022)-med_all:+.6f})')
    print(f'  sumKM (2022 fixed):       {sum(km_2022):.6f} km^2/yr (diff={sum(km_2022)-sum_km_all:+.6f})')
    # Shift for individual glacier 2009->2023 vs 2009->2022
    print(f'  Example 2009->2023: {-100/14:.4f}%/yr vs 2009->2022: {-100/13:.4f}%/yr (diff={-100/13+100/14:+.4f})')

    # C5: Cross-check Tielidze arithmetic (22.9 vs 22.8 vs RSS)
    print(f'\n=== CROSS-CHECK: QUADRATURE VS LINEAR ===')
    print(f'  Tielidze Table 2 sub-totals: 16.0 + 6.9 = {16.0+6.9:.1f}, RSS(16.0,6.9) = {math.hypot(16.0, 6.9):.2f} km^2')


if __name__ == '__main__':
    main()
