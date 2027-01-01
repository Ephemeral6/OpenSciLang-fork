"""Python 3.11+. Run with one argument, the directory of original Zenodo 7035559 files."""
import argparse
import csv
import hashlib
import math
import re
from bisect import bisect_left, bisect_right
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path

# Frozen round 5 rule. Index 3 is the focal gap between phrases 3 and 4.
def score(durations, gaps):
    neighbors = [gap for gap in (gaps[2], gaps[4]) if gap is not None]
    local_gap = sum(neighbors) / len(neighbors) if neighbors else gaps[3]
    return gaps[3] + 1.25 * abs(durations[4] - durations[3]) + 0.25 * (gaps[3] - local_gap)


def read_raw(folder):
    digest = hashlib.sha256()
    tables = {}
    for path in sorted(folder.glob('*.txt'), key=lambda p: p.name):
        match = re.match(r'(B_20|HS)([0-9]{2})', path.name)
        if not match:
            continue
        area = 'Brazil' if match[1] == 'B_20' else 'Ecuador'
        raw = path.read_bytes()
        digest.update(path.name.encode() + b'\0' + hashlib.sha256(raw).digest())
        tables[path.name] = area, 2000 + int(match[2]), raw
    if digest.hexdigest() != 'a86e1e70a3de0c49f080607e8f3642cdd83c5524f543e0d8ef501fa8e5770a77':
        raise ValueError('Expected the 46 original B_20 and HS tables with unchanged names and bytes')
    return tables


def timestamp(row):
    value = Decimal(0)
    for part in row['Begin Clock Time'].split(':'):
        value = value * 60 + Decimal(part)
    return value


def classify(a, b):
    # + changes initial. Other labels partition into exact repeat (R),
    # digit-only change (D), and lowercase change with any digits (P).
    if a[0] != b[0]:
        return '+'
    if a == b:
        return 'R'
    return 'D' if a[1] == b[1] else 'P'


def observations(raw):
    rows = list(csv.DictReader(raw.decode('latin1').splitlines(), delimiter='\t'))
    key = next(iter(rows[0]))
    assert key in ('Selection', 'GhSelection')
    onset = [Decimal(record['Begin Time (s)']) for record in rows]
    ends = [Decimal(record['End Time (s)']) for record in rows]
    labels = [record['Category'].strip() for record in rows]
    valid = [bool(re.fullmatch('[A-Z][a-z][0-9]+', c)) for c in labels]
    gaps = [None] * (len(rows)-1)
    for i, (a, b) in enumerate(zip(rows, rows[1:])):
        onset_delta = onset[i+1] - onset[i]
        gap = onset[i+1] - ends[i]
        if (valid[i] and valid[i+1] and a['Begin File'] and a['Begin File'] == b['Begin File']
                and a['Channel'] == b['Channel'] and int(b[key])-int(a[key]) == 1
                and onset_delta > 0 and 0 <= gap <= 10
                and abs(timestamp(b)-timestamp(a)-onset_delta) <= Decimal('0.002')):
            gaps[i] = float(gap)
    for i, gap in enumerate(gaps):
        if gap is None:
            continue
        # Expand from this edge, stopping independently on either side at first failure.
        lo = hi = i
        while lo > max(0, i-3) and gaps[lo-1] is not None:
            lo -= 1
        while hi < min(len(gaps)-1, i+3) and gaps[hi+1] is not None:
            hi += 1
        context, durations = [None]*7, [None]*8
        context[3+lo-i:4+hi-i] = gaps[lo:hi+1]
        for j in range(lo, hi+2):
            durations[3+j-i] = float(ends[j]-onset[j])
        yield classify(labels[i], labels[i+1]), score(durations, context), gap, abs(durations[4]-durations[3])


groups = {'all':'RDP', 'R':'R', 'D':'D', 'P':'P', 'D+P':'DP'}


def measure(edges, column, group):
    pos = [e[column] for e in edges if e[0] == '+']
    neg = sorted(e[column] for e in edges if e[0] in groups[group])
    pairs = len(pos)*len(neg)
    # Each positive earns two per win and one per tie. Check by brute force.
    twice = sum(bisect_left(neg,x)+bisect_right(neg,x) for x in pos)
    assert twice == sum(2*(p>n)+(p==n) for p in pos for n in neg)
    return dict(positive=len(pos), negative=len(neg), pairs=pairs, twice_wins=twice,
                auc=F(twice,2*pairs) if pairs else None)


def aggregate(files, group):
    eligible = [file_stats for file_stats in files if file_stats['all']['pairs']]
    supported = [file_stats for file_stats in eligible if file_stats[group]['pairs']]
    file_count = len(eligible)
    mass = excess = F(0)
    # Preserve each original file's weight, split by its negative fractions.
    # The macro after removal instead gives each supporting file equal weight.
    for file_stats in supported:
        weight = F(file_stats[group]['negative'], file_count*file_stats['all']['negative'])
        mass += weight
        excess += weight*(file_stats[group]['auc']-F(1,2))
    return dict(eligible=file_count, supported=len(supported),
                **{key:sum(file_stats[group][key] for file_stats in supported) for key in ('positive','negative','pairs')},
                macro=sum(file_stats[group]['auc'] for file_stats in supported)/len(supported) if supported else None,
                mass=mass, conditional=F(1,2)+excess/mass if mass else None, excess=excess)


def save(path, records):
    with open(path,'x',encoding='utf8',newline='') as out:
        writer = csv.DictWriter(out, fieldnames=records[0].keys())
        writer.writeheader()
        for row in records:
            writer.writerow({field:format(float(v),'.12f') if isinstance(v,F) else v for field,v in row.items()})


def main(folder):
    for output in ('files.csv', 'summary.csv'):
        if Path(output).exists() or Path(output).is_symlink():
            raise SystemExit(f"Refusing to overwrite {output}. Run in a fresh directory.")
    details, results = [], []
    tables = read_raw(folder)
    for area in ('Brazil','Ecuador'):
        data = {(name,year):list(observations(raw)) for name,(a,year,raw) in tables.items() if a==area}
        assert len(data) == (22 if area=='Brazil' else 24)
        print(area, len(data), sum(map(len,data.values())), sum(e[0]=='+' for edges in data.values() for e in edges))
        for column,method in enumerate(('frozen','gap','duration'),1):
            stats = {}
            for (name,year),edges in data.items():
                assert all(math.isfinite(e[column]) for e in edges)
                stats[name,year] = {}
                for group in groups:
                    metrics = stats[name,year][group] = measure(edges,column,group)
                    details.append(dict(area=area,file=name,year=year,method=method,group=group,**metrics))
            for omit in ['none']+sorted({year for _,year in data}):
                files = [file_stats for (_,year),file_stats in stats.items() if year!=omit]
                summary = {group:aggregate(files,group) for group in groups}
                for key in ('mass','excess'):
                    assert summary['D+P'][key] == summary['D'][key]+summary['P'][key]
                    assert summary['all'][key] == summary['R'][key]+summary['D+P'][key]
                assert summary['all']['mass']==1 and summary['all']['macro']==F(1,2)+summary['all']['excess']
                for group,record in summary.items():
                    results.append(dict(area=area,omit_year=omit,method=method,group=group,**record,
                                        exact_mass=str(record['mass']),exact_excess=str(record['excess'])))
                if omit=='none':
                    print(method, float(summary['all']['macro']))
    save('files.csv',details)
    save('summary.csv',results)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    if not __debug__:
        parser.error("Run without optimization to enable consistency checks.")
    main(parser.parse_args().folder)
