"""Generate the paper's data tables from the referee edition (no number in the tables is typed by hand).
Reads <edition>/data/catalog.json.gz, data/transports.json.gz, CASES.csv and reference_run.json.
Writes <out>/cells.tex, <out>/totals.tex and <out>/TABLE_SOURCES.json.
Usage: python -I -B make_tables.py [--edition DIR] [--out DIR]
Defaults: the layout of the draft repository (edition/ at the top level, this file in paper/tools/)."""
import argparse, csv, gzip, hashlib, io, json, os
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
ap.add_argument('--edition', default=os.path.join(HERE, '..', '..', 'edition'))
ap.add_argument('--out', default=os.path.join(HERE, '..', 'tables'))
args = ap.parse_args()
ED = os.path.abspath(args.edition)
OUT = os.path.abspath(args.out)
os.makedirs(OUT, exist_ok=True)


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


def rank(rows):
    from fractions import Fraction as F
    m = [[F(v) for v in r] for r in rows]
    rk, col = 0, 0
    ncol = len(m[0]) if m else 0
    for col in range(ncol):
        piv = next((i for i in range(rk, len(m)) if m[i][col] != 0), None)
        if piv is None:
            continue
        m[rk], m[piv] = m[piv], m[rk]
        for i in range(len(m)):
            if i != rk and m[i][col] != 0:
                f = m[i][col] / m[rk][col]
                m[i] = [a - f * b for a, b in zip(m[i], m[rk])]
        rk += 1
    return rk


cat = json.load(gzip.open(os.path.join(ED, 'data/catalog.json.gz'), 'rt', encoding='utf-8'))
tr = json.load(gzip.open(os.path.join(ED, 'data/transports.json.gz'), 'rt', encoding='utf-8'))
rows = list(csv.DictReader(io.open(os.path.join(ED, 'CASES.csv'), encoding='utf-8')))
ref = json.load(open(os.path.join(ED, 'reference_run.json'), encoding='utf-8'))
lab = Counter((t[0], t[2]) for t in tr)
by = defaultdict(list)
for r in cat['marks']:
    by[int(r['cell'])].append({'outcome': r['outcome'], 'identified_families': ';'.join(r['families'])})
assert len(rows) == sum(len(v) for v in by.values()) == 293
lines = []
tot = Counter()
for c in sorted(cat['cells'], key=lambda c: c['native_cell']):
    n = c['native_cell']
    L = c['native_lines']
    dim = rank([[a * b for i, a in enumerate(l) for j, b in enumerate(l) if j >= i] for l in L])
    rs = by[n]
    oc = Counter(r['outcome'] for r in rs)
    fam = sum(1 for r in rs if r['identified_families'])
    f105 = sum(1 for r in rs if '105' in r['identified_families'])
    first = oc.get('EXCLUDED_FIRST_SHELL', 0)
    excl = oc.get('EXCLUDED', 0) + first
    iso = oc.get('MEMBER_ISOMETRY_ONLY', 0) + oc.get('ISOMETRY_ONLY', 0)
    kind = 'proper' if c['proper'] else ('$A_4$ interior' if n == 16 else '$D_4$ interior')
    if c['proper']:
        lines.append(f"{n} & {len(L)} & {dim} & {c['stabilizer_order']} & {lab[('A4', n)]} & {lab[('D4', n)]} & {len(rs)} & "
                     f"{first} & {excl} & {iso} & {fam} & {f105} \\\\")
        tot.update(orbits=len(rs), first=first, excl=excl, iso=iso, fam=fam, f105=f105)
    else:
        lines.append(f"{n} & {len(L)} & {dim} & {c['stabilizer_order']} & {lab[('A4', n)]} & {lab[('D4', n)]} & {len(rs)} & "
                     f"\\multicolumn{{5}}{{c}}{{{kind}: Section~\\ref{{sec:strict}}}} \\\\")
        tot.update(strict=len(rs))
    tot.update(A4=lab[('A4', n)], D4=lab[('D4', n)])
lines.append('\\midrule')
lines.append(f"all & & & & {tot['A4']} & {tot['D4']} & {tot['orbits'] + tot['strict']} & {tot['first']} & {tot['excl']} & "
             f"{tot['iso']} & {tot['fam']} & {tot['f105']} \\\\")
lines.append(r'\bottomrule')
with open(os.path.join(OUT, 'cells.tex'), 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(lines) + '\n')
p = ref['proper']
totals = {
    'faces_A4': ref['cover']['positive_faces']['A4'], 'faces_D4': ref['cover']['positive_faces']['D4'],
    'classes': ref['cover']['classes'], 'tree_roots': ref['cover']['tree_roots'], 'first_shell': ref['cover']['first_shell'],
    'proper_nodes': p['nodes'], 'signed_fronts': p['signed_fronts'], 'singular_slices': p['singular_slices'],
    'finite_vectors': p['finite_vectors'], 'iso_leaves': p['isometry_leaves'], 'sep_leaves': p['separation_leaves'],
    'cs_leaves': p['CS_leaves'], 'p105_leaves': p['105_leaves'], 'recip': p['reciprocal_leaves'],
    'fibre_groups': p['nonempty_fibre_groups'], 'strict_a4_nodes': sum(r.get('nodes', 0) for r in ref['strict_a4']),
    'strict_d4_nodes': sum(r.get('nodes', 0) for r in ref['strict_d4']), 'total_nodes': ref['total_tree_node_occurrences'],
    'damaged_rejected': ref['damaged_certificates_rejected'], 'excluded': tot['excl'], 'iso_only': tot['iso'],
    'family': tot['fam'], 'family105': tot['f105'],
}
with open(os.path.join(OUT, 'totals.tex'), 'w', encoding='utf-8', newline='\n') as f:
    for k, v in totals.items():
        name = ''.join(w[0].upper() + w[1:] for w in k.replace('105', 'OneOFive').split('_'))
        name = name.replace('A4', 'AFour').replace('D4', 'DFour')
        assert name.isalpha(), name
        f.write('\\newcommand{\\N%s}{%s}\n' % (name, ('{:,}'.format(v).replace(',', '{,}') if isinstance(v, int) else v)))
src = {q: sha(os.path.join(ED, q)) for q in ('data/catalog.json.gz', 'data/transports.json.gz', 'CASES.csv',
                                           'reference_run.json', 'SHA256SUMS')}
with open(os.path.join(OUT, 'TABLE_SOURCES.json'), 'w', encoding='utf-8', newline='\n') as f:
    json.dump({'edition_files_sha256': src, 'totals': totals, 'code_sha256': sha(os.path.abspath(__file__))}, f, indent=1)
print(json.dumps(totals))
print('\n'.join(lines))
