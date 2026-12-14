"""annotated vs verified PF00847 domain classes (hmmsearch i-E < 1e-3).
incomplete = no domain detected or any domain hit covering < 50% of the 57-position HMM; incomplete80 = same at 80%.
usage: domclass.py <all.faa (A|sp|gene, M|locus)> <domtbl> <calls tsv> <call column> <out prefix>"""
import sys, csv, collections
from Bio import SeqIO
faa, tbl, calls, col, out = sys.argv[1:6]
H = collections.defaultdict(list)
if tbl.endswith('.json'):   # frozen hits (A| from the first run, so borderline i-E values do not move with database size)
    import json; H.update({k: [tuple(x) for x in v] for k, v in json.load(open(tbl)).items()})
for l in (open(tbl) if not tbl.endswith('.json') else []):
    if l.startswith('#'): continue
    p = l.split()
    if float(p[12]) < 1e-3: H[p[0]].append((int(p[15]), int(p[16])))
ids = [r.id for r in SeqIO.parse(faa, 'fasta')]
ann = collections.defaultdict(list)
for i in ids:
    if i.startswith('A|'): ann[i.split('|')[1]].append(i.split('|')[2])
rows = list(csv.DictReader(open(calls), delimiter='\t'))
inc = lambda h, t: (not h) or min(b - a + 1 for a, b in h) < t * 57
cls = lambda h: '0' if not h else ('1' if len(h) == 1 else '2+')
T = open(out + '.tsv', 'w'); w = csv.writer(T, delimiter='\t')
w.writerow(['species', 'annotated', 'verified', 'merged_away', 'added', 'class_change_1_to_2plus', 'class_change_0_to_2plus',
            'incomplete_annot', 'incomplete_verified', 'incomplete80_annot', 'incomplete80_verified', 'became_complete'])
L = open(out + '_loci.tsv', 'w'); wl = csv.writer(L, delimiter='\t')
wl.writerow(['species', 'locus', 'annotated_genes', 'annotated_domain_class', 'verified_domain_class', 'annotation_has_complete_domain(>=50%)', 'annotation_incomplete(<50%)'])
tot = collections.Counter(); caught = []
for sp in ['Sp', 'Sl', 'St', 'Sm', 'Ca', 'Na']:
    A = {g: f'A|{sp}|{g}' for g in ann[sp]}; V = dict(A); merged = added = c12 = c02 = 0
    for r in rows:
        if r['species'] != sp or r[col] != 'annotation_error': continue
        gs = [g for g in r['annotated_genes'].split(';') if g in V]
        m = 'M|' + r['locus_id']
        if not gs: V[r['locus_id']] = m; added += 1; continue
        merged += len(gs) - 1
        hs = [H.get(A[g], []) for g in gs]; ca = '/'.join(cls(h) for h in hs); cv = cls(H.get(m, []))
        if any(h and inc(h, 0.5) for h in hs): caught.append(f'{sp} {r["locus_id"]}')
        if cv == '2+' and ('1' in ca.split('/') or set(ca.split('/')) == {'0'}):
            if '1' in ca.split('/'): c12 += 1
            else: c02 += 1
            wl.writerow([sp, r['locus_id'], '+'.join(gs), ca, cv, any(h and not inc(h, 0.5) for h in hs), any(h and inc(h, 0.5) for h in hs)])
        for g in gs: del V[g]
        V[r['locus_id']] = m
    ia = sum(inc(H.get(x, []), .5) for x in A.values()); iv = sum(inc(H.get(x, []), .5) for x in V.values())
    i8a = sum(inc(H.get(x, []), .8) for x in A.values()); i8v = sum(inc(H.get(x, []), .8) for x in V.values())
    rowv = [sp, len(A), len(V), merged, added, c12, c02, ia, iv, i8a, i8v, ia - iv if ia > iv else 0]
    w.writerow(rowv); tot.update(dict(zip(['ann', 'ver', 'c12', 'c02', 'ia', 'iv', 'i8a', 'i8v'], [len(A), len(V), c12, c02, ia, iv, i8a, i8v])))
print(dict(tot)); print('error loci whose annotated model has a domain hit < 50% (caught by the filter):', len(caught), caught)
