#!/usr/bin/env python3
"""Stage 5: group presence/absence of each AP2-type query in each other genome.

A query is present in genome Y if one of its alignments in Y is at a locus where it scores best among the queries of
its own species (reciprocal best locus), or if its best alignment has identity >= PRESENT_IDENT. Otherwise absent.

usage: 05_ortholog_presence.py <ann_dir> <query.faa> <out.tsv> Y1:work_dir1 Y2:work_dir2 ...
"""
import sys, os, csv, collections
ann_dir, query_p, out_p = sys.argv[1:4]
works = dict(x.split(':', 1) for x in sys.argv[4:])
AP2TYPE = {'AP2-R1', 'AP2-R2', 'AP2-single', 'RAV'}
PRESENT_IDENT = float(os.environ.get('PRESENT_IDENT', 0.75))   # a best alignment this similar counts as present even if a paralog query scores higher there
qcls = {}
for sp in os.listdir(ann_dir):
    p = f'{ann_dir}/{sp}/genes.csv'
    if os.path.exists(p):
        for r in csv.DictReader(open(p, encoding='utf-8-sig')):
            qcls[f'{sp}|{r["gene"]}'] = set(r['domain_class(nearest At ref)'].split(';'))
genes = {}
for Y in works:
    genes[Y] = collections.defaultdict(list)
    for l in open(f'{ann_dir}/{Y}/coords.tsv'):
        g, s, a, b, st = l.rstrip('\n').split('\t')[:5]; genes[Y][s].append((int(a), int(b), st, g))
rows = []
for Y, w in works.items():
    al = []
    for l in open(f'{w}/mp.gff'):
        if l.startswith('#'): continue
        p = l.split('\t')
        if len(p) > 8 and p[2] == 'mRNA':
            at = dict(x.split('=', 1) for x in p[8].strip().split(';') if '=' in x)
            al.append((p[0], int(p[3]), int(p[4]), p[6], float(p[5]), at['Target'].split()[0], float(at.get('Identity', 0))))
    best = {}
    for a in al:
        if a[5] not in best or a[4] > best[a[5]][4]: best[a[5]] = a
    for q, c in qcls.items():
        X = q.split('|')[0]
        if X == Y or X == 'At' or not (c & AP2TYPE): continue   # Solanaceae queries only
        if q not in best:
            rows.append([q, ';'.join(sorted(c)), Y, 'absent', '', '', '', 'no alignment']); continue
        # present if ANY alignment of q (not only its best) lands on a locus where q is the top query of its species
        recip = None
        for x in sorted((x for x in al if x[5] == q), key=lambda x: -x[4]):
            comp = [y for y in al if y[0] == x[0] and y[3] == x[3] and y[1] <= x[2] and y[2] >= x[1] and y[5].split('|')[0] == X]
            if max(comp, key=lambda y: y[4])[5] == q: recip = x; break
        s, a, b, st, sc, _, idn = recip or best[q]
        g = ';'.join(gg for ga, gb, gst, gg in genes[Y].get(s, []) if ga <= b and gb >= a and gst == st)
        if recip or idn >= PRESENT_IDENT:
            rows.append([q, ';'.join(sorted(c)), Y, 'present', f'{s}:{a}-{b}({st})', g, idn, '' if recip else 'high identity, not reciprocal'])
        else:
            comp = [y for y in al if y[0] == s and y[3] == st and y[1] <= b and y[2] >= a and y[5].split('|')[0] == X]
            top = max(comp, key=lambda y: y[4])
            rows.append([q, ';'.join(sorted(c)), Y, 'absent', f'{s}:{a}-{b}({st})', g, idn, f'best locus belongs to {top[5]} (score {top[4]:.0f} vs {sc:.0f})'])
with open(out_p, 'w') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(['query', 'query_class', 'genome', 'status', 'best_locus', 'genes_at_locus', 'identity', 'note'])
    w.writerows(sorted(rows))
