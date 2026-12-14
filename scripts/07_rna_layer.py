#!/usr/bin/env python3
"""Apply per-target RNA verdicts on top of the genome-based calls (the calls themselves are not changed).

  annotation_error + separate transcripts  -> undetermined
  undetermined     + separate transcripts  -> consistent
  undetermined     + confirmed error       -> annotation_error
"Separate transcripts" counts only if every annotated gene spanned by the model has >= MIN_GENE_READS (5) primary
reads; otherwise the verdict is treated as inconclusive. All other verdicts are recorded without changing the call.

usage: 07_rna_layer.py <all_calls.tsv> <rna_judgement.tsv> <out.tsv> [gene_primary_reads.tsv]"""
import sys, csv, re, os, collections
calls, judg, out = sys.argv[1:4]
MIN_GENE_READS = int(os.environ.get('MIN_GENE_READS', 5))
GR = collections.defaultdict(dict)
if len(sys.argv) > 4:
    for g in csv.DictReader(open(sys.argv[4]), delimiter='\t'): GR[g['target']][g['gene']] = int(g['primary_reads'])
rows = list(csv.DictReader(open(calls), delimiter='\t'))
J = list(csv.DictReader(open(judg), delimiter='\t'))
def find(sp, label):
    key = label.split('_', 1)[1]
    if re.match(rf'{sp}_L\d+$', key):
        return [r for r in rows if r['species'] == sp and r['locus_id'] == key]
    key = re.sub(r'\.\d+$', '', key)
    return [r for r in rows if r['species'] == sp and any(key in g for g in r['annotated_genes'].split(';'))]
for r in rows: r['call_after_RNA'] = r['call']; r['rna_verdict'] = ''; r['rna_detail'] = ''
for j in J:
    if j['species'] not in ('Sp', 'Sl', 'St', 'Sm', 'Ca', 'Na'): continue
    hit = find(j['species'], j['target'])
    if len(hit) != 1: print('no unique locus for', j['target'], len(hit), file=sys.stderr); continue
    r = hit[0]; v = j['rna_verdict']; r['rna_verdict'] = v; r['rna_detail'] = j['detail']
    if v.startswith('annotation_supported') and GR:
        gs = [g for g in r['genes_spanned_by_model'].split(';') if g]
        reads = {g: GR[j['target']].get(g, 0) for g in gs}
        r['rna_detail'] += ' | primary reads per gene ' + ','.join(f'{g}:{n}' for g, n in reads.items())
        if len(gs) < 2 or min(reads.values()) < MIN_GENE_READS:
            v = 'RNA_inconclusive (separate-transcript test needs >= %d reads on each gene)' % MIN_GENE_READS; r['rna_verdict'] = v
    if v.startswith('annotation_supported') and r['call'] == 'annotation_error': r['call_after_RNA'] = 'undetermined'
    elif v.startswith('annotation_supported') and r['call'] == 'undetermined': r['call_after_RNA'] = 'consistent'
    elif v == 'confirmed_annotation_error' and r['call'] == 'undetermined': r['call_after_RNA'] = 'annotation_error'
cols = ['species', 'locus_id', 'annotated_genes', 'call', 'call_after_RNA', 'rna_verdict', 'rna_detail', 'error_type']
with open(out, 'w') as f:
    w = csv.writer(f, delimiter='\t'); w.writerow(cols)
    for r in rows: w.writerow([r.get(c, '') for c in cols])
cats = ['annotation_error', 'undetermined', 'real_degeneration', 'consistent']
for k in ('call', 'call_after_RNA'):
    print(k, {c: sum(r[k] == c for r in rows) for c in cats}, 'total', len(rows))
for r in rows:
    if r['call'] != r['call_after_RNA']: print(' ', r['species'], r['locus_id'], r['annotated_genes'], r['call'], '->', r['call_after_RNA'], '|', r['rna_verdict'])
