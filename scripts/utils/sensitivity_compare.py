#!/usr/bin/env python3
"""compare classification runs made with shifted cutoffs against the default run.
usage: sensitivity_compare.py <base_out> <out_tsv> name=dir:setting ..."""
import sys, csv, re, collections
base, out = sys.argv[1:3]
def load(d):
    # key by gene(s) or, for unannotated loci, by position (locus numbers shift when the candidate set changes)
    R = {}
    for r in csv.DictReader(open(f'{d}/all_calls.tsv'), delimiter='\t'):
        k = r['annotated_genes'] or f"{r['seqid']}:{r['exons_final'].split('-')[0]}"
        R[f"{r['species']}|{k}"] = r
    return R
def curated(d):
    t = open(f'{d}/SUMMARY.md').read()
    return len(re.findall(r'call match: yes', t)), len(re.findall(r'call match:', t))
def absent(d):
    rows = [r for r in csv.DictReader(open(f'{d}/ortholog_presence.tsv'), delimiter='\t') if r['status'].startswith('absent')]
    return f"{len({(r['genome'], r['best_locus']) for r in rows})} loci ({len(rows)} query-genome pairs)"
B = load(base)
cats = ['annotation_error', 'undetermined', 'real_degeneration', 'consistent']
w = csv.writer(open(out, 'w'), delimiter='\t')
w.writerow(['run', 'setting'] + cats + ['loci_changed', 'changed_loci', 'curated_reproduced', 'group_absences'])
def row(name, setting, d):
    R = load(d); c = collections.Counter(r['call'] for r in R.values())
    ch = sorted(k for k in set(B) | set(R) if B.get(k, {}).get('call', 'not a candidate') != R.get(k, {}).get('call', 'not a candidate'))
    desc = [f"{k}:{B.get(k, {}).get('call', 'not a candidate')}->{R.get(k, {}).get('call', 'not a candidate')}" for k in ch]
    cr = curated(d)
    w.writerow([name, setting] + [c[x] for x in cats] + [len(ch), ';'.join(desc), f'{cr[0]}/{cr[1]}', absent(d)])
row('default', 'default', base)
for a in sys.argv[3:]:
    name, rest = a.split('=', 1); d, setting = rest.split(':', 1)
    row(name, setting, d)
