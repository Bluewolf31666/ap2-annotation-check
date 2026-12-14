#!/usr/bin/env python3
"""Table 1 'VYL-only' column: loci called missing_VYL_microexon, with vyl_only = no when another structural error
is present (in the call or found by hand, see OTHER_ERROR).
usage: make_vyl_omission_table.py <all_calls.tsv> <calls_after_RNA.tsv> > vyl_omission_calls.tsv"""
import sys, csv
OTHER_ERROR = {   # second error found outside the pipeline
    'Sl_L001': 'also intron retention in R2 (CFSRPLTNFIQIKNA...)',
    'Ca_L067': "also 5' truncation (RefSeq AIL1 695 aa)",
}
rna = {(r['species'], r['locus_id']): r for r in csv.DictReader(open(sys.argv[2]), delimiter='\t')}
cols = ['species', 'locus_id', 'annotated_genes', 'call', 'error_type', 'vyl_only', 'evidence', 'note', 'call_after_RNA', 'rna_verdict']
w = csv.writer(sys.stdout, delimiter='\t'); w.writerow(cols)
for r in csv.DictReader(open(sys.argv[1]), delimiter='\t'):
    if not r['error_type'].startswith('missing_VYL_microexon'): continue
    note = OTHER_ERROR.get(r['locus_id'], '')
    only = 'no' if ';' in r['error_type'] or note else 'yes'
    a = rna.get((r['species'], r['locus_id']), {})
    w.writerow([r['species'], r['locus_id'], r['annotated_genes'], r['call'], r['error_type'], only, r['evidence'], note,
                a.get('call_after_RNA', ''), a.get('rna_verdict', '')])
