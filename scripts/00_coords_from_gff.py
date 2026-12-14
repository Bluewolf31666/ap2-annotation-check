"""Gene coordinates (gene_id seqid start end strand type) from a GFF3, for stage 2/3.
usage: 00_coords_from_gff.py <gff[.gz]> <style: refseq|ensembl|plain> > coords.tsv
refseq : gene + pseudogene features, id = Name (LOC...)   (S. pennellii RefSeq)
ensgene: gene features only, id = ID without 'gene:', no type column (SL4.0, SolTub_3.0 Ensembl gff3)
cds    : Ensembl cds.all FASTA headers; gene span = min..max over its transcripts (ASM51225v2 pepper, no gff)
ensembl: gene, ncRNA_gene, pseudogene; id = ID without 'gene:'  (NIATTr2)
plain  : gene features; id = ID  (SME-HQ)"""
import sys, gzip
p, style = sys.argv[1:3]
if style == 'cds':
    span = {}
    for l in (gzip.open(p, 'rt') if p.endswith('.gz') else open(p)):
        if not l.startswith('>'): continue
        loc = l.split()[2].split(':'); g = l.split('gene:')[1].split()[0]
        s_, a, b, st = loc[2], int(loc[3]), int(loc[4]), '+' if loc[5] == '1' else '-'
        if g in span: span[g] = (s_, min(a, span[g][1]), max(b, span[g][2]), st)
        else: span[g] = (s_, a, b, st)
    for g, (s_, a, b, st) in span.items(): print(f'{g}\t{s_}\t{a}\t{b}\t{st}')
    sys.exit()
f = gzip.open(p, 'rt') if p.endswith('.gz') else open(p)
types = {'ensgene': ('gene',), 'refseq': ('gene', 'pseudogene'), 'ensembl': ('gene', 'ncRNA_gene', 'pseudogene'), 'plain': ('gene',)}[style]
for l in f:
    if l.startswith('#'): continue
    c = l.rstrip('\n').split('\t')
    if len(c) < 9 or c[2] not in types: continue
    at = dict(x.split('=', 1) for x in c[8].split(';') if '=' in x)
    if style == 'refseq': g = at.get('Name') or at['ID']
    elif style in ('ensembl', 'ensgene'): g = at['ID'].replace('gene:', '').replace('gene-', '', 1)
    else: g = at['ID']
    row = [g, c[0], c[3], c[4], c[6]] + ([c[2]] if style not in ('plain', 'ensgene') else [])
    print('\t'.join(row))
