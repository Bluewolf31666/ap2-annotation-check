#!/usr/bin/env python3
"""Primary-alignment read counts (MAPQ >= 1) per annotated gene inside each 8-species RNA target region.
usage: 07a_gene_reads.py <targets_all.fa> <bam dir> <annotation dir> <out.tsv>"""
import sys, glob, pysam, os
tfa, bdir, adir, out = sys.argv[1:5]
reg = {}
for l in open(tfa):
    if l.startswith('>'):
        n, c = l[1:].split()[:2]; ch, ab = c.rsplit(':', 1); a, b = map(int, ab.split('-')); reg[n] = (ch, a, b)
w = open(out, 'w'); w.write('species\ttarget\tgene\tprimary_reads\n')
for t, (ch, a, b) in sorted(reg.items()):
    sp = t.split('_')[0]; cf = f'{adir}/{sp}/coords.tsv'
    if not os.path.exists(cf): continue
    bams = sorted(glob.glob(f'{bdir}/{sp}__*.bam'))
    for l in open(cf):
        p = l.rstrip('\n').split('\t')
        if len(p) < 5 or not p[2].isdigit() or p[1] != ch: continue
        x, y = int(p[2]), int(p[3])
        if not (x < b and y > a): continue
        n = 0
        for bam in bams:
            for rd in pysam.AlignmentFile(bam).fetch(t, max(0, x - a), min(b, y) - a + 1):
                if not (rd.is_secondary or rd.is_supplementary) and rd.mapping_quality >= 1: n += 1
        w.write(f'{sp}\t{t}\t{p[0]}\t{n}\n')
