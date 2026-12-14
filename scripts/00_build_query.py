"""Build the AP2/ERF guide/query protein set (query_proteins.faa) from raw annotation files + v1.1 gene lists.
usage: 00_build_query.py <ann_dir with <sp>/genes.csv> <raw_annotation_dir> <solanaceae_3species_dir> > query_proteins.faa
Order and choice of sequence follow genome_v1/scripts/build_query.py (Sl, St, At pep.all; Ca = longest translated CDS per
gene; Sp RefSeq protein.faa, Sm SME-HQ pep, Na NIATTr2 pep.all; transcript from genes.csv)."""
import sys, gzip, csv, re
from Bio.Seq import Seq
ann, raw, z3 = sys.argv[1:4]
def op(p): return gzip.open(p, 'rt') if p.endswith('.gz') else open(p)
def fa(p):
    d = {}; k = None
    for l in op(p):
        l = l.rstrip()
        if l.startswith('>'):
            m = re.search(r'transcript:(\S+)', l); k = m.group(1) if m else l[1:].split()[0]; d[k] = []
        elif k: d[k].append(l)
    return {k: ''.join(v).rstrip('*') for k, v in d.items()}
def genes(sp): return list(csv.DictReader(open(f'{ann}/{sp}/genes.csv', encoding='utf-8-sig')))
out = sys.stdout; n = 0
peps = {'Sl': f'{raw}/Sl/Solanum_lycopersicum.SL4.0.pep.all.fa.gz', 'St': f'{raw}/St/Solanum_tuberosum.SolTub_3.0.pep.all.fa.gz',
        'At': f'{raw}/At/Arabidopsis_thaliana.TAIR10.pep.all.fa.gz'}
for sp, p in peps.items():
    seqs = fa(p)
    for r in genes(sp):
        t = r['transcript']
        s = seqs.get(t) or seqs.get('CDS-' + t) or next((v for k, v in seqs.items() if k.endswith(t)), None)
        if s is None: print('missing', sp, t, file=sys.stderr); continue
        out.write(f'>{sp}|{r["gene"]}\n{s}\n'); n += 1
cds = {}; k = None
for l in op(f'{raw}/Ca/Capsicum_annuum.ASM51225v2.cds.all.fa.gz'):
    l = l.rstrip()
    if l.startswith('>'): k = re.search(r'gene:(\S+)', l).group(1); cds.setdefault(k, []).append('')
    else: cds[k][-1] += l
for r in genes('Ca'):
    if r['gene'] in cds:
        best = max((str(Seq(c[:len(c) // 3 * 3]).translate()).rstrip('*') for c in cds[r['gene']]), key=len)
        out.write(f'>Ca|{r["gene"]}\n{best}\n'); n += 1
    else: print('Ca missing', r['gene'], file=sys.stderr)
for sp, pf in (('Sp', f'{z3}/03_Solanum_pennellii_SPENNV200/protein.faa'), ('Sm', f'{z3}/01_Solanum_melongena_HQ-1315/04.SME-HQ-pep.fasta'),
               ('Na', f'{z3}/02_Nicotiana_attenuata_NIATTr2/Nicotiana_attenuata.NIATTr2.pep.all.fa.gz')):
    d = fa(pf)
    for r in genes(sp):
        t = r['transcript']
        if t in d: out.write(f'>{sp}|{r["gene"]}\n{d[t]}\n'); n += 1
        else: print('missing', sp, t, file=sys.stderr)
print('written', n, file=sys.stderr)
