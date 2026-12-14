#!/usr/bin/env python3
"""Gene ID cross-reference for the verified AP2/ERF set (annotation with every after-RNA annotation_error locus replaced by its model).
usage: 09_id_crosswalk.py <results dir> <query_proteins.faa> <model_fixes dir> <blast dir> <out dir>"""
import sys, csv, subprocess, collections, os, glob
from Bio import SeqIO
res, qfa, fixdir, bdir, out = sys.argv[1:6]
BIN = os.environ.get('BIN', os.path.dirname(sys.executable))
os.makedirs(out, exist_ok=True)
Q = {r.id: str(r.seq).rstrip('*') for r in SeqIO.parse(qfa, 'fasta')}
rows = list(csv.DictReader(open(f'{res}/calls_after_RNA.tsv'), delimiter='\t'))
allc = {(r['species'], r['locus_id']): r for r in csv.DictReader(open(f'{res}/all_calls.tsv'), delimiter='\t')}
M = {}
for sp in ['Sp', 'Sl', 'St', 'Sm', 'Ca', 'Na']:
    for r in SeqIO.parse(f'{res}/{sp}/final/final_models.faa', 'fasta'): M[(sp, r.id)] = (str(r.seq).rstrip('*'), r.description)
fixes = {}
for f in glob.glob(f'{fixdir}/*.faa'):
    for r in SeqIO.parse(f, 'fasta'):
        loc = '_'.join(r.id.split('_')[:2])
        if loc[:2] in ('Sp', 'Sl', 'St', 'Sm', 'Ca', 'Na') and loc[3] == 'L': fixes[(loc[:2], loc)] = (str(r.seq).replace('*', ''), os.path.basename(f))
ann = collections.defaultdict(list)
for k in Q:
    sp, g = k.split('|', 1)
    if sp in ('Sp', 'Sl', 'St', 'Sm', 'Ca', 'Na'): ann[sp].append(g)
locus_of = {}
for r in rows:
    for g in r['annotated_genes'].split(';'):
        if g: locus_of[(r['species'], g)] = r
V = []   # verified_id, species, annotated genes, locus, call_after_RNA, error_type, model source, seq
for sp in ['Sp', 'Sl', 'St', 'Sm', 'Ca', 'Na']:
    done = set()
    for r in rows:
        if r['species'] != sp or r['call_after_RNA'] != 'annotation_error': continue
        gs = [g for g in r['annotated_genes'].split(';') if g]
        seq, src = fixes.get((sp, r['locus_id']), (M[(sp, r['locus_id'])][0], 'pipeline model'))
        V.append([f'{sp}|{r["locus_id"]}', sp, ';'.join(gs), r['locus_id'], r['call_after_RNA'], allc[(sp, r['locus_id'])]['error_type'], src, seq])
        done.update(gs)
    for g in sorted(ann[sp]):
        if g in done: continue
        r = locus_of.get((sp, g))
        V.append([f'{sp}|{g}', sp, g, r['locus_id'] if r else '', r['call_after_RNA'] if r else 'not a candidate', allc[(sp, r['locus_id'])]['error_type'] if r else '', 'annotation', Q[f'{sp}|{g}']])
with open(f'{out}/verified_set.faa', 'w') as f:
    for v in V: f.write(f'>{v[0]}\n{v[7]}\n')
def best(db):
    o = subprocess.run([f'{BIN}/blastp', '-query', f'{out}/verified_set.faa', '-db', f'{bdir}/{db}', '-outfmt', '6 qseqid sseqid pident length qlen slen bitscore',
                        '-max_target_seqs', '5', '-evalue', '1e-10', '-num_threads', '4'], capture_output=True, text=True, check=True).stdout
    b = {}
    for l in o.splitlines():
        q, s, pid, ln, ql, sl, bit = l.split('\t')
        if q not in b or float(bit) > b[q][3]: b[q] = (s, float(pid), int(ln) / int(ql), float(bit), int(sl))
    return b
DBS = {'St': [('DMv6.1', 'dm61'), ('RefSeq_SolTub3', 'soltub3')], 'Sl': [('ITAG5', 'itag5'), ('RefSeq_SLM_r2.1', 'slm')], 'Ca': [('UCD10X_RefSeq', 'ucd10x')]}
hits = {db: best(db) for db in ['dm61', 'soltub3', 'itag5', 'slm', 'ucd10x', 'at']}
cols = ['verified_id', 'species', 'annotated_genes', 'locus_id', 'call_after_RNA', 'error_type', 'protein_source', 'protein_len',
        'other_release_1', 'other_release_1_hit', 'pident_1', 'qcov_1', 'other_release_2', 'other_release_2_hit', 'pident_2', 'qcov_2',
        'At_best_hit', 'At_pident', 'At_bits']
with open(f'{out}/ID_crosswalk.tsv', 'w') as f:
    w = csv.writer(f, delimiter='\t'); w.writerow(cols)
    for v in V:
        row = v[:7] + [len(v[7])]
        rel = DBS.get(v[1], [])
        for i in range(2):
            if i < len(rel):
                h = hits[rel[i][1]].get(v[0]); row += [rel[i][0], h[0] if h else 'no hit', f'{h[1]:.1f}' if h else '', f'{h[2]:.2f}' if h else '']
            else: row += ['', '', '', '']
        h = hits['at'].get(v[0]); row += [h[0].split('|')[-1] if h else '', f'{h[1]:.1f}' if h else '', f'{h[3]:.0f}' if h else '']
        w.writerow(row)
print(len(V), collections.Counter(v[1] for v in V))
