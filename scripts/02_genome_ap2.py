#!/usr/bin/env python3
"""Stage 2b: collect candidate loci from the genome scan and the cross-species alignments.

Inputs per species: PF00847 hits on the 6-frame ORFs (ap2_orf.domtbl), miniprot alignments of the query set (mp.gff),
annotated gene coordinates and the AP2/ERF gene list.
Outputs (out_dir): domain_hits.csv, unannotated_loci.csv, model_vs_genome.csv, summary.txt

usage: 02_genome_ap2.py <code> <work_dir> <coords.tsv> <genes.csv> <restore_flags.csv> <out_dir>
coords.tsv columns: gene_id seqid start end strand
"""
import sys, re, csv, os, collections

code, work, coords_p, genes_csv, flags_p, out = sys.argv[1:7]
os.makedirs(out, exist_ok=True)
AP2TYPE = {'AP2-R1', 'AP2-R2', 'AP2-single'}

# ---------- annotation ----------
genes = {}
by_seq = collections.defaultdict(list)
for l in open(coords_p):
    g, s, a, b, st = l.rstrip('\n').split('\t')[:5]
    genes[g] = (s, int(a), int(b), st)
    by_seq[s].append((int(a), int(b), st, g))
for s in by_seq: by_seq[s].sort()

def overlapping(seq, a, b, strand=None):
    r = []
    for ga, gb, st, g in by_seq.get(seq, []):
        if ga > b: break
        if gb >= a and (strand is None or st == strand): r.append(g)
    return r

ann = {}
for r in csv.DictReader(open(genes_csv, encoding='utf-8-sig')):
    cls = r['domain_class(nearest At ref)'].split(';')
    ann[r['gene']] = dict(n=int(r['n_domains']), cls=cls, len=int(r['length_aa']),
                          ap2=bool(AP2TYPE & set(cls)), single=r['single_domain_AP2type'])
flags = collections.defaultdict(list)
if os.path.exists(flags_p):
    for r in csv.DictReader(open(flags_p, encoding='utf-8-sig')):
        if r['species'] == code: flags[r['gene']].append(r['type'])

# ---------- 6-frame domain hits ----------
hits = []
for l in open(os.path.join(work, 'ap2_orf.domtbl')):
    if l.startswith('#'): continue
    p = l.split()
    iE, score = float(p[12]), float(p[13])
    if iE >= 1e-3: continue
    orf = p[0]; seq = orf.rsplit('_', 1)[0]
    m = re.search(r'\[(\d+) - (\d+)\]', l); s0, e0 = int(m.group(1)), int(m.group(2))
    ea, eb = int(p[19]), int(p[20])  # envelope aa
    if s0 <= e0:
        strand = '+'; a = s0 + (ea - 1) * 3; b = s0 + eb * 3 - 1
    else:
        strand = '-'; b = s0 - (ea - 1) * 3; a = s0 - eb * 3 + 1
    hits.append(dict(seq=seq, start=a, end=b, strand=strand, score=score, iE=iE,
                     hmm_from=int(p[15]), hmm_to=int(p[16]), orf=orf, orf_len=int(p[2])))
for h in hits:
    gs = overlapping(h['seq'], h['start'], h['end'], h['strand'])
    h['gene'] = ';'.join(gs)
    h['in_ap2_list'] = ';'.join(g for g in gs if g in ann)
with open(os.path.join(out, 'domain_hits.csv'), 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['seqid', 'start', 'end', 'strand', 'score', 'iEvalue', 'hmm_from', 'hmm_to',
                                   'orf_aa', 'annotated_gene', 'gene_in_AP2_list'])
    for h in sorted(hits, key=lambda x: (x['seq'], x['start'])):
        w.writerow([h['seq'], h['start'], h['end'], h['strand'], h['score'], h['iE'], h['hmm_from'], h['hmm_to'],
                    h['orf_len'], h['gene'], h['in_ap2_list']])

# ---------- miniprot ----------
aln = {}
last_cs = ''
for l in open(os.path.join(work, 'mp.gff')):
    if l.startswith('##PAF'):
        m = re.search(r'cs:Z:(\S+)', l); last_cs = m.group(1) if m else ''; continue
    if l.startswith('#'): continue
    p = l.rstrip('\n').split('\t')
    if len(p) < 9: continue
    at = dict(x.split('=', 1) for x in p[8].split(';') if '=' in x)
    if p[2] == 'mRNA':
        t = at['Target'].split()
        cur_id = len(aln)  # miniprot IDs restart in every genome chunk: key by order, not by ID
        aln[cur_id] = dict(seq=p[0], start=int(p[3]), end=int(p[4]), strand=p[6], q=t[0], qs=int(t[1]), qe=int(t[2]),
                             ident=float(at.get('Identity', 0)), fs=int(at.get('Frameshift', 0)),
                             stop=int(at.get('StopCodon', 0)), rank=int(at.get('Rank', 1)), nexon=0, cds=[],
                             istop=len(re.findall(r'\*(?:taa|tag|tga)[A-Z]', last_cs)))
    elif p[2] == 'CDS':
        a = aln[cur_id]; a['nexon'] += 1; a['cds'].append((int(p[3]), int(p[4])))
qlen = {}
qp = os.environ['QUERY']; k = None
for l in open(qp):
    if l.startswith('>'): k = l[1:].strip(); qlen[k] = 0
    else: qlen[k] += len(l.strip())
qinfo = {}  # query -> is AP2-type (from its own species genes.csv or tree)
ANN = os.environ['ANN_DIR']
for sp in ('Sl', 'St', 'At', 'Sp', 'Sm', 'Na', 'Ca'):
    p = f'{ANN}/{sp}/genes.csv'
    for r in csv.DictReader(open(p, encoding='utf-8-sig')):
        cls = set(r['domain_class(nearest At ref)'].split(';'))
        qinfo[f'{sp}|{r["gene"]}'] = (';'.join(sorted(cls)), int(r['n_domains']))
for a in aln.values():
    a['qlen'] = qlen.get(a['q'], 0); a['cov'] = (a['qe'] - a['qs'] + 1) / max(a['qlen'], 1)
    a['qsp'] = a['q'].split('|')[0]
    a['genes'] = overlapping(a['seq'], a['start'], a['end'], a['strand'])
    a['qcls'] = qinfo.get(a['q'].replace('_trim',''), ('?', 0))[0]

# unannotated loci: domain hits outside all genes + good AP2-type alignments outside genes
un = []
for h in hits:
    if not h['gene']:
        un.append(['domain_hit', h['seq'], h['start'], h['end'], h['strand'], f"score={h['score']}", ''])
for a in aln.values():
    if a['qsp'] == code or a['genes'] or a['rank'] != 1: continue
    if a['ident'] >= 0.5 and a['cov'] >= 0.5:
        un.append(['protein_alignment', a['seq'], a['start'], a['end'], a['strand'],
                   f"{a['q']} ident={a['ident']} cov={a['cov']:.2f} fs={a['fs']} istop={a['istop']}", a['qcls']])
# cluster
un.sort(key=lambda x: (x[1], x[4], x[2]))
clusters = []
for u in un:
    if clusters and clusters[-1]['seq'] == u[1] and clusters[-1]['strand'] == u[4] and u[2] <= clusters[-1]['end'] + 5000:
        c = clusters[-1]; c['end'] = max(c['end'], u[3]); c['items'].append(u)
    else:
        clusters.append(dict(seq=u[1], start=u[2], end=u[3], strand=u[4], items=[u]))
with open(os.path.join(out, 'unannotated_loci.csv'), 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['locus', 'seqid', 'start', 'end', 'strand', 'n_domain_hits', 'n_protein_aln',
                                   'best_alignment', 'query_classes', 'min_frameshift+inframe_stop'])
    for i, c in enumerate(clusters, 1):
        dh = [x for x in c['items'] if x[0] == 'domain_hit']; pa = [x for x in c['items'] if x[0] == 'protein_alignment']
        best = max(pa, key=lambda x: float(re.search(r'ident=([\d.]+)', x[5]).group(1)), default=None)
        fsst = min((int(re.search(r'fs=(\d+)', x[5]).group(1)) + int(re.search(r'istop=(\d+)', x[5]).group(1)) for x in pa), default='')
        w.writerow([f'{code}_U{i:03d}', c['seq'], c['start'], c['end'], c['strand'], len(dh), len(pa),
                    best[5] if best else '', ';'.join(sorted({x[6] for x in pa if x[6]})), fsst])

# model vs genome for AP2-type / flagged / single-domain genes
rows = []
targets = [g for g in ann if ann[g]['ap2'] or g in flags]
for g in targets:
    if g not in genes: continue
    s, ga, gb, st = genes[g]
    cand = [a for a in aln.values() if a['seq'] == s and a['strand'] == st and a['start'] <= gb and a['end'] >= ga
            and a['qsp'] != code]
    if not cand: rows.append([g, ';'.join(ann[g]['cls']), ann[g]['n'], ann[g]['len'], ';'.join(flags.get(g, [])),
                              s, ga, gb, st] + [''] * 10); continue
    best = max(cand, key=lambda a: a['ident'] * a['cov'])
    up = (ga - best['start']) if st == '+' else (best['end'] - gb)
    down = (best['end'] - gb) if st == '+' else (ga - best['start'])
    other = [x for x in genes if x != g and genes[x][0] == s and genes[x][3] == st and genes[x][1] <= best['end'] and genes[x][2] >= best['start']]
    rows.append([g, ';'.join(ann[g]['cls']), ann[g]['n'], ann[g]['len'], ';'.join(flags.get(g, [])), s, ga, gb, st,
                 best['q'], best['qcls'], qinfo.get(best['q'].replace('_trim',''), ('', ''))[1], best['ident'], f"{best['cov']:.2f}",
                 best['fs'], best['istop'], best['stop'], max(up, 0), max(down, 0), ';'.join(other)])
with open(os.path.join(out, 'model_vs_genome.csv'), 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['gene', 'class', 'n_domains_model', 'len_aa', 'restore_flags', 'seqid', 'start', 'end', 'strand',
                'best_query', 'query_class', 'query_n_domains', 'identity', 'query_cov', 'frameshifts', 'inframe_stops', 'ends_at_stop',
                'aln_extends_upstream_nt', 'aln_extends_downstream_nt', 'other_models_spanned'])
    w.writerows(rows)

with open(os.path.join(out, 'summary.txt'), 'w') as f:
    n_in = sum(1 for h in hits if h['in_ap2_list']); n_other = sum(1 for h in hits if h['gene'] and not h['in_ap2_list'])
    f.write(f'species\t{code}\ngenomic_domain_hits(iE<1e-3)\t{len(hits)}\n in_annotated_AP2_genes\t{n_in}\n'
            f' in_other_annotated_genes\t{n_other}\n outside_genes\t{len(hits)-n_in-n_other}\n'
            f'unannotated_loci\t{len(clusters)}\n')
    genes_with_hit = {g for h in hits for g in h['in_ap2_list'].split(';') if g}
    f.write(f'annotated_AP2_genes\t{len(ann)}\n with_genomic_domain_hit\t{len(genes_with_hit & set(ann))}\n')
    nohit = sorted(set(g for g in ann if g in genes) - genes_with_hit)
    f.write(f' without_hit\t{len(nohit)}\t{",".join(nohit)}\n')
    f.write(f' missing_coords\t{",".join(g for g in ann if g not in genes)}\n')
print(open(os.path.join(out, 'summary.txt')).read())
