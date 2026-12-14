#!/usr/bin/env python3
"""Apply the pre-registered RNA decision rules (RNA_DECISION_RULES.md) to the 8-species Colab output.
usage: python3 judge_rna.py <unzipped results_all dir> [out.tsv]
Needs targets_meta.json (same folder as this script), the pipeline_v2 call tables and annotation coords."""
import sys, os, csv, json, collections
H = os.path.dirname(os.path.abspath(__file__)); R = sys.argv[1]
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(R, 'rna_judgement.tsv')
MIN_J = 2        # reads for a junction to count as supported
MIN_EXPR = 10    # aligned reads for a locus to count as expressed
META = json.load(open(f'{H}/targets_meta.json'))
# annotated genes per label (for split joins)
calls = {}
for fn in ('/mnt/project-files/pipeline_v2/results/all_calls.tsv', '/mnt/project-files/pipeline_v2/results_outgroup_Os/final/classification.tsv',
           '/mnt/project-files/outgroup_OsAt/pipeline_v2_run3/At/final/classification.tsv'):
    if not os.path.exists(fn): continue
    for r in csv.DictReader(open(fn), delimiter='\t'):
        sp = r.get('species') or r['locus_id'].split('_')[0]
        calls.setdefault((sp, r['seqid'], r['exons_final']), r)
coords = {}
for sp in ('Sp', 'Sl', 'St', 'Sm', 'Ca', 'Na'):
    p = f'/mnt/project-files/pipeline_v2/ref/annotation/{sp}/coords.tsv'
    if os.path.exists(p):
        for l in open(p):
            g, s, a, b, st = l.rstrip('\n').split('\t')[:5]; coords[(sp, g)] = (s, int(a), int(b))
for sp, p in (('Os', '/mnt/project-files/outgroup_OsAt/Os/coords.tsv'),):
    if os.path.exists(p):
        for l in open(p):
            g, s, a, b, st = l.rstrip('\n').split('\t')[:5]; coords[(sp, g)] = (s, int(a), int(b))
# RNA
J = collections.Counter(); runs_by_sp = collections.defaultdict(set)
for r in csv.DictReader(open(f'{R}/junctions_genomic.tsv'), delimiter='\t'):
    J[(r['target'], int(r['intron_start']), int(r['intron_end']))] += int(r['reads'])
cov = collections.Counter()
for r in csv.DictReader(open(f'{R}/coverage.tsv'), delimiter='\t'):
    cov[r['target']] += int(r['aligned_reads']); runs_by_sp[r['run'].split('__')[0]].add(r['run'])
picks = json.load(open(f'{R}/picks.json')) if os.path.exists(f'{R}/picks.json') else {}
TISSUE_SEED = ('seed', 'grain', 'endosperm', 'embryo', 'caryopsis')
def seed_runs(sp): return [x['run_accession'] for x in picks.get(sp, {}).get('runs', []) if any(t in ' '.join(map(str, x.values())).lower() for t in TISSUE_SEED)]
rows = []
for m in META:
    L, sp = m['label'], m['sp']; ex = sorted(tuple(e) for e in m['exons'])
    introns = [(ex[i][1] + 1, ex[i + 1][0] - 1) for i in range(len(ex) - 1)]
    sup = [J.get((L, a, b), 0) for a, b in introns]
    nsup = sum(1 for s in sup if s >= MIN_J); expr = cov.get(L, 0)
    other = {k: c for k, c in J.items() if k[0] == L and (k[1], k[2]) not in introns and c >= MIN_J}
    why = m['why']; call = m['call']; verdict = ''; detail = ''
    micro = [i for i, (a, b) in enumerate(ex) if b - a + 1 <= 15 and 0 < i < len(ex) - 1]
    if expr < MIN_EXPR and not any(sup):
        verdict = 'RNA_no_expression'; detail = f'{expr} reads; keep genome-based call'
    elif 'VYL' in why or (micro and call == 'control/check'):
        i = micro[0] if micro else None
        if i is None: verdict = 'needs_manual'; detail = 'no microexon in model'
        else:
            inc = min(sup[i - 1], sup[i]); skip = J.get((L, ex[i - 1][1] + 1, ex[i + 1][0] - 1), 0)
            # shifted-acceptor/donor variants that skip the microexon (e.g. WRI1-1 GCL form): any junction from exon i-1 end or to exon i+1 start
            alt = sum(c for (t, a, b), c in other.items() if (a == ex[i - 1][1] + 1 or b == ex[i + 1][0] - 1) and (a, b) != (ex[i - 1][1] + 1, ex[i + 1][0] - 1))
            skip_all = skip + alt
            detail = f'include={sup[i-1]}/{sup[i]} skip={skip} shifted_skip={alt}'
            if inc >= MIN_J and skip_all == 0: verdict = 'confirmed_annotation_error' if call != 'control/check' else 'control_ok'
            elif inc >= MIN_J and skip_all >= MIN_J: verdict = 'both_isoforms (VYL isoform missing from annotation; alt. splicing)'
            elif inc == 0 and skip_all >= 3: verdict = 'annotation_supported (VYL-skipping isoform expressed)'
            else: verdict = 'RNA_inconclusive'
            if 'substituted' in why:
                seeds = seed_runs(sp); detail += f' seed_runs={",".join(seeds) or "none"}'
                if verdict.startswith('annotation_supported') and not seeds: verdict += ' [no seed tissue: keep contested]'
    elif 'split' in why:
        r = calls.get((sp, m['seqid'], ','.join(f'{a}-{b}' for a, b in ex)), {})
        genes = [g for g in (r.get('genes_spanned_by_model') or '').split(';') if g]
        def gene_of(pos): return next((g for g in genes if (sp, g) in coords and coords[(sp, g)][1] <= pos <= coords[(sp, g)][2]), None)
        joins = [k for k, (a, b) in enumerate(introns) if gene_of(a - 1) != gene_of(b + 1)]
        js = [sup[k] for k in joins]
        # amendment 2026-12-11: any RNA junction (>=2 reads) that crosses the joining intron and lies inside the model span also joins the two genes
        lo, hi = ex[0][0], ex[-1][1]
        near = [g for (s_, g), (sq, a, b) in coords.items() if s_ == sp and sq == m['seqid'] and b >= lo and a <= hi]
        def gene_any(pos): return next((g for g in near if coords[(sp, g)][1] <= pos <= coords[(sp, g)][2]), None)
        def joins_genes(a, b): ga, gb = gene_any(a - 1), gene_any(b + 1); return ga is not None and gb is not None and ga != gb
        cross = [sum(c for (t, a, b), c in J.items() if t == L and c >= MIN_J and a <= (introns[k][0] + introns[k][1]) // 2 <= b and joins_genes(a, b)) for k in joins]
        detail = f'joining_introns={len(joins)} exact_reads={js} crossing_reads={cross} model_introns {nsup}/{len(introns)}'
        if joins and min(js) >= MIN_J and nsup >= len(introns) / 2: verdict = 'confirmed_annotation_error (split)'
        elif joins and min(cross) >= MIN_J: verdict = 'confirmed_joined_transcript (splice sites differ from model; manual check)'
        elif joins and max(cross) == 0 and expr >= 2 * MIN_EXPR: verdict = 'annotation_supported (separate transcripts)'
        else: verdict = 'RNA_inconclusive'
    elif 'missing_gene' in why:
        detail = f'{expr} reads, introns {nsup}/{len(introns)}'
        if (introns and nsup >= len(introns) / 2) or (not introns and expr >= MIN_EXPR): verdict = 'confirmed_expressed_unannotated_gene'
        else: verdict = 'RNA_inconclusive'
    elif call == 'real_degeneration' or 'in-frame stop' in why:
        detail = f'{expr} reads, introns {nsup}/{len(introns)}, alternative junctions {sum(other.values())}'
        verdict = 'review: alternative splicing may bypass defect' if other else ('transcribed_pseudogene' if expr >= MIN_EXPR else 'degeneration_kept')
    else:   # truncation, missing_exon, extra_sequence (intron retention), other undetermined
        frac = nsup / len(introns) if introns else 0
        detail = f'introns {nsup}/{len(introns)} reads={sup} alt_junctions={sum(other.values())}'
        if introns and frac >= 0.8 and sum(other.values()) <= sum(sup) * 0.2: verdict = 'confirmed_annotation_error' if call != 'control/check' else 'control_ok'
        elif introns and frac >= 0.5: verdict = 'partially_supported (manual check)'
        else: verdict = 'RNA_inconclusive'
    rows.append([sp, L, call, why, verdict, detail, expr, f'{nsup}/{len(introns)}', ';'.join(map(str, sup))])
with open(OUT, 'w') as f:
    f.write('species\ttarget\tv2_call\tv2_reason\trna_verdict\tdetail\taligned_reads\tintrons_supported\treads_per_intron\n')
    for r in rows: f.write('\t'.join(map(str, r)) + '\n')
c = collections.Counter(r[4].split(' ')[0] for r in rows)
print(OUT); [print(f'{v:4d}  {k}') for k, v in c.most_common()]
