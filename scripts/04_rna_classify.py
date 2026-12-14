#!/usr/bin/env python3
"""Stage 4: refine models with RNA junctions and classify each locus.

annotation_error   intact model that merges annotated genes (split model; >= 2 guide species), lies outside all
                   annotated genes (missing gene), gains domain sequence over the annotation, or adds the preset microexon
undetermined       as above, but RNA covers the locus and supports < half of the model introns, the model needs an
                   assumed gap length, fails model QC, is a repeated-domain ORF or a domain fragment, or the annotation
                   carries a same-length substitute for the microexon motif
real_degeneration  no guide gives an intact model and no complete annotated gene explains the locus
consistent         everything else

usage: 04_rna_classify.py <code> <genome.fa> <stage3_out> <ann_dir> <query.faa> <AP2.hmm> <junctions.tsv> <targets_dir> <out_dir>
"""
import sys, os, re, csv, glob, subprocess, tempfile, collections, difflib
import pysam
from Bio.Seq import Seq

code, genome_p, s3, ann_dir, query_p, hmm_p, junc_p, tdir, out = sys.argv[1:10]
BIN = os.environ.get('BIN', os.path.dirname(sys.executable))
NONDM = set(os.environ.get('NONDM_RUNS', 'St__SRR35978973,St__SRR35978975').split(','))
MIN_READS = 2
MX_MOTIF = os.environ.get('MICROEXON_MOTIF', '[VI][YF][LM]')   # preset AP2-VYL
GUIDE_QC = os.environ.get('GUIDE_QC', '1') == '1'
MIN_HMM_GAIN = int(os.environ.get('MIN_HMM_GAIN', 20))    # PF00847 HMM positions (of 57) that the model must add to count as a domain gain
MAX_INTRON = int(os.environ.get('MAX_INTRON', 25000))
MIN_NEWGENE_FRAC = float(os.environ.get('MIN_NEWGENE_FRAC', 0.7))  # a missing-gene call needs >= this fraction of the guide length
MODEL_QC = os.environ.get('MODEL_QC', '1') == '1'   # model QC rules (length cap, start Met, complete-annotation retention)
MIN_MERGE_SPECIES = 2  # a split-model call needs intact merged models from >= 2 guide species
os.makedirs(out, exist_ok=True)
fa = pysam.FastaFile(genome_p)
def fa_seq_site(ch, st, intron):
    # first two intron bases on the gene strand (donor dinucleotide)
    a, b = intron
    return fa.fetch(ch, a - 1, a + 1).upper() if st == '+' else str(Seq(fa.fetch(ch, b - 2, b).upper()).reverse_complement())
def rc(s): return str(Seq(s).reverse_complement())
def tr(s): return str(Seq(s[:len(s) // 3 * 3]).translate())
def rd_fa(p):
    d = {}; k = None
    for l in open(p):
        l = l.strip()
        if l.startswith('>'): k = l[1:].split()[0]; d[k] = ''
        elif k: d[k] += l
    return {a: b.rstrip('*') for a, b in d.items()}
query = rd_fa(query_p)
genes_c = {}
for l in open(f'{ann_dir}/{code}/coords.tsv'):
    x = l.rstrip('\n').split('\t'); genes_c[x[0]] = (int(x[2]), int(x[3]))
ann_n = {}
for r_ in csv.DictReader(open(f'{ann_dir}/{code}/genes.csv', encoding='utf-8-sig')): ann_n[r_['gene']] = int(r_['n_domains'])

# ---- RNA junctions in genome coordinates ----
reg = {}
for f in glob.glob(f'{tdir}/targets_*.fa'):
    for l in open(f):
        if l.startswith('>'):
            n, c = l[1:].split()[:2]; ch, ab = c.rsplit(':', 1); a, b = map(int, ab.split('-')); reg[n] = (ch, a, b)
J = collections.defaultdict(lambda: [0, 0])   # (seq, a, b) -> [all reads, DM/same-genotype reads]
tested = []                                    # genome regions covered by RNA targets of this species
for n, (ch, a, b) in reg.items():
    if n.startswith(code + '_'): tested.append((ch, a, b, n))
if os.path.exists(junc_p):
    for r in csv.DictReader(open(junc_p), delimiter='\t'):
        if not r['target'].startswith(code + '_') or r['run'].split('__')[0] != code: continue
        ch, a, b = reg[r['target']]
        k = (ch, a + int(r['intron_start_in_target']) - 1, a + int(r['intron_end_in_target']) - 1)
        J[k][0] += int(r['reads'])
        if r['run'] not in NONDM: J[k][1] += int(r['reads'])

EXON = collections.Counter()
cov_p = os.environ.get('RNA_COVERAGE', '')
if cov_p and os.path.exists(cov_p):
    for r_ in csv.DictReader(open(cov_p), delimiter='\t'):
        if r_['target'].startswith(code + '_') and r_['run'].split('__')[0] == code: EXON[r_['target']] += int(r_['exon_clean_wg'])

def motif(seq, a, b, strand):
    s = fa.fetch(seq, a - 1, b).upper()
    if strand == '-': s = rc(s)
    return s[:2] + '-' + s[-2:]
CANON = {'GT-AG', 'GC-AG', 'AT-AC'}
def rna_introns(seq, lo, hi, strand):
    return {(a, b): v for (s, a, b), v in J.items() if s == seq and a >= lo and b <= hi and v[0] >= MIN_READS
            and motif(seq, a, b, strand) in CANON}

def model_prot(seq, exons, strand):
    nt = ''.join(fa.fetch(seq, a - 1, b).upper() for a, b in exons)
    if strand == '-': nt = rc(nt)
    p = tr(nt); body = p[:-1] if p.endswith('*') else p
    return p.rstrip('*'), len(nt) % 3 == 0 and '*' not in body

def introns_of(ex): return [(b1 + 1, a2 - 1) for (a1, b1), (a2, b2) in zip(ex, ex[1:])]
def exons_from(start, end, introns):
    ex = []; pos = start
    for a, b in sorted(introns): ex.append((pos, a - 1)); pos = b + 1
    ex.append((pos, end)); return ex

def rna_refine(seq, exons, strand):
    lo, hi = exons[0][0], exons[-1][1]
    R = rna_introns(seq, lo - 30, hi + 30, strand)
    if not R: return exons, []
    ints = introns_of(exons); new = []; notes = []
    for a, b in ints:
        if (a, b) in R: new.append((a, b)); continue
        # chain of RNA introns spanning this model intron
        c = sorted(k for k in R if k[0] >= a - 30 and k[1] <= b + 30 and k[1] > a and k[0] < b)
        best = None
        def chains(cur, last_end):
            nonlocal best
            if cur and abs(cur[-1][1] - b) <= 30:
                sc = sum(R[k][0] for k in cur)
                if best is None or sc > best[0]: best = (sc, list(cur))
            for k in c:
                if (not cur and abs(k[0] - a) <= 30) or (cur and k[0] > last_end + 1):
                    if len(cur) < 3: chains(cur + [k], k[1])
        chains([], 0)
        if best and best[1] != [(a, b)]:
            new.extend(best[1]); notes.append(f'{a}-{b}->' + '+'.join(f'{x}-{y}' for x, y in best[1]))
        else: new.append((a, b))
    ex2 = exons_from(lo, hi, new)
    # exon skipping: one RNA intron spanning several model introns whose inner introns have no RNA support
    ints2 = introns_of(ex2)
    for (a, b), v in sorted(R.items(), key=lambda x: -x[1][0]):
        i = [k for k, x in enumerate(ints2) if abs(x[0] - a) <= 30]; j = [k for k, x in enumerate(ints2) if abs(x[1] - b) <= 30]
        if i and j and j[0] > i[0] and not any(x in R for x in ints2[i[0]:j[0] + 1]):
            ex3 = exons_from(lo, hi, ints2[:i[0]] + [(a, b)] + ints2[j[0] + 1:])
            if model_prot(seq, ex3, strand)[1]:
                ex2 = ex3; ints2 = introns_of(ex2); notes.append(f'skip_exon_by_RNA:{a}-{b}')
    # intron retention: RNA introns inside an exon
    for (a, b), v in sorted(R.items(), key=lambda x: -x[1][0]):
        for (ea, eb) in ex2:
            if ea + 3 <= a and b <= eb - 3:
                ex3 = exons_from(lo, hi, sorted(introns_of(ex2) + [(a, b)]))
                if model_prot(seq, ex3, strand)[1]: ex2 = ex3; notes.append(f'splice_out:{a}-{b}')
                break
    return ex2, notes

# ---- domain counting ----
def ndomains(prots):
    with tempfile.TemporaryDirectory() as td:
        with open(f'{td}/p.faa', 'w') as f:
            for k, v in prots.items(): f.write(f'>{k}\n{v.replace("*", "X")}\n')
        subprocess.run([f'{BIN}/hmmsearch', '-E', '1', '--domE', '1', '--domtblout', f'{td}/d', '--noali', hmm_p, f'{td}/p.faa'],
                       stdout=subprocess.DEVNULL, check=True)
        n = collections.Counter(); cov = collections.Counter()
        for l in open(f'{td}/d'):
            x = l.split()
            if l[0] != '#' and float(x[12]) < 1e-3: n[x[0]] += 1; cov[x[0]] += int(x[16]) - int(x[15]) + 1
    return {k: n.get(k, 0) for k in prots}, {k: cov.get(k, 0) for k in prots}

# ---- read stage-3 best models ----
rows = list(csv.DictReader(open(f'{s3}/best_models.tsv'), delimiter='\t'))
s3prot = rd_fa(f'{s3}/best_models.faa')
for r in rows:
    r['exons_g'] = [tuple(map(int, x.split('-'))) for x in r['exons'].split(',')]
    r['prot_g'] = s3prot[r['locus_id']]
    r['ex_final'], r['rna_notes'] = r['exons_g'], []
    ch, st = r['seqid'], r['strand']
    lo, hi = r['exons_g'][0][0], r['exons_g'][-1][1]
    r['rna_target'] = ';'.join(n for c, a, b, n in tested if c == ch and a <= hi and b >= lo)
    if r['rna_target'] and r['intact'] == 'True' and r['variant'] == 'orig':
        ex2, notes = rna_refine(ch, r['exons_g'], st)
        if notes and ex2 != r['exons_g']:
            p, ok = model_prot(ch, ex2, st)
            if ok: r['ex_final'], r['rna_notes'], r['prot_rna'] = ex2, notes, p
            else: r['rna_notes'] = notes + ['rejected:not_intact']
    r['prot'], _ = model_prot(ch, r['ex_final'], st)
    if r['intact'] != 'True' or r['variant'] != 'orig': r['prot'] = r['prot_g']   # gap-edited models: keep stage-3 protein

allp = {r['locus_id']: r['prot'] for r in rows}
genes_needed = {g for r in rows for g in r['genes_spanned_by_model'].split(';') if g}
allp.update({f'ANN|{g}': query[f'{code}|{g}'] for g in genes_needed if f'{code}|{g}' in query})
nd, hcov = ndomains(allp)

# ---- classify; one output row per distinct final model ----
seen = {}
for r in rows:
    key = (r['seqid'], r['strand'], tuple(r['ex_final']))
    if key in seen:
        seen[key]['annotated_genes'] += ';' + r['annotated_genes']; continue
    seen[key] = r
final = list(seen.values())
# merge loci whose models span the same >= 2 annotated genes and overlap by >= DUP_OVERLAP of the shorter CDS;
# keep the model with fewer QC issues
DUP_OVERLAP = float(os.environ.get('DUP_OVERLAP', 0.9))
def cds_len(ex): return sum(b - a + 1 for a, b in ex)
def cds_ovl(e1, e2): return sum(max(0, min(b1, b2) - max(a1, a2) + 1) for a1, b1 in e1 for a2, b2 in e2)
def spanned(r): return frozenset(g for g in r['genes_spanned_by_model'].split(';') if g)
def pref(r):
    return (not r.get('unsupported_microexons'), r['intact'] == 'True', int(r.get('ndom', 0) or 0), [-ord(c) for c in r['locus_id']])
merged = True
while merged:
    merged = False
    for i, r1 in enumerate(final):
        for r2 in final[i + 1:]:
            if (r1['seqid'], r1['strand']) != (r2['seqid'], r2['strand']) or len(spanned(r1)) < 2 or spanned(r1) != spanned(r2): continue
            if cds_ovl(r1['ex_final'], r2['ex_final']) < DUP_OVERLAP * min(cds_len(r1['ex_final']), cds_len(r2['ex_final'])): continue
            keep, drop = (r1, r2) if pref(r1) >= pref(r2) else (r2, r1)
            a = sorted([keep, drop], key=lambda r: r['locus_id'])
            keep['annotated_genes'] = a[0]['annotated_genes'] + ';' + a[1]['annotated_genes']
            final = [r for r in final if r is not drop]; merged = True; break
        if merged: break
for r in final:
    ch, st = r['seqid'], r['strand']; ex = r['ex_final']; ints = introns_of(ex)
    sup = [J.get((ch, a, b), [0, 0]) for a, b in ints]
    r['n_introns'] = len(ints); r['rna_supported'] = sum(1 for s in sup if s[0] > 0)
    r['rna_supported_samegenotype'] = sum(1 for s in sup if s[1] > 0)
    lo, hi = ex[0][0], ex[-1][1]
    r['rna_antisense_junctions'] = sum(1 for (s, a, b), v in J.items() if s == ch and a >= lo and b <= hi
                                       and motif(ch, a, b, '+' if st == '-' else '-') in CANON and motif(ch, a, b, st) not in CANON)
    r['ndom_final'] = nd[r['locus_id']]; r['hmm_cov_final'] = hcov[r['locus_id']]
    r['hmm_cov_annotation'] = ';'.join(str(hcov.get(f'ANN|{g}', '')) for g in r['genes_spanned_by_model'].split(';') if g)
    gs = [g for g in r['genes_spanned_by_model'].split(';') if g]
    ann_nd = [max(nd.get(f'ANN|{g}') or 0, ann_n.get(g, 0)) if f'{code}|{g}' in query or g in ann_n else None for g in gs]
    r['ndom_annotation'] = ';'.join(str(x) for x in ann_nd)
    ap = [query.get(f'{code}|{g}', '') for g in gs]
    r['len_annotation'] = ';'.join(str(len(x)) for x in ap)
    intact = r['intact'] == 'True'
    gap = r['variant'] != 'orig'
    etype = []
    note = ''
    if not intact and gs and all(x is not None for x in ann_nd) and r['ndom_final'] <= max(ann_nd):
        call = 'consistent'; note = 'no intact cross-species model; annotation retained'
    elif not intact and MODEL_QC and any(x is not None for x in ann_nd) and any(
            nd_ is not None and hcov.get(f'ANN|{g}', 0) >= r['hmm_cov_final'] and len(a_) >= MIN_NEWGENE_FRAC * len(query.get(r['guide'], ''))
            for g, nd_, a_ in zip(gs, ann_nd, ap)):
        # broken model (fused neighbour or split domain hits) but a complete annotated gene: not a degeneration
        call = 'consistent'; note = 'no intact cross-species model (fused neighbour/split domain hits); complete annotation retained'
    elif not intact:
        call = 'real_degeneration'
        why = []
        if int(r['stops']): why.append(f'{r["stops"]} in-frame stop')
        if int(r['miniprot_fs']): why.append(f'{r["miniprot_fs"]} frameshift')
        if r['noncanon_sites']: why.append('non-canonical splice ' + r['noncanon_sites'])
        if r['mod3'] != '0': why.append('CDS not multiple of 3')
        etype.append('; '.join(why))
    else:
        if not gs: etype.append('missing_gene')
        elif len(gs) >= 2 and any(genes_c[x][0] <= genes_c[y][0] and genes_c[y][1] <= genes_c[x][1] for x in gs for y in gs if x != y):
            note = 'model spans co-located/nested annotated genes (' + ';'.join(gs) + '); not called a split'
        elif len(gs) >= 2:
            # merging genes counts only if the merged model keeps at least the domain content of every part
            if hcov[r['locus_id']] >= max(hcov.get(f'ANN|{g}', 0) for g in gs) - 5:
                nsp = len([x for x in r['merge_support_species'].split(';') if x])
                etype.append('split_model' if nsp >= MIN_MERGE_SPECIES else f'split_model? (merge supported by {nsp} guide species)')
        elif ann_nd[0] is not None and (r['ndom_final'] > ann_nd[0] or hcov[r['locus_id']] - hcov.get(f'ANN|{gs[0]}', 0) >= MIN_HMM_GAIN):
            a, m = ap[0], r['prot']
            sm = difflib.SequenceMatcher(None, a, m, autojunk=False)
            for op, a1, a2, b1, b2 in sm.get_opcodes():
                if op != 'equal' and b2 - b1 - (a2 - a1) in (2, 3, 4, 5) and re.search(MX_MOTIF, m[max(0, b1 - 2):b2 + 2]):
                    etype.append('missing_VYL_microexon'); continue
                if op == 'equal' or max(a2 - a1, b2 - b1) < 10: continue
                if b1 == 0 and op in ('insert', 'replace'): etype.append("5'_truncation")
                elif b2 == len(m) and op in ('insert', 'replace'): etype.append("3'_truncation")
                elif op == 'insert' or (op == 'replace' and b2 - b1 > a2 - a1): etype.append('missing_exon')
                elif op == 'delete' or (op == 'replace' and a2 - a1 > b2 - b1): etype.append('extra_sequence(intron_retention?)')
                else: etype.append('internal_difference')
            etype = sorted(set(etype)) or ['domain_gain']
        if not etype and len(gs) == 1 and ap[0]:
            sm = difflib.SequenceMatcher(None, ap[0], r['prot'], autojunk=False)
            for op, a1, a2, b1, b2 in sm.get_opcodes():
                if op in ('insert', 'replace') and (b2 - b1) - (a2 - a1) in (2, 3, 4) and re.search(MX_MOTIF, r['prot'][max(0, b1 - 2):b2 + 2]) \
                        and not re.search(MX_MOTIF, ap[0][max(0, a1 - 2):a2 + 2]):
                    etype.append('missing_VYL_microexon'); break
            if not etype and GUIDE_QC:
                # annotation has >= 5 extra residues (intron fragment) where the model has the motif
                ops = [o for o in sm.get_opcodes() if o[0] != 'equal']
                for mm in re.finditer(MX_MOTIF + 'G', r['prot']):
                    near = [o for o in ops if o[3] <= mm.end() + 3 and o[4] >= mm.start() - 3]
                    if not near: continue
                    a_lo = min(o[1] for o in near); a_hi = max(o[2] for o in near)
                    if re.search(MX_MOTIF + 'G', ap[0][max(0, a_lo - 3):a_hi + 4]): continue
                    extra = sum(o[2] - o[1] for o in near) - sum(o[4] - o[3] for o in near)
                    if extra >= 5: etype.append('missing_VYL_microexon(intron fragment in annotation)')
                    break
            if not etype:
                # same-length substitute for the motif (shifted splice site): left undetermined
                for op, a1, a2, b1, b2 in sm.get_opcodes():
                    if op == 'replace' and max(b2 - b1, a2 - a1) <= 15 and re.search(MX_MOTIF, r['prot'][max(0, b1 - 1):b2 + 1]) \
                            and not re.search(MX_MOTIF + 'G', ap[0][max(0, a1 - 2):a2 + 3]):   # 'IFMLE' is not the motif
                        etype.append('VYL_substituted(splice-site shift)'); break
        call = 'annotation_error' if etype else 'consistent'
        if 'VYL_substituted(splice-site shift)' in etype: call = 'undetermined'
        if etype == ['missing_gene'] and (r['ndom_final'] == 0 or len(r['prot']) < MIN_NEWGENE_FRAC * len(query.get(r['guide'], ''))):
            # an unannotated ORF with no complete AP2/ERF domain or much shorter than its guide is a fragment, not a missing gene
            call = 'undetermined'; etype = [f'domain fragment (no domain or < {MIN_NEWGENE_FRAC:.0%} of guide length)']
        qc = []
        if any(b - a + 1 > MAX_INTRON for a, b in ints): qc.append(f'intron > {MAX_INTRON // 1000} kb')
        if any(b - a + 1 < 9 for a, b in ex[1:-1]): qc.append('internal exon < 9 nt')
        if r.get('unsupported_microexons'): qc.append('non-motif microexon found with one guide species only (' + r['unsupported_microexons'] + ')')
        # an insertion inside the first domain that the annotation lacks and that is not the motif: possible copied guide error
        if GUIDE_QC and len(gs) == 1 and ap[0] and len(r['prot']) > len(ap[0]) and r.get('domains') and r['ndom_final'] >= 2:
            d1 = [int(x) for x in r['domains'].split(';')[0].split(':')[0].split('-')]
            for op, a1, a2, b1, b2 in difflib.SequenceMatcher(None, ap[0], r['prot'], autojunk=False).get_opcodes():
                if op in ('insert', 'replace') and (b2 - b1) - (a2 - a1) >= 3 and d1[0] - 1 <= b1 <= d1[1] \
                        and not re.search(MX_MOTIF, r['prot'][max(0, b1 - 2):b2 + 2]):
                    # note only: real missing exons look the same
                    note = (note + '; ' if note else '') + f'QC flag: insertion inside R1 absent from annotation ({r["prot"][b1:b2]})'; break
        if os.environ.get('MODEL_QC', '1') == '1':
            if any(rs_ == 'GC' for rs_ in [fa_seq_site(ch, st, x) for x in ints]):
                note = (note + '; ' if note else '') + 'QC flag: GC donor (check against a neighbouring gene)'
            if not r['prot'].startswith('M') and etype == ['missing_gene']:
                call = 'undetermined'; etype = ['missing_gene without start Met']
        cm = r.get('candidate_microexon', '')
        if cm and call == 'consistent':
            a_, b_ = (int(x) for x in cm.split(':')[0].split('-'))
            up = max((x for x in ex if x[1] < a_), default=None, key=lambda x: x[1]); dn = min((x for x in ex if x[0] > b_), default=None, key=lambda x: x[0])
            if up and dn and min(J.get((ch, up[1] + 1, a_ - 1), [0])[0], J.get((ch, b_ + 1, dn[0] - 1), [0])[0]) >= 2:
                call = 'annotation_error'; etype.append('missing_microexon(domain score, RNA-supported)')
        rna_sig = sum(EXON[t] for t in r['rna_target'].split(';') if t) + sum(J.get((ch, a, b), [0])[0] for a, b in ints)
        r['rna_exon_fragments'] = sum(EXON[t] for t in r['rna_target'].split(';') if t)
        if call == 'annotation_error':
            if any(e.startswith('split_model?') for e in etype):
                call = 'undetermined'
            elif qc:
                call = 'undetermined'; etype.append('model QC: ' + ', '.join(qc))
            elif r['ndom_final'] >= 3 or any(x is not None and x >= 3 for x in ann_nd):
                call = 'undetermined'; etype.append(f'repeated-domain ORF ({r["ndom_final"]} AP2/ERF domains in model, {r["ndom_annotation"]} in annotation)')
            elif gap: call = 'undetermined'; etype.append('needs assumed assembly-gap length (' + r['variant'] + ')')
            elif r['rna_target'] and rna_sig < 5:
                r['rna_note'] = 'RNA target but no reads (expression not detected)'
            elif r['rna_target'] and r['n_introns'] and r['rna_supported'] < r['n_introns'] / 2:
                call = 'undetermined'; etype.append(f'RNA tested, introns supported {r["rna_supported"]}/{r["n_introns"]}')
    if call == 'consistent' and intact and gs and len(gs) == 1 and len(r['prot']) - len(ap[0]) >= 30:
        note = f'model {len(r["prot"])} aa vs annotation {len(ap[0])} aa, same domain count (not counted)'
    r['call'] = call; r['error_type'] = ';'.join(etype); r['note'] = note
    if call == 'annotation_error':
        r['evidence'] = ('genome only (RNA: no reads)' if r.get('rna_note') else 'genome+RNA') if r['rna_target'] else 'genome only (no RNA target)'
    elif call == 'consistent': r['evidence'] = ''
    else: r['evidence'] = 'genome' + ('+RNA' if r['rna_target'] else '')

cols = ['locus_id', 'call', 'error_type', 'evidence', 'note', 'seqid', 'strand', 'source', 'annotated_genes', 'genes_spanned_by_model', 'why',
        'guide', 'variant', 'intact', 'ndom_final', 'ndom_annotation', 'hmm_cov_final', 'hmm_cov_annotation', 'len_annotation', 'stops', 'miniprot_fs', 'noncanon_sites',
        'microexons', 'dropped_exons', 'shifted_sites', 'rna_target', 'n_introns', 'rna_supported', 'rna_supported_samegenotype',
        'rna_antisense_junctions', 'rna_exon_fragments', 'rna_notes', 'exons_final', 'len_final',
        'unsupported_microexons', 'guides_dropped_no_motif', 'candidate_microexon']
with open(f'{out}/classification.tsv', 'w') as f, open(f'{out}/final_models.faa', 'w') as fq:
    w = csv.writer(f, delimiter='\t'); w.writerow(cols)
    for r in sorted(final, key=lambda x: x['locus_id']):
        r['exons_final'] = ','.join(f'{a}-{b}' for a, b in r['ex_final']); r['len_final'] = len(r['prot'])
        r['rna_notes'] = ';'.join(r['rna_notes'])
        w.writerow([r.get(c, '') for c in cols])
        if r['call'] != 'consistent':
            fq.write(f'>{r["locus_id"]} {r["call"]} {r["error_type"]} genes={r["genes_spanned_by_model"] or "none"} '
                     f'{r["seqid"]}:{r["ex_final"][0][0]}-{r["ex_final"][-1][1]}({r["strand"]})\n{r["prot"]}\n')
c = collections.Counter(r['call'] for r in final)
print(code, dict(c), file=sys.stderr)
