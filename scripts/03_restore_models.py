#!/usr/bin/env python3
"""Stage 3: rebuild a gene model at every candidate locus from cross-species guide proteins.

For each locus: realign the guides to the locus window (miniprot), optionally vary N-run lengths, try short AG..GT
segments as missing microexons, add the preset microexon (default: the 9-nt AP2 VYL exon) when it raises the PF00847
score, extend to a start Met, then rank the candidate models (intact, domain count, microexon support, length vs guides,
no gap edit, start Met, length) and keep the best one.

usage: 03_restore_models.py <code> <genome.fa> <work_dir> <stage2_out> <ann_dir> <query.faa> <AP2.hmm> <out_dir>
env: BIN, preset variables (presets/*.env), GUIDE_QC, MODEL_QC and the cutoffs listed below
out: loci.tsv, models.tsv (all candidates), best_models.tsv, best_models.faa
"""
import sys, os, re, csv, subprocess, tempfile, collections, json
import pysam
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner, substitution_matrices

code, genome_p, work, gout, ann_dir, query_p, hmm_p, out = sys.argv[1:9]
BIN = os.environ.get('BIN', os.path.dirname(sys.executable))
FLANK = 4000           # bp added on each side of the locus for local realignment
MAX_GUIDES = 6         # guides tried per locus
MIN_GUIDES = 3         # with ALLOW_SELF_GUIDES=1, loci with fewer aligned guides get same-species paralogs up to this number
INTACT_IDENT = float(os.environ.get('INTACT_IDENT', 0.70))   # unannotated locus kept if an alignment is intact at >= this identity
INTACT_COV = float(os.environ.get('INTACT_COV', 0.90))       # ... and query coverage
SELF_GUIDES = os.environ.get('ALLOW_SELF_GUIDES') == '1'   # also use paralogs of the same species as guides
# microexon preset (presets/AP2-VYL.env)
MX_MOTIF = os.environ.get('MICROEXON_MOTIF', '[VI][YF][LM]')
MX_LEN = int(os.environ.get('MICROEXON_LEN', 9))
GUIDE_MOTIF = os.environ.get('GUIDE_MOTIF', '[VI][YF][LM]G[GA][YF]D')   # R1 VYL context
GUIDE_QC = os.environ.get('GUIDE_QC', '1') == '1'   # guide motif filter, microexon support rule
MODEL_QC = os.environ.get('MODEL_QC', '1') == '1'   # length cap, start-Met extension
MAX_LEN_RATIO = float(os.environ.get('MAX_LEN_RATIO', 1.4))   # a model longer than this x the median guide length ranks lower
MOTIF_FREE = os.environ.get('MOTIF_FREE_MICROEXON') == '1'           # optional domain-score-only scan (off by default)
MOTIF_FREE_BITS = float(os.environ.get('MOTIF_FREE_BITS', 9.0))
MIN_GAIN = float(os.environ.get('MIN_GAIN', 8))           # microexon accepted if local alignment score gain >= this
os.makedirs(out, exist_ok=True)
fa = pysam.FastaFile(genome_p)
AP2TYPE = {'AP2-R1', 'AP2-R2', 'AP2-single', 'RAV'}

def rc(s): return str(Seq(s).reverse_complement())
def tr(s): return str(Seq(s[:len(s) // 3 * 3]).translate())

# ---------------- inputs ----------------
query = {}; k = None
for l in open(query_p):
    l = l.strip()
    if l.startswith('>'): k = l[1:].split()[0]; query[k] = []
    elif k: query[k].append(l)
query = {a: ''.join(b).rstrip('*') for a, b in query.items()}

genes = {}; by_seq = collections.defaultdict(list)
for l in open(f'{ann_dir}/{code}/coords.tsv'):
    g, s, a, b, st = l.rstrip('\n').split('\t')[:5]
    genes[g] = (s, int(a), int(b), st); by_seq[s].append((int(a), int(b), st, g))
for s in by_seq: by_seq[s].sort()
def overlapping(seq, a, b, strand=None):
    return [g for ga, gb, st, g in by_seq.get(seq, []) if ga <= b and gb >= a and (strand is None or st == strand)]

ann = {}
for r in csv.DictReader(open(f'{ann_dir}/{code}/genes.csv', encoding='utf-8-sig')):
    ann[r['gene']] = dict(cls=set(r['domain_class(nearest At ref)'].split(';')), n=int(r['n_domains']), len=int(r['length_aa']))
qcls = {}
for sp in os.listdir(ann_dir):
    p = f'{ann_dir}/{sp}/genes.csv'
    if os.path.exists(p):
        for r in csv.DictReader(open(p, encoding='utf-8-sig')):
            qcls[f'{sp}|{r["gene"]}'] = set(r['domain_class(nearest At ref)'].split(';'))

# genome-wide miniprot alignments (from stage 2)
aln = []
for l in open(f'{work}/mp.gff'):
    if l.startswith('#'): continue
    p = l.rstrip('\n').split('\t')
    if len(p) < 9 or p[2] != 'mRNA': continue
    at = dict(x.split('=', 1) for x in p[8].split(';') if '=' in x)
    t = at['Target'].split()
    aln.append(dict(seq=p[0], start=int(p[3]), end=int(p[4]), strand=p[6], score=float(p[5]), q=t[0],
                    ident=float(at.get('Identity', 0)), qcov=(int(t[2]) - int(t[1]) + 1) / max(len(query.get(t[0], 'x')), 1)))
aln_by_seq = collections.defaultdict(list)
for a in aln: aln_by_seq[a['seq']].append(a)

# ---------------- candidate loci ----------------
loci = []
for r in csv.DictReader(open(f'{gout}/model_vs_genome.csv')):
    g = r['gene']
    if g not in genes: continue
    s, a, b, st = genes[g]
    why = 'AP2type' if ann.get(g, {}).get('cls', set()) & AP2TYPE else 'flagged:' + r['restore_flags']
    loci.append(dict(seq=s, start=a, end=b, strand=st, source='annotated', genes=[g], why=why))
for r in csv.DictReader(open(f'{gout}/unannotated_loci.csv')):
    if not r['best_alignment']: continue
    m = re.search(r'ident=([\d.]+) cov=([\d.]+) fs=(\d+) istop=(\d+)', r['best_alignment'])
    qc = set(r['query_classes'].split(';'))
    # all unannotated loci with an AP2-type/RAV query alignment (intact or not), plus intact ERF/DREB ones
    intact = float(m.group(1)) >= INTACT_IDENT and float(m.group(2)) >= INTACT_COV and int(m.group(3)) + int(m.group(4)) == 0
    if not (qc & AP2TYPE or intact): continue
    loci.append(dict(seq=r['seqid'], start=int(r['start']), end=int(r['end']), strand=r['strand'], source='unannotated',
                     genes=[], why=r['locus'] + ':' + r['query_classes']))

# ---------------- helpers ----------------
al = PairwiseAligner(); al.mode = 'local'
al.substitution_matrix = substitution_matrices.load('BLOSUM62'); al.open_gap_score = -11; al.extend_gap_score = -1
def ascore(a, b):
    a = a.replace('*', 'X'); b = b.replace('*', 'X')
    return al.score(a, b) if a and b else 0.0

def run_miniprot(region_seq, prots):
    with tempfile.TemporaryDirectory() as td:
        open(f'{td}/r.fa', 'w').write('>r\n' + region_seq + '\n')
        open(f'{td}/q.faa', 'w').write(''.join(f'>{k}\n{v}\n' for k, v in prots.items()))
        r = subprocess.run([f'{BIN}/miniprot', '--gff', '--outn=1', '-p', '0.4', f'{td}/r.fa', f'{td}/q.faa'],
                           capture_output=True, text=True, check=True)
    res = {}; cur = None
    for l in r.stdout.split('\n'):
        if not l or l.startswith('#'): continue
        p = l.split('\t')
        if p[2] == 'mRNA':
            at = dict(x.split('=', 1) for x in p[8].split(';') if '=' in x)
            q = at['Target'].split()[0]
            cur = None
            if q in res: continue
            cur = res[q] = dict(strand=p[6], cds=[], fs=int(at.get('Frameshift', 0)), ident=float(at.get('Identity', 0)))
        elif p[2] == 'CDS' and cur is not None:
            cur['cds'].append((int(p[3]), int(p[4])))
    return res

SPLICE = {('GT', 'AG'), ('GC', 'AG'), ('AT', 'AC')}
def evaluate(rs, exons):
    """rs: region sequence on the gene strand (plus-oriented working copy); exons: sorted 1-based on rs."""
    nt = ''.join(rs[a - 1:b] for a, b in exons)
    p = tr(nt)
    sites = []
    for (a1, b1), (a2, b2) in zip(exons, exons[1:]):
        intr = rs[b1:a2 - 1]; sites.append((intr[:2], intr[-2:]))
    body = p[:-1] if p.endswith('*') else p
    return dict(prot=p.rstrip('*'), nt_len=len(nt), mod3=len(nt) % 3, stops=body.count('*'),
                noncanon=sum(1 for s in sites if s not in SPLICE), startM=p[:1] == 'M', endstop=p.endswith('*'),
                nonc_sites=','.join(f'{x}..{y}' for x, y in sites if (x, y) not in SPLICE))

def microexon_rescue(rs, exons, guide):
    """try AG-(L)-GT segments inside introns; accept insertions that raise the local alignment score with the guide."""
    added = []
    for _ in range(3):  # at most 3 microexons per model
        base = evaluate(rs, exons); bprot = base['prot']
        best = None
        cum = 0
        for i in range(len(exons) - 1):
            cum += exons[i][1] - exons[i][0] + 1
            ia, ib = exons[i][1] + 1, exons[i + 1][0] - 1
            if ib - ia + 1 < 40 or ib - ia > 30000: continue
            aa_pos = cum // 3
            lo = max(0, aa_pos - 30); hi = aa_pos + 30
            win0 = bprot[lo:hi]; s0 = ascore(win0, guide)
            intr = rs[ia - 1:ib]
            noncanon = (intr[:2], intr[-2:]) not in SPLICE
            for kk in range(2, len(intr) - 17):
                if intr[kk - 2:kk] != 'AG': continue
                for L in (3, 6, 9, 12, 15):
                    if intr[kk + L:kk + L + 2] != 'GT': continue
                    a = ia + kk; b = a + L - 1
                    if a - ia < 20 or ib - b < 20: continue  # keep the flanking introns >= 20 nt
                    # flanking splice sites: as they are, or (only if the intron has a non-canonical end) moved to a
                    # canonical site within 15 nt, any phase, as long as the total CDS length stays in frame
                    donors, accs = [exons[i][1]], [exons[i + 1][0]]
                    if noncanon:
                        donors += [x for x in range(exons[i][1] - 15, exons[i][1] + 16) if x != exons[i][1] and exons[i][0] + 3 <= x < a - 20
                                   and rs[x:x + 2] in ('GT', 'GC')]
                        accs += [x for x in range(exons[i + 1][0] - 15, exons[i + 1][0] + 16) if x != exons[i + 1][0] and b + 20 < x <= exons[i + 1][1] - 3
                                 and rs[x - 3:x - 1] == 'AG']
                    for dn in donors:
                        for ac in accs:
                            if (L + (dn - exons[i][1]) - (ac - exons[i + 1][0])) % 3: continue
                            ex2 = sorted(exons[:i] + [(exons[i][0], dn), (a, b), (ac, exons[i + 1][1])] + exons[i + 2:])
                            nt = ''.join(rs[x - 1:y] for x, y in ex2)
                            q = tr(nt)
                            win = q[lo:hi + L // 3]
                            if win.count('*') > win0.count('*'): continue
                            gain = ascore(win, guide) - s0
                            if gain >= MIN_GAIN and (best is None or gain > best[0]): best = (gain, a, b, ex2)
        if not best: break
        exons = best[3]; added.append((best[1], best[2], round(best[0], 1)))
    return exons, added

def exon_drop(rs, exons, guide, protect):
    """remove short internal exons (<= 60 nt) whose removal raises the alignment score with the guide
    (miniprot sometimes aligns intronic sequence next to a microexon it missed)."""
    dropped = []
    while True:
        p0 = evaluate(rs, exons)['prot']; s0 = ascore(p0, guide); best = None
        for i in range(1, len(exons) - 1):
            a, b = exons[i]
            if b - a + 1 > 60 or (a, b) in protect: continue
            ex2 = exons[:i] + exons[i + 1:]
            p = evaluate(rs, ex2)['prot']
            if p.count('*') > p0.count('*'): continue
            g = ascore(p, guide) - s0
            if g >= MIN_GAIN and (best is None or g > best[0]): best = (g, i)
        if not best: return exons, dropped
        dropped.append(exons[best[1]]); exons = exons[:best[1]] + exons[best[1] + 1:]

def boundary_refine(rs, exons, guide):
    """shift single splice sites to another canonical site within +-60 nt (in-frame shifts only) when this raises the
    alignment score with the guide (fixes acceptors/donors misplaced by the aligner)."""
    changed = []
    for _ in range(6):
        p0 = evaluate(rs, exons)['prot']; s0 = ascore(p0, guide); best = None
        for i in range(len(exons) - 1):
            (a1, b1), (a2, b2) = exons[i], exons[i + 1]
            for d in range(-60, 61, 3):
                if d == 0: continue
                nb = b1 + d   # new donor: exon i ends at nb, intron starts nb+1
                bad5 = rs[b1:b1 + 2] not in ('GT', 'GC'); bad3 = rs[a2 - 3:a2 - 1] != 'AG'
                if a1 <= nb - 3 and nb + 20 < a2 and rs[nb:nb + 2] in ('GT', 'GC'):
                    ex2 = exons[:i] + [(a1, nb)] + exons[i + 1:]
                    p = evaluate(rs, ex2)['prot']
                    if p.count('*') <= p0.count('*'):
                        g = ascore(p, guide) - s0
                        if bad5 and g >= -abs(d) / 3 * 2: g += MIN_GAIN   # repairing a non-canonical donor
                        if g >= MIN_GAIN and (best is None or g > best[0]): best = (g, ex2, f'donor{d:+d}')
                na = a2 + d   # new acceptor: exon i+1 starts at na
                if b1 + 20 < na and na + 3 <= b2 and rs[na - 3:na - 1] == 'AG':
                    ex2 = exons[:i + 1] + [(na, b2)] + exons[i + 2:]
                    p = evaluate(rs, ex2)['prot']
                    if p.count('*') <= p0.count('*'):
                        g = ascore(p, guide) - s0
                        if bad3 and g >= -abs(d) / 3 * 2: g += MIN_GAIN   # repairing a non-canonical acceptor
                        if g >= MIN_GAIN and (best is None or g > best[0]): best = (g, ex2, f'acceptor{d:+d}')
        if not best: return exons, changed
        exons = best[1]; changed.append(best[2])
    return exons, changed

def nruns(s, lo=5):
    return [(m.start() + 1, m.end()) for m in re.finditer(r'N{%d,}' % lo, s)]

# ---------------- per locus ----------------
cands = []   # one row per (locus, guide, variant)
for li, L in enumerate(loci):
    # guides: other-species alignments overlapping the locus on the same strand
    gs = [a for a in aln_by_seq[L['seq']] if a['strand'] == L['strand'] and a['start'] <= L['end'] and a['end'] >= L['start']
          and (not a['q'].startswith(code + '|') or (SELF_GUIDES and a['q'].split('|', 1)[1] not in L['genes']))
          and a['q'] in query]
    best_q = {}
    for a in sorted(gs, key=lambda x: -x['score']):
        best_q.setdefault(a['q'], a)
    guides = list(best_q.values())[:MAX_GUIDES]
    if SELF_GUIDES and L['genes'] and len(guides) < MIN_GUIDES:
        # too few guides: add the most similar same-species paralogs
        own = [query[f'{code}|{g}'] for g in L['genes'] if f'{code}|{g}' in query]
        if own:
            have = {g['q'] for g in guides}
            par = [q for q in query if q.startswith(code + '|') and q.split('|', 1)[1] not in L['genes'] and q not in have]
            par = sorted(par, key=lambda q: -max(ascore(o, query[q]) for o in own))[:MIN_GUIDES - len(guides)]
            guides += [dict(q=q, start=L['start'], end=L['end'], strand=L['strand'], score=0.0, self_added=True) for q in par]
    # drop guides that lack the motif most guides here carry (they would copy their own annotation error)
    vyl = [bool(re.search(GUIDE_MOTIF, query[g['q']])) for g in guides]
    if GUIDE_QC and guides and (sum(vyl) >= 2 or sum(vyl) * 2 >= len(guides)) and sum(vyl) and not all(vyl):
        L['guides_dropped_no_motif'] = [g['q'] for g, v in zip(guides, vyl) if not v]
        guides = [g for g, v in zip(guides, vyl) if v]
    if not guides: continue
    ra = max(1, min([L['start']] + [g['start'] for g in guides]) - FLANK)
    rb = min(fa.get_reference_length(L['seq']), max([L['end']] + [g['end'] for g in guides]) + FLANK)
    region = fa.fetch(L['seq'], ra - 1, rb).upper()
    L.update(rstart=ra, rend=rb, guides=[g['q'] for g in guides])
    prots = {g['q']: query[g['q']] for g in guides}
    variants = [('orig', region, None)]
    gspan = (min(g['start'] for g in guides) - ra + 1, max(g['end'] for g in guides) - ra + 1)
    for va, vb in nruns(region):
        if vb < gspan[0] or va > gspan[1]: continue   # only N-runs inside the aligned span
        for d in (-2, -1, 1, 2):
            if vb - va + 1 + d < 1: continue
            v = region[:va - 1] + 'N' * (vb - va + 1 + d) + region[vb:]
            variants.append((f'gap{ra + va - 1}-{ra + vb - 1}:{"+" if d > 0 else ""}{d}', v, (va, vb, d)))
    for vname, vseq, vinfo in variants:
        res = run_miniprot(vseq, prots)
        for q, m in res.items():
            if m['strand'] != L['strand'] or not m['cds']: continue
            # work on the gene strand
            n = len(vseq)
            if m['strand'] == '+': rs = vseq; ex = sorted(m['cds'])
            else: rs = rc(vseq); ex = sorted((n - b + 1, n - a + 1) for a, b in m['cds'])
            # model must still overlap the locus
            ex2, shifted = boundary_refine(rs, ex, query[q])
            ex2, added = microexon_rescue(rs, ex2, query[q])
            ex2, dropped = exon_drop(rs, ex2, query[q], {(a, b) for a, b, _ in added})
            ex2, shifted2 = boundary_refine(rs, ex2, query[q]); shifted += shifted2
            ev = evaluate(rs, ex2)
            # map exons back to genome coordinates (undo strand + gap edit)
            def back(x):
                y = x if m['strand'] == '+' else n - x + 1
                if vinfo and y > vinfo[1] + vinfo[2]: y -= vinfo[2]
                return ra + y - 1
            gex = sorted(tuple(sorted((back(a), back(b)))) for a, b in ex2)
            if gex[-1][1] < L['start'] or gex[0][0] > L['end']: continue
            mex = [tuple(sorted((back(a), back(b)))) for a, b, _ in added]
            def is_motif(a, b):
                cum = sum(y - x + 1 for x, y in ex2 if y < a)
                return bool(re.search(MX_MOTIF, ev['prot'][max(0, cum // 3 - 1):cum // 3 + (b - a + 1) // 3 + 2]))
            mx_motif = [is_motif(a, b) for a, b, _ in added]
            dex = [tuple(sorted((back(a), back(b)))) for a, b in dropped]
            cands.append(dict(locus=li, guide=q, variant=vname, fs=m['fs'], exons=gex, microexons=mex, mx_motif=mx_motif, dropped=dex, shifted=';'.join(shifted), **ev))
    print(f'[{li + 1}/{len(loci)}] {L["seq"]}:{L["start"]}-{L["end"]} {",".join(L["genes"]) or L["why"]} cands={sum(1 for c in cands if c["locus"] == li)}', file=sys.stderr, flush=True)

# ---------------- domains for all candidate proteins ----------------
with tempfile.TemporaryDirectory() as td:
    with open(f'{td}/c.faa', 'w') as f:
        for i, c in enumerate(cands): f.write(f'>c{i}\n{c["prot"].replace("*", "X")}\n')
    subprocess.run([f'{BIN}/hmmsearch', '--cpu', '4', '-E', '1', '--domE', '1', '--domtblout', f'{td}/d.tbl', '--noali', hmm_p, f'{td}/c.faa'],
                   stdout=subprocess.DEVNULL, check=True)
    dom = collections.defaultdict(list)
    for l in open(f'{td}/d.tbl'):
        if l.startswith('#'): continue
        p = l.split()
        if float(p[12]) < 1e-3: dom[int(p[0][1:])].append((int(p[17]), int(p[18]), float(p[13])))
for i, c in enumerate(cands):
    c['domains'] = sorted(dom.get(i, []))
    c['ndom'] = len(c['domains'])
    c['intact'] = c['stops'] == 0 and c['mod3'] == 0 and c['noncanon'] == 0 and c['fs'] == 0
    c['gscore'] = ascore(c['prot'], query[c['guide']])

# a microexon without the preset motif needs guides from >= 2 species, otherwise the candidate ranks lower
mx_species = collections.defaultdict(set)
for c in cands:
    for m in c['microexons']: mx_species[(c['locus'], m)].add(c['guide'].split('|')[0])
for c in cands:
    c['unsupported_mx'] = [m for m, v in zip(c['microexons'], c['mx_motif']) if not v and len(mx_species[(c['locus'], m)]) < 2] if GUIDE_QC else []

# a model much longer than its guides usually comes from a fused guide annotation
glen = collections.defaultdict(list)
for c in cands: glen[c['locus']].append(len(query[c['guide']]))
for c in cands:
    med = sorted(glen[c['locus']])[len(glen[c['locus']]) // 2]
    c['too_long'] = MODEL_QC and len(c['prot']) > MAX_LEN_RATIO * med

def rank(c):
    # intact first, then more domains, then no unsupported non-motif microexon, then not far longer than the guides,
    # then no assumed gap edit, then start M, then length
    return (c['intact'], c['ndom'], not c['unsupported_mx'], not c['too_long'], c['variant'] == 'orig', c['startM'], len(c['prot']))

# ---------------- outputs ----------------
by_locus = collections.defaultdict(list)
for c in cands: by_locus[c['locus']].append(c)
best = {}
for li, cs in by_locus.items(): best[li] = max(cs, key=rank)

# ---------------- start-Met extension ----------------
# extend a model without start Met upstream (same frame, no stop) to the nearest ATG within 600 nt
def extend_to_met(L, c):
    ex = c['exons']; plus = L['strand'] == '+'
    a, b = ex[0] if plus else ex[-1]
    for k in range(1, 201):
        if plus:
            if a - 3 * k < 1: return None
            cod = fa.fetch(L['seq'], a - 3 * k - 1, a - 3 * (k - 1) - 1).upper()
        else:
            cod = rc(fa.fetch(L['seq'], b + 3 * (k - 1), b + 3 * k).upper())
        if len(cod) < 3 or cod in ('TAA', 'TAG', 'TGA') or 'N' in cod: return None
        if cod == 'ATG':
            ext = [(a - 3 * k, b)] + ex[1:] if plus else ex[:-1] + [(a, b + 3 * k)]
            return ext, k
    return None
if MODEL_QC:
    for li, c in best.items():
        if c['startM'] or c['variant'] != 'orig' or not c['exons']: continue
        e = extend_to_met(loci[li], c)
        if not e: continue
        ext, k = e
        nt = ''.join(fa.fetch(loci[li]['seq'], x - 1, y).upper() for x, y in ext)
        if loci[li]['strand'] == '-': nt = rc(nt)
        p = tr(nt)
        if p[:1] != 'M' or p.rstrip('*').count('*') > c['stops']: continue
        c2 = dict(c); c2.update(exons=ext, prot=p.rstrip('*'), startM=True,
                                shifted=(c['shifted'] + ';' if c['shifted'] else '') + f'start_extended+{k}aa')
        best[li] = c2

# ---------------- VYL microexon check on the chosen models ----------------
# Guide-scored rescue cannot add a microexon that all guides lack. Try AG-N9-GT intron segments encoding the motif
# and keep one if the PF00847 score rises by >= VYL_MIN_BITS without a stop codon.
VYL_MIN_BITS = float(os.environ.get('VYL_MIN_BITS', 3.0))
def hmm_scores(prots):
    with tempfile.TemporaryDirectory() as td:
        with open(f'{td}/p.faa', 'w') as f:
            for k, v in prots.items(): f.write(f'>{k}\n{v.replace("*", "X")}\n')
        subprocess.run([f'{BIN}/hmmsearch', '-E', '10', '--domE', '10', '--domtblout', f'{td}/d.tbl', '--noali', hmm_p, f'{td}/p.faa'],
                       stdout=subprocess.DEVNULL, check=True)
        sc = collections.defaultdict(float); doms = collections.defaultdict(list)
        for l in open(f'{td}/d.tbl'):
            if l.startswith('#'): continue
            q = l.split()
            sc[q[0]] = float(q[7])
            if float(q[12]) < 1e-3: doms[q[0]].append((int(q[17]), int(q[18]), float(q[13])))
    return sc, doms

def vyl_motif_rescue(L, c):
    guide = query[c['guide']]
    sa, sb = c['exons'][0][0], c['exons'][-1][1]
    g = fa.fetch(L['seq'], sa - 1, sb).upper(); n = len(g)
    if L['strand'] == '+': rs = g; ex = [(a - sa + 1, b - sa + 1) for a, b in c['exons']]
    else: rs = rc(g); ex = sorted((n - (b - sa + 1) + 1, n - (a - sa + 1) + 1) for a, b in c['exons'])
    base = evaluate(rs, ex); trials = {}
    # try the model as it is and with one short internal exon (<= 60 nt) replaced by the microexon
    for exb in [ex] + [ex[:j] + ex[j + 1:] for j in range(1, len(ex) - 1) if ex[j][1] - ex[j][0] + 1 <= 60]:
        for i in range(len(exb) - 1):
            ia, ib = exb[i][1] + 1, exb[i + 1][0] - 1
            for a in range(ia + 20, ib - 20 - MX_LEN + 2):
                b = a + MX_LEN - 1
                if rs[a - 3:a - 1] != 'AG' or rs[b:b + 2] != 'GT': continue
                ex2 = sorted(exb + [(a, b)]); k = ex2.index((a, b))
                # also try the flanking donor/acceptor moved in frame to another canonical site
                vars_ = [ex2]
                for d in range(-60, 61, 3):
                    if d == 0: continue
                    x, y = ex2[k + 1]; na = x + d
                    if b + 20 < na <= y - 3 and rs[na - 3:na - 1] == 'AG': vars_.append(ex2[:k + 1] + [(na, y)] + ex2[k + 2:])
                    x, y = ex2[k - 1]; nd = y + d
                    if x + 3 <= nd < a - 20 and rs[nd:nd + 2] in ('GT', 'GC'): vars_.append(ex2[:k - 1] + [(x, nd)] + ex2[k:])
                for ex3 in vars_:
                    ev = evaluate(rs, ex3)
                    if ev['stops'] > base['stops'] or ev['mod3'] != 0: continue
                    cum = sum(y - x + 1 for x, y in ex3 if y < a); pa = cum // 3
                    if not re.search(MX_MOTIF, ev['prot'][max(0, pa - 1):pa + 5]): continue
                    trials[f't{len(trials)}'] = (ex3, ev, (a, b))
    if not trials: return None
    sc, doms = hmm_scores({'base': base['prot'], **{k: v[1]['prot'] for k, v in trials.items()}})
    # never accept a change that splits a domain into extra hits
    trials = {k: v for k, v in trials.items() if len(doms.get(k, [])) <= max(len(doms.get('base', [])), 1)}
    if not trials: return None
    k = max(trials, key=lambda k: sc[k])
    if sc[k] - sc['base'] < VYL_MIN_BITS: return None
    ex2, ev, (a, b) = trials[k]
    def back(x): return sa + x - 1 if L['strand'] == '+' else sa + (n - x + 1) - 1
    gex = sorted(tuple(sorted((back(x), back(y)))) for x, y in ex2)
    drop = [tuple(sorted((back(x), back(y)))) for x, y in ex if (x, y) not in ex2]
    return dict(exons=gex, microexon=tuple(sorted((back(a), back(b)))), dropped=drop, domains=sorted(doms.get(k, [])), gain=round(sc[k] - sc['base'], 1), **ev)

for li, c in best.items():
    if c['ndom'] == 0 or c['variant'] != 'orig': continue   # gap-edited models live on a modified sequence
    v = vyl_motif_rescue(loci[li], c)
    if not v: continue
    c2 = dict(c); c2.update(exons=v['exons'], prot=v['prot'], stops=v['stops'], mod3=v['mod3'], noncanon=v['noncanon'],
                            nonc_sites=v['nonc_sites'], startM=v['startM'], domains=v['domains'], ndom=len(v['domains']),
                            microexons=c['microexons'] + [v['microexon']], dropped=c['dropped'] + v['dropped'],
                            shifted=(c['shifted'] + ';' if c['shifted'] else '') + f'VYL_motif+{v["gain"]}bits')
    c2['intact'] = c2['stops'] == 0 and c2['mod3'] == 0 and c2['noncanon'] == 0 and c2['fs'] == 0
    if c2['intact'] or not c['intact']:
        best[li] = c2
        print(f'VYL motif microexon {loci[li]["seq"]}:{v["microexon"][0]}-{v["microexon"][1]} {",".join(loci[li]["genes"])} +{v["gain"]} bits', file=sys.stderr)

# ---------------- optional motif-free microexon scan (MOTIF_FREE_MICROEXON=1) ----------------
# recorded only; stage 4 uses it when RNA junctions support both new introns
def motif_free_scan(L, c):
    sa, sb = c['exons'][0][0], c['exons'][-1][1]
    g = fa.fetch(L['seq'], sa - 1, sb).upper(); n = len(g)
    if L['strand'] == '+': rs = g; ex = [(a - sa + 1, b - sa + 1) for a, b in c['exons']]
    else: rs = rc(g); ex = sorted((n - (b - sa + 1) + 1, n - (a - sa + 1) + 1) for a, b in c['exons'])
    base = evaluate(rs, ex); trials = {}
    for i in range(len(ex) - 1):
        ia, ib = ex[i][1] + 1, ex[i + 1][0] - 1
        for a in range(ia + 20, ib - 20):
            if rs[a - 3:a - 1] != 'AG': continue
            for Lm in (3, 6, 9, 12, 15):
                b = a + Lm - 1
                if b > ib - 20 or rs[b:b + 2] != 'GT': continue
                ex2 = sorted(ex + [(a, b)]); ev = evaluate(rs, ex2)
                if ev['stops'] > base['stops'] or ev['mod3'] != base['mod3']: continue
                trials[f't{len(trials)}'] = (ex2, (a, b))
    if not trials: return None
    sc, doms = hmm_scores({'base': base['prot'], **{k: evaluate(rs, v[0])['prot'] for k, v in trials.items()}})
    trials = {k: v for k, v in trials.items() if len(doms.get(k, [])) <= max(len(doms.get('base', [])), 1)}
    if not trials: return None
    k = max(trials, key=lambda k: sc[k]); gain = sc[k] - sc['base']
    if gain < MOTIF_FREE_BITS: return None
    def back(x): return sa + x - 1 if L['strand'] == '+' else sa + (n - x + 1) - 1
    a, b = trials[k][1]
    return f'{min(back(a), back(b))}-{max(back(a), back(b))}:+{gain:.1f}bits'
for li, c in best.items():
    c['candidate_microexon'] = (motif_free_scan(loci[li], c) or '') if MOTIF_FREE and c['ndom'] and c['variant'] == 'orig' else ''

def fmt_ex(ex): return ','.join(f'{a}-{b}' for a, b in ex)
with open(f'{out}/models.tsv', 'w') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(['locus_idx', 'guide', 'variant', 'intact', 'ndom', 'len', 'stops', 'mod3', 'miniprot_fs', 'noncanon', 'startM', 'microexons', 'dropped_exons', 'shifted_sites', 'exons'])
    for c in cands:
        w.writerow([c['locus'], c['guide'], c['variant'], c['intact'], c['ndom'], len(c['prot']), c['stops'], c['mod3'], c['fs'],
                    c['noncanon'], c['startM'], fmt_ex(c['microexons']), fmt_ex(c['dropped']), c['shifted'], fmt_ex(c['exons'])])
with open(f'{out}/best_models.tsv', 'w') as f, open(f'{out}/best_models.faa', 'w') as fq:
    w = csv.writer(f, delimiter='\t')
    w.writerow(['locus_id', 'seqid', 'strand', 'source', 'annotated_genes', 'genes_spanned_by_model', 'why', 'guide', 'variant',
                'intact', 'ndom', 'len', 'stops', 'mod3', 'miniprot_fs', 'noncanon_sites', 'startM', 'microexons', 'dropped_exons', 'shifted_sites', 'exons', 'domains', 'merge_support_species', 'unsupported_microexons', 'guides_dropped_no_motif', 'candidate_microexon'])
    for li in sorted(best):
        L = loci[li]; c = best[li]
        span = overlapping(L['seq'], c['exons'][0][0], c['exons'][-1][1], L['strand'])
        # genes spanned: annotated genes on the same strand whose span overlaps a model exon
        sp_genes = [g for g in span if any(genes[g][1] <= b and genes[g][2] >= a for a, b in c['exons'])]
        # independent support for a merge: guide species whose intact model spans the same annotated genes
        def spanned(cc):
            return frozenset(g for g in overlapping(L['seq'], cc['exons'][0][0], cc['exons'][-1][1], L['strand'])
                             if any(genes[g][1] <= b and genes[g][2] >= a for a, b in cc['exons']))
        msup = sorted({cc['guide'].split('|')[0] for cc in by_locus[li] if cc['intact'] and len(spanned(cc)) >= 2
                       and spanned(cc) == frozenset(sp_genes)}) if len(sp_genes) >= 2 else []
        lid = f'{code}_L{li + 1:03d}'
        w.writerow([lid, L['seq'], L['strand'], L['source'], ';'.join(L['genes']), ';'.join(sp_genes), L['why'], c['guide'], c['variant'],
                    c['intact'], c['ndom'], len(c['prot']), c['stops'], c['mod3'], c['fs'], c['nonc_sites'], c['startM'],
                    fmt_ex(c['microexons']), fmt_ex(c['dropped']), c['shifted'], fmt_ex(c['exons']), ';'.join(f'{a}-{b}:{s}' for a, b, s in c['domains']), ';'.join(msup),
                    fmt_ex(c.get('unsupported_mx', [])), ';'.join(L.get('guides_dropped_no_motif', [])), c.get('candidate_microexon', '')])
        fq.write(f'>{lid} {L["seq"]}:{c["exons"][0][0]}-{c["exons"][-1][1]}({L["strand"]}) genes={";".join(sp_genes) or "none"} guide={c["guide"]}\n{c["prot"]}\n')
json.dump([{k: v for k, v in L.items()} for L in loci], open(f'{out}/loci.json', 'w'), indent=0)
print('loci', len(loci), 'with models', len(best), file=sys.stderr)
