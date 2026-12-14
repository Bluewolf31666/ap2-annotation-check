#!/usr/bin/env python3
"""Stage 4b (optional): check loci that depend on an assembly defect against an independent assembly.

Each stop codon and non-canonical splice site of a real_degeneration model is looked up in the alternative assembly
(minimap2 asm5, +-10 bp identical = same defect); the same exon structure is re-translated there; N-runs are filled
from the alternative assembly. A defect absent from the other assembly turns the call into undetermined; a filled
gap that gives an intact model turns an undetermined gap call into annotation_error.

usage: 04b_alt_assembly.py <code> <genome.fa> <alt.fa> <final_dir>
env: BIN, ALT_INDEX (optional .mmi)
"""
import sys, os, re, csv, subprocess, tempfile, collections
import pysam
from Bio.Seq import Seq
code, gp, altp, fd = sys.argv[1:5]
BIN = os.environ.get('BIN', os.path.dirname(sys.executable))
fa = pysam.FastaFile(gp); alt = pysam.FastaFile(altp)
def rc(s): return str(Seq(s).reverse_complement())
def tr(s): return str(Seq(s[:len(s) // 3 * 3]).translate())
rows = list(csv.DictReader(open(f'{fd}/classification.tsv'), delimiter='\t'))
todo = [r for r in rows if r['call'] == 'real_degeneration' or 'assembly-gap' in r['error_type']]
if not todo: sys.exit()
idx = os.environ.get('ALT_INDEX') or altp
FL = 1000
MIN_ALT_IDENT = 0.99   # alt region must be this similar to count as the same locus
with tempfile.TemporaryDirectory() as td:
    with open(f'{td}/q.fa', 'w') as f:
        for r in todo:
            ex = [tuple(map(int, x.split('-'))) for x in r['exons_final'].split(',')]
            a = max(1, ex[0][0] - FL); b = min(fa.get_reference_length(r['seqid']), ex[-1][1] + FL)
            r['ra'], r['rb'], r['ex'] = a, b, ex
            f.write(f'>{r["locus_id"]}\n{fa.fetch(r["seqid"], a - 1, b).upper()}\n')
    out = subprocess.run([f'{BIN}/minimap2', '-x', 'asm5', '-c', '--cs=long', '-t', '4', idx, f'{td}/q.fa'],
                         capture_output=True, text=True)
    if out.returncode != 0:   # e.g. killed for memory: never turn a failed alignment into 'no alignment' calls
        sys.exit(f'minimap2 failed (exit {out.returncode}); classification left unchanged\n{out.stderr[-500:]}')
    out = out.stdout
hits = collections.defaultdict(list)
for l in out.splitlines():
    p = l.split('\t')
    hits[p[0]].append(dict(qs=int(p[2]), qe=int(p[3]), strand=p[4], t=p[5], ts=int(p[7]), te=int(p[8]),
                           match=int(p[9]), alen=int(p[10]), cs=next(x[5:] for x in p[12:] if x.startswith('cs:Z:'))))

COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
def qmap(h):
    """query offset (0-based, forward query) -> (alt position 0-based, alt base on the query strand); from cs=long.
    For '-' hits the cs string follows the target forward strand, i.e. the reverse-complemented query."""
    m = {}; t = h['ts']; rev = h['strand'] == '-'
    q = h['qe'] - 1 if rev else h['qs']; step = -1 if rev else 1
    for op, val in re.findall(r'([=:*+\-~])([A-Za-z0-9]*)', h['cs']):
        if op == '=':
            for c in val:
                c = c.upper(); m[q] = (t, COMP.get(c, c) if rev else c); q += step; t += 1
        elif op == '*':
            c = val[1].upper(); m[q] = (t, COMP.get(c, c) if rev else c); q += step; t += 1
        elif op == '-': q += step * len(val)     # query bases absent from alt
        elif op == '+': t += len(val)            # alt bases absent from query
    return m

res = []
for r in todo:
    hs = sorted(hits.get(r['locus_id'], []), key=lambda h: -h['match'])
    ex, st, ch, ra = r['ex'], r['strand'], r['seqid'], r['ra']
    region = fa.fetch(ch, ra - 1, r['rb']).upper()
    out_r = dict(locus_id=r['locus_id'], call_before=r['call'], alt_hit='', alt_identity='', defects='', filled_model='', call_after=r['call'], reason='')
    if not hs:
        out_r['reason'] = 'no alignment in alternative assembly'; out_r['call_after'] = 'undetermined' if r['call'] == 'real_degeneration' else r['call']
        res.append(out_r); continue
    h = hs[0]; m = qmap(h)
    if h['match'] / h['alen'] < MIN_ALT_IDENT:
        out_r['alt_hit'] = f'{h["t"]}:{h["ts"] + 1}-{h["te"]}({h["strand"]})'; out_r['alt_identity'] = f'{h["match"] / h["alen"]:.4f}'
        out_r['reason'] = f'no same-locus region in alternative assembly (best identity {h["match"] / h["alen"]:.3f} < {MIN_ALT_IDENT})'
        res.append(out_r); continue
    out_r['alt_hit'] = f'{h["t"]}:{h["ts"] + 1}-{h["te"]}({h["strand"]}) q{h["qs"]}-{h["qe"]}'
    out_r['alt_identity'] = f'{h["match"] / h["alen"]:.4f}'
    # genome positions of defects
    pos = []   # genome coordinate lists
    nt_pos = [x for a, b in ex for x in range(a, b + 1)]
    if st == '-': nt_pos = nt_pos[::-1]
    nt = ''.join(region[x - ra] for x in nt_pos)
    if st == '-': nt = ''.join({'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}.get(c, 'N') for c in nt)
    p = tr(nt)
    gapmodel = 'assembly-gap' in r['error_type']
    for i, aa in enumerate('' if gapmodel else (p[:-1] if p.endswith('*') else p)):
        if aa == '*': pos.append(('stop', nt_pos[3 * i:3 * i + 3]))
    for (a1, b1), (a2, b2) in zip(ex, ex[1:]):
        s5 = region[b1 + 1 - ra:b1 + 3 - ra]; s3 = region[a2 - 2 - ra:a2 - ra]
        site = (s5, s3) if st == '+' else (rc(s3), rc(s5))
        if site not in (('GT', 'AG'), ('GC', 'AG'), ('AT', 'AC')) and not gapmodel:
            pos.append((f'splice {site[0]}..{site[1]}', [b1 + 1, b1 + 2, a2 - 2, a2 - 1]))
    dlist = []; conf = []
    for kind, ps in pos:
        win = range(min(ps) - 10, max(ps) + 11)
        same = all(m.get(x - ra, (0, ''))[1] == region[x - ra] for x in win)
        dlist.append(f'{kind}@{min(ps)}:{"identical" if same else "differs"}'); conf.append(same)
    # N-runs inside the model span: fill from alt via flanks
    filled = None
    for mm in re.finditer(r'N{5,}', region):
        va, vb = mm.start(), mm.end()  # 0-based [va, vb)
        if ra + vb < ex[0][0] or ra + va > ex[-1][1]: continue
        # anchors: nearest 20-mers left/right of the N-run that occur exactly once in the aligned alt window
        ah = alt.fetch(h['t'], max(0, h['ts'] - 3000), h['te'] + 3000).upper()
        if h['strand'] == '-': ah = rc(ah)
        def uniq(k): return 'N' not in k and ah.count(k) == 1
        kl = next((k for k in range(va - 20, max(-1, va - 400), -1) if uniq(region[k:k + 20])), None)
        kr = next((k for k in range(vb, vb + 400) if uniq(region[k:k + 20])), None)
        if kl is None or kr is None:
            dlist.append(f'gap@{ra + va}({vb - va}N):no unique flank in alt'); continue
        i, j = ah.find(region[kl:kl + 20]), ah.find(region[kr:kr + 20])
        if j <= i:
            dlist.append(f'gap@{ra + va}({vb - va}N):flanks out of order in alt'); continue
        if j >= i + 20:
            fill = ah[i + 20:j]; va, vb = kl + 20, kr      # query segment replaced by the alt bases between the anchors
        else:   # anchors overlap in alt: the bases on both sides of the gap are one copy (duplicated around the gap)
            fill = ''; va, vb = kl + 20, kr + (i + 20 - j)
        nN = mm.end() - mm.start()
        dlist.append(f'gap@{ra + mm.start()}({nN}N):alt has {len(fill)} nt for {vb - va} nt incl. the N-run ({len(fill) - (vb - va):+d}); filled bases: {fill[:40]}')
        d = len(fill) - (vb - va)
        reg2 = region[:va] + fill + region[vb:]
        def sh(x): return x + d if x - ra >= vb else x
        ex2 = [(sh(a), sh(b)) for a, b in ex]
        s = ''.join(reg2[a - ra:b - ra + 1] for a, b in ex2)
        if st == '-': s = rc(s)
        q = tr(s); body = q[:-1] if q.endswith('*') else q
        filled = (q.rstrip('*'), '*' not in body and len(s) % 3 == 0)
    # translate the same exon structure in the alternative assembly (catches frameshift indels, which the base
    # checks above do not): exon ends mapped through the alignment
    alt_intact = None
    if not gapmodel:
        # map each exon onto the alt window with exact 20-mers at the exon ends (window oriented like the query)
        ahw = alt.fetch(h['t'], max(0, h['ts'] - 3000), h['te'] + 3000).upper()
        if h['strand'] == '-': ahw = rc(ahw)
        aex = []
        for a_, b_ in ex:
            ka = region[a_ - ra:a_ - ra + 20]; kb = region[b_ - ra - 19:b_ - ra + 1]
            i = ahw.find(ka); j = ahw.find(kb, max(i, 0))
            if i < 0 or j < 0 or ahw.count(ka) != 1 or ahw.count(kb) != 1: aex = None; break
            aex.append(ahw[i:j + 20])
        if aex is not None:
            anu = ''.join(aex)
            if st == '-': anu = rc(anu)
            ap = tr(anu); abody = ap[:-1] if ap.endswith('*') else ap
            alt_intact = '*' not in abody and len(anu) % 3 == 0
            dlist.append(f'same structure in alt: {len(anu)} nt, {abody.count("*")} stops, {"in frame" if len(anu) % 3 == 0 else "frameshift"}')
            out_r['alt_model'] = ap.rstrip('*')
    out_r['defects'] = '; '.join(dlist)
    if r['call'] == 'real_degeneration' and alt_intact:
        out_r['call_after'] = 'undetermined'
        out_r['reason'] = 'same exon structure is an intact ORF in the independent assembly (defect absent there: assembly error or cultivar difference)'
    elif r['call'] == 'real_degeneration':
        if conf and any(conf):
            out_r['reason'] = f'{sum(conf)}/{len(conf)} disabling defects identical in independent assembly'
        else:
            out_r['call_after'] = 'undetermined'; out_r['reason'] = 'no disabling defect is present in the independent assembly'
    elif filled:
        out_r['filled_model'] = filled[0]
        if filled[1]:
            out_r['call_after'] = 'annotation_error'; out_r['reason'] = 'gap filled from independent assembly gives an intact model'
        else: out_r['reason'] = 'gap filled from independent assembly, model still broken'
    res.append(out_r)
cols = ['locus_id', 'call_before', 'call_after', 'reason', 'alt_hit', 'alt_identity', 'defects', 'filled_model']
with open(f'{fd}/alt_assembly_check.tsv', 'w') as f:
    w = csv.writer(f, delimiter='\t'); w.writerow(cols)
    for x in res: w.writerow([x[c] for c in cols])
# update classification
upd = {x['locus_id']: x for x in res}
for r in rows:
    x = upd.get(r['locus_id'])
    if x and x['call_after'] != r['call']:
        r['error_type'] = (r['error_type'] + '; ' if r['error_type'] else '') + 'alt-assembly: ' + x['reason']
        r['call'] = x['call_after']; r['evidence'] = (r['evidence'] + '+alt assembly').lstrip('+')
    elif x:
        r['evidence'] = (r['evidence'] + '+alt assembly').lstrip('+')
        r['error_type'] = (r['error_type'] + '; ' if r['error_type'] else '') + 'alt-assembly: ' + x['reason']
with open(f'{fd}/classification.tsv', 'w') as f:
    w = csv.DictWriter(f, fieldnames=[k for k in rows[0].keys() if k not in ('ex', 'ra', 'rb')], delimiter='\t', extrasaction='ignore')
    w.writeheader(); w.writerows(rows)
for x in res: print(x['locus_id'], x['call_before'], '->', x['call_after'], x['defects'], file=sys.stderr)
