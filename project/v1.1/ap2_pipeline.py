#!/usr/bin/env python3
"""AP2 domain-level pipeline v1 (고정 기준으로 종별 실행).

사용법:  python3 ap2_pipeline.py config.json
config.json 예시는 config_phase1.json 참조.

입력(종마다): Pfam PF00847 단백질 FASTA, (선택) 인트론 포함 유전자 FASTA, (선택) gff3
고정 기준(reference/): AP2 도메인 HMM 시드, 애기장대 도메인(Nakano 2006 분류)
출력(종마다 out_dir/<code>/): genes.csv, flags.txt, summary.txt
"""
import sys, os, re, gzip, json, csv, collections
import numpy as np
import pyhmmer, pyfamsa
from pyhmmer.easel import Alphabet, TextMSA, TextSequence, DigitalSequenceBlock
from pyhmmer.plan7 import Builder, Background
from Bio.Seq import Seq

HERE = os.path.dirname(os.path.abspath(__file__))
OLD = int(pyhmmer.__version__.split('.')[1]) < 11
mk = lambda n, s: TextSequence(name=n.encode() if OLD else n, sequence=s)
ab = Alphabet.amino()


def fasta(path):
    op = gzip.open if path.endswith('.gz') else open
    out = {}; k = None
    for l in op(path, 'rt'):
        l = l.strip()
        if l.startswith('>'): k = l[1:]; out[k] = []
        elif k is not None: out[k].append(l)
    return {h: ''.join(s).rstrip('*') for h, s in out.items()}


def build_hmm():
    seeds = fasta(os.path.join(HERE, 'reference/hmm_seed_domains.fasta'))
    al = pyfamsa.Aligner(guide_tree='upgma').align([pyfamsa.Sequence(i.encode(), s.encode()) for i, s in seeds.items()])
    msa = TextMSA(name=b'ap2dom', sequences=[mk(x.id.decode(), x.sequence.decode()) for x in al]).digitize(ab)
    return Builder(ab).build_msa(msa, Background(ab))[0]


def scan(hmm, prots):
    blk = DigitalSequenceBlock(ab, [mk(n, s).digitize(ab) for n, s in prots.items()])
    out = {}
    for th in pyhmmer.hmmsearch(hmm, blk, E=1e-2, domE=1.0, incdomE=1.0):
        for h in th:
            n = h.name if isinstance(h.name, str) else h.name.decode()
            out[n] = sorted((x.env_from, x.env_to, round(x.score, 1)) for x in h.domains
                            if x.i_evalue < 0.05 and x.env_to - x.env_from >= 35)
    return out


def gid(h):  # BioMart 헤더: 유전자ID|전사체ID
    g, _, t = h.partition('|')
    return g.replace('gene-', ''), t.split(';')[0]


def load_species(cfg, hmm):
    pep = fasta(cfg['pep'])
    genes = collections.defaultdict(list)
    for h, s in pep.items():
        g, t = gid(h); genes[g].append((t, s))
    allp = {f'{g}|{t}': s for g, l in genes.items() for t, s in l}
    sc = scan(hmm, allp); best = {}
    for g, l in genes.items():
        c = sorted([(len(sc.get(f'{g}|{t}', [])), len(s), t, s, sc.get(f'{g}|{t}', [])) for t, s in l],
                   key=lambda x: (-x[0], -x[1]))
        n, L, t, s, d = c[0]
        if n == 0: continue  # 전체 프로테옴 입력 시 AP2 도메인 없는 유전자는 제외(Pfam 필터 역할)
        best[g] = dict(tx=t, seq=s, dom=d, ntx=len(l))
    return best


def classify(species, ref, margin=None):
    """모든 도메인을 애기장대 기준 도메인과 한 번에 정렬해 최근접 클래스를 부여."""
    ents = [(f'{c}|{g}|{k+1}', c, g, k + 1, len(v['dom']), v['seq'][a - 1:b])
            for c, sp in species.items() for g, v in sp.items() for k, (a, b, _) in enumerate(v['dom'])]
    rseq = {k: s for k, s in ref.items()}
    allseq = {**{f'REF|{k}': s for k, s in rseq.items()}, **{e[0]: e[5] for e in ents}}
    al = pyfamsa.Aligner(guide_tree='upgma').align([pyfamsa.Sequence(i.encode(), s.encode()) for i, s in allseq.items()])
    R = {x.id.decode(): x.sequence.decode() for x in al}
    ids = list(R); L = len(R[ids[0]])
    keep = [c for c in range(L) if sum(R[i][c] == '-' for i in ids) / len(ids) <= 0.6]
    AA = 'ACDEFGHIKLMNPQRSTVWY-'; code = {c: i for i, c in enumerate(AA)}
    M = {i: np.array([code.get(R[i][c], 20) for c in keep]) for i in ids}
    refk = [i for i in ids if i.startswith('REF|')]
    refc = [i.split('|')[-1] for i in refk]
    RM = np.array([M[i] for i in refk])
    out = {}
    for e in ents:
        a = M[e[0]]; m = (a[None, :] != 20) & (RM != 20); ok = m.sum(1)
        sim = np.where(ok >= 25, ((a[None, :] == RM) & m).sum(1) / np.maximum(ok, 1), 0)
        o = np.argsort(-sim)[:3]
        vote = collections.Counter(refc[j] for j in o).most_common(1)[0][0]
        top1 = refc[o[0]]; note = ''
        if top1 != vote:
            vbest = max(sim[j] for j in range(len(refc)) if refc[j] == vote)
            if margin is not None and sim[o[0]] - vbest >= margin: note = f'top1>{vote}'; vote = top1   # v1.1: 참조 수가 적은 분류(Soloist 등) 보정
            else: note = f'vote≠top1({top1})'
        out[(e[1], e[2], e[3])] = (vote, round(float(sim[o[0]]), 2), refk[o[0]].split('|')[1], note)
    return out


def mrna_scan(sp_code, sp, cfg, hmm):
    """주석 mRNA 번역에서 주석 단백질 밖의 AP2 도메인 조각 검색(gene FASTA + gff3 필요)."""
    genes = {}
    for h, s in fasta(cfg['gene']).items(): genes[gid(h)[0]] = s
    gp = {}; ex = collections.defaultdict(list)
    want = {v['tx'] for v in sp.values()}
    op = gzip.open if cfg['gff3'].endswith('.gz') else open
    for l in op(cfg['gff3'], 'rt'):
        if l.startswith('#'): continue
        p = l.rstrip('\n').split('\t')
        if len(p) < 9: continue
        if p[2] == 'gene':
            m = re.search(r'ID=gene:([^;]+)', p[8])
            if m: gp[m.group(1).replace('gene-', '')] = (p[0], int(p[3]), int(p[4]), p[6])
        elif p[2] == 'exon':
            m = re.search(r'Parent=transcript:([^;]+)', p[8])
            if m and m.group(1) in want: ex[m.group(1)].append((int(p[3]), int(p[4])))
    frags = {}; skipped = 0
    for g, v in sp.items():
        if g not in genes or g not in gp or v['tx'] not in ex: skipped += 1; continue
        c, a, b, st = gp[g]; s = genes[g]
        if len(s) != b - a + 1: skipped += 1; continue
        e = sorted(ex[v['tx']]); e = e[::-1] if st == '-' else e
        mr = ''.join(s[x - a:y - a + 1] if st == '+' else s[b - y:b - x + 1] for x, y in e)
        for f in range(3):
            t = str(Seq(mr[f:len(mr) - ((len(mr) - f) % 3)]).translate()); pos = 0
            for seg in t.split('*'):
                if len(seg) >= 40: frags[f'{g}|{f}|{pos}'] = seg
                pos += len(seg) + 1
    sc = scan(hmm, frags); flags = {}
    for k, d in sc.items():
        g = k.split('|')[0]
        ann = [sp[g]['seq'][a - 1:b] for a, b, _ in sp[g]['dom']]
        for a, b, scr in d:
            seq = frags[k][a - 1:b]
            if not any(sum(1 for x, y in zip(seq, an) if x == y) >= 0.8 * min(len(seq), len(an)) for an in ann):
                flags.setdefault(g, []).append(seq)
    return flags, skipped, gp


def gene_pos(gff3):
    """gene FASTA 없이 gff3(ID=gene:<id>)만으로 유전자 위치(탠덤 검사용)."""
    gp = {}
    op = gzip.open if gff3.endswith('.gz') else open
    for l in op(gff3, 'rt'):
        p = l.rstrip('\n').split('\t')
        if len(p) >= 9 and p[2] == 'gene':
            m = re.search(r'ID=gene:([^;]+)', p[8])
            if m: gp[m.group(1).replace('gene-', '')] = (p[0], int(p[3]), int(p[4]), p[6])
    return gp


def tandem(sp, gp, calls, code, window=10):
    order = collections.defaultdict(list)
    for g, (c, a, b, st) in gp.items(): order[c].append((a, g))
    idx = {}
    for c, l in order.items():
        for i, (a, g) in enumerate(sorted(l)): idx[g] = (c, i)
    typ = lambda g: 'AP2' if any(calls.get((code, g, k + 1), ('',))[0].startswith('AP2') for k in range(len(sp[g]['dom']))) else 'other'
    byc = collections.defaultdict(list)
    for g in sp:
        if g in idx: byc[idx[g][0]].append((idx[g][1], g))
    res = []
    for c, l in byc.items():
        l.sort(); cl = [l[0]]; groups = []
        for a, b in zip(l, l[1:]):
            if b[0] - a[0] <= window: cl.append(b)
            else: groups.append(cl); cl = [b]
        groups.append(cl)
        for gr in groups:
            if len(gr) >= 2 and any(typ(g) == 'AP2' for _, g in gr): res.append([(g, typ(g)) for _, g in gr])
    return res


def main(cfgpath):
    cfg = json.load(open(cfgpath)); outdir = cfg['out_dir']
    hmm = build_hmm(); ref = fasta(cfg.get('ref') or os.path.join(HERE, 'reference/ref_At_domains.fasta'))  # v1.1: Soloist 추가본은 config 'ref'로 지정
    sps = {s['code']: load_species(s, hmm) for s in cfg['species']}
    margin = cfg.get('top1_margin'); calls = classify(sps, ref, margin)
    for s in cfg['species']:
        code = s['code']; sp = sps[code]; od = os.path.join(outdir, code); os.makedirs(od, exist_ok=True)
        flags = {}; skipped = None; gp = {}
        if s.get('gene') and s.get('gff3'): flags, skipped, gp = mrna_scan(code, sp, s, hmm)
        elif s.get('gff3'): gp = gene_pos(s['gff3'])
        rows = []
        for g, v in sp.items():
            n = len(v['dom']); cl = [calls[(code, g, k + 1)] for k in range(n)]
            votes = ';'.join(c[0] for c in cl)
            single_ap2 = (n == 1 and cl[0][0].startswith('AP2'))
            rows.append([code, g, v['tx'], len(v['seq']), v['ntx'], n,
                         ';'.join(f'{a}-{b}' for a, b, _ in v['dom']), votes,
                         ';'.join(str(c[1]) for c in cl), ';'.join(c[2] for c in cl),
                         'Y' if single_ap2 else '', 'Y' if g in flags else '']
                        + ([';'.join(c[3] for c in cl)] if margin is not None else []))
        hdr = ['species', 'gene', 'transcript', 'length_aa', 'n_transcripts', 'n_domains', 'domain_positions',
               'domain_class(nearest At ref)', 'identity_to_ref', 'nearest_At', 'single_domain_AP2type', 'mRNA_extra_AP2_fragment'] + (['class_note'] if margin is not None else [])
        with open(os.path.join(od, 'genes.csv'), 'w', newline='', encoding='utf-8-sig') as f:
            w = csv.writer(f); w.writerow(hdr); w.writerows(rows)
        td = tandem(sp, gp, calls, code) if gp else []
        with open(os.path.join(od, 'flags.txt'), 'w') as f:
            for g, fr in flags.items(): f.write(f'{g}\textra_fragment\t{fr[0][:60]}\n')
            for t in td: f.write('tandem_cluster_with_AP2type\t' + ' | '.join(f'{g}[{y}]' for g, y in t) + '\n')
        dist = collections.Counter(r[5] for r in rows)
        with open(os.path.join(od, 'summary.txt'), 'w') as f:
            f.write(f'species {code}\ngenes {len(rows)}\ndomain_count_distribution {dict(sorted(dist.items()))}\n')
            f.write(f'single_domain_AP2type {[r[1] for r in rows if r[10]]}\n')
            f.write(f'mRNA_extra_fragment {sorted(flags)} (skipped {skipped})\n')
            f.write(f'tandem_clusters_with_AP2type {len(td)}\n')
        print(open(os.path.join(od, 'summary.txt')).read())


if __name__ == '__main__':
    main(sys.argv[1])
