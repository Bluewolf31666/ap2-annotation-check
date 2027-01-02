#!/usr/bin/env python3
"""AP2/ERF 주석 오류(복원 후보) 자동 검출 — 단백질 + 유전자 위치(gff)만 사용. 게놈·RNA 불필요.

사용법:  python3 restore.py restore_config.json
config: {"out_dir": ..., "species": [{"code","pep","genes_csv","gff3"}, ...]}
  pep       : 헤더 '유전자ID|전사체ID' 단백질 FASTA(전체 프로테옴, 아이소폼 포함 가능)
  genes_csv : ap2_pipeline.py 출력 genes.csv
  gff3      : gene 줄에 ID=gene:<id> (Ensembl 형식 또는 prep_species.py 정규화본)

검출 유형(모두 '후보'; 확정은 게놈/RNA):
  split_model        같은 가닥 이웃 모델(5 kb 이내)과 이어 붙이면 AP2 도메인이 이어지는 경우
  no_start_M         대표 단백질이 M으로 시작하지 않음
  N_truncation       대응 유전자(RBH)가 정렬 시작 앞에 질의보다 30 aa 이상 더 가짐(질의 앞부분이 비정렬이면 표시: 읽기틀·잘못된 엑손 후보)
  C_truncation       같은 기준으로 C말단
  domain_missing_N/C 결손 구간에 대응 유전자의 AP2 도메인이 있음(도메인 자체가 잘림)
  domain_undetected  대응 유전자의 도메인 위치에 서열은 정렬되나 HMM 도메인 겹침 20% 미만(퇴화 또는 변이)
  domain_partial     같은 위치에서 겹침 20~50%(도메인 일부만 검출; 방법 한계 포함, 약한 신호)
  fusion             도메인 3개 이상이고 모두 ERF/DREB형(이웃 ERF 유전자 융합 후보)
  domain_count_anomaly 도메인 3개 이상이나 AP2형 포함(한 도메인이 HMM 히트 둘로 쪼개진 경우 등)
대응 유전자 = 종 간 상호 최고 BLASTp 히트(역방향은 bit score 1위 또는 일치도 1위), genes.csv의 모든 유전자 대상.
"""
import sys, os, re, gzip, json, csv, collections, subprocess, tempfile
import pyhmmer
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ap2_pipeline as P

WIN = 5000; MINEXT = 30; EDGE = 10; SEDGE = 15


def relaxed_scan(hmm, prots):
    """약한 조각까지(경계 검출용): i_evalue<1, 길이>=15."""
    blk = P.DigitalSequenceBlock(P.ab, [P.mk(n, s).digitize(P.ab) for n, s in prots.items()])
    out = {}
    for th in pyhmmer.hmmsearch(hmm, blk, E=10, domE=10, incdomE=10):
        for h in th:
            n = h.name if isinstance(h.name, str) else h.name.decode()
            out[n] = sorted((x.env_from, x.env_to) for x in h.domains if x.i_evalue < 1 and x.env_to - x.env_from >= 14)
    return out


def load(sp):
    pep = collections.defaultdict(dict)
    for h, s in P.fasta(sp['pep']).items():
        g, t = P.gid(h); pep[g][t] = s
    rows = list(csv.DictReader(open(sp['genes_csv'], encoding='utf-8-sig')))
    gp = P.gene_pos(sp['gff3']) if sp.get('gff3') else {}
    rep = {r['gene']: pep[r['gene']][r['transcript']] for r in rows}
    dom = {r['gene']: [tuple(map(int, x.split('-'))) for x in r['domain_positions'].split(';')] for r in rows}
    cls = {r['gene']: r['domain_class(nearest At ref)'].split(';') for r in rows}
    return pep, rows, gp, rep, dom, cls


def split_models(code, pep, rep, gp, hmm):
    order = collections.defaultdict(list)
    for g, (c, a, b, st) in gp.items(): order[(c, st)].append((a, b, g))
    for k in order: order[k].sort()
    longest = lambda g: max(pep[g].values(), key=len) if g in pep else ''
    pairs = set()
    for g in rep:
        if g not in gp: continue
        c, a, b, st = gp[g]; l = order[(c, st)]
        i = next(j for j, x in enumerate(l) if x[2] == g)
        for j in (i - 1, i + 1):
            if 0 <= j < len(l):
                x = l[j]; gap = (a - x[1]) if j < i else (x[0] - b)
                if 0 <= gap <= WIN and x[2] in pep:
                    lo, hi = (x[2], g) if j < i else (g, x[2])
                    up, dn = (lo, hi) if st == '+' else (hi, lo)   # 전사 방향 순서
                    pairs.add((up, dn, gap))
    if not pairs: return []
    prots = {}
    for up, dn, _ in pairs:
        for t, q in pep[up].items(): prots[f'{up}|U|{t}'] = q
        for t, q in pep[dn].items(): prots[f'{dn}|D|{t}'] = q
    fr = relaxed_scan(hmm, prots)
    res = []
    for up, dn, gap in pairs:
        U = [(t, q) for t, q in pep[up].items() if any(len(q) - e <= SEDGE for s, e in fr.get(f'{up}|U|{t}', []))]
        D = [(t, q) for t, q in pep[dn].items() if any(s <= SEDGE + 1 for s, e in fr.get(f'{dn}|D|{t}', []))]
        if U and D:
            (tu, su), (td, sd) = U[0], D[0]
            res.append(dict(species=code, gene=f'{up}+{dn}', type='split_model',
                            detail=f'gap {gap} bp; {tu} C말단 ...{su[-25:]} | {td} N말단 {sd[:25]}...', support=''))
    return res


def blast_rbh(allrep, tmp):
    fa = os.path.join(tmp, 'all.fa')
    with open(fa, 'w') as f:
        for k, s in allrep.items(): f.write(f'>{k}\n{s}\n')
    subprocess.run(['makeblastdb', '-in', fa, '-dbtype', 'prot', '-out', fa], capture_output=True, check=True)
    out = subprocess.run(['blastp', '-query', fa, '-db', fa, '-evalue', '1e-10', '-max_target_seqs', '200', '-max_hsps', '1',
                          '-num_threads', '2', '-outfmt', '6 qseqid sseqid qstart qend sstart send qlen slen bitscore qseq sseq'],
                         capture_output=True, text=True, check=True).stdout
    best = {}; bestid = {}; hits = {}
    for l in out.splitlines():
        p = l.split('\t'); q, s = p[0], p[1]; qs, ss = q.split('|')[0], s.split('|')[0]
        if qs == ss: continue
        bs = float(p[8]); pid = sum(a == b for a, b in zip(p[9], p[10])) / max(1, len(p[9])); alen = len(p[9])
        hits[(q, s)] = p
        if bs > best.get((q, ss), (0,))[0]: best[(q, ss)] = (bs, s)
        if alen >= 60 and pid > bestid.get((q, ss), (0,))[0]: bestid[(q, ss)] = (pid, s)
    # 대응 유전자: q의 종 X 최고 히트 s에 대해, s의 역방향 최고(bit score) 또는 최고 일치도(정렬 60 aa 이상)가 q.
    # (잘린 모델은 bit score에서 전장 파랄로그에 밀려 RBH에서 빠지므로 일치도 기준을 함께 씀)
    rbh = collections.defaultdict(list)
    for (q, ss), (bs, s) in best.items():
        qsp = q.split('|')[0]
        if best.get((s, qsp), (0, None))[1] == q or bestid.get((s, qsp), (0, None))[1] == q:
            rbh[q].append(hits[(q, s)])
    return rbh


def map_pos(qs, qseq, ss, sseq, spos):
    """대상(subject) 위치 spos → 질의 위치(정렬 안이면), 없으면 None."""
    i, j = qs, ss
    for a, b in zip(qseq, sseq):
        if j == spos and b != '-': return i if a != '-' else None
        if a != '-': i += 1
        if b != '-': j += 1
    return None


def ortholog_checks(allrep, alldom, rbh):
    res = []
    for q, hl in rbh.items():
        code, g = q.split('|'); L = len(allrep[q]); ev = collections.defaultdict(list)
        for p in hl:
            s = p[1]; qs, qe, ss, se, ql, sl = map(int, p[2:8]); qseq, sseq = p[9], p[10]
            sp = s.split('|')[0]
            if (ss - 1) - (qs - 1) >= MINEXT:
                tag = '' if qs <= EDGE + 1 else f'(질의 1-{qs - 1} 비정렬)'
                ev['N_truncation'].append(sp + tag)
                if any(e < ss for _, e in alldom[s]): ev['domain_missing_N'].append(sp + tag)
            if (sl - se) - (L - qe) >= MINEXT:
                tag = '' if L - qe <= EDGE else f'(질의 {qe + 1}-{L} 비정렬)'
                ev['C_truncation'].append(sp + tag)
                if any(b > se for b, _ in alldom[s]): ev['domain_missing_C'].append(sp + tag)
            for a, b in alldom[s]:
                if a >= ss and b <= se:
                    qa, qb = map_pos(qs, qseq, ss, sseq, a), map_pos(qs, qseq, ss, sseq, b)
                    if qa and qb:
                        ov = max([max(0, min(qb, y) - max(qa, x)) for x, y in alldom[q]] + [0]) / max(1, qb - qa)
                        if ov < 0.2: ev['domain_undetected'].append(f'{sp}:{qa}-{qb}')     # 서열은 정렬되나 도메인 없음
                        elif ov < 0.5: ev['domain_partial'].append(f'{sp}:{qa}-{qb}({ov:.2f})')  # 도메인 일부만 검출
        n = len(hl)
        for t, l in ev.items():
            res.append(dict(species=code, gene=g, type=t, detail=';'.join(l), support=f'{len(l)}/{n}'))
    return res


def main(cfgpath):
    cfg = json.load(open(cfgpath)); od = cfg['out_dir']; os.makedirs(od, exist_ok=True)
    hmm = P.build_hmm(); flags = []; allrep = {}; alldom = {}
    for sp in cfg['species']:
        pep, rows, gp, rep, dom, cls = load(sp); code = sp['code']
        for r in rows:
            g = r['gene']; allrep[f'{code}|{g}'] = rep[g]; alldom[f'{code}|{g}'] = dom[g]
            if not rep[g].startswith('M'):
                flags.append(dict(species=code, gene=g, type='no_start_M', detail=rep[g][:20], support=''))
            if len(dom[g]) >= 3:
                t = 'fusion' if all(c in ('ERF', 'DREB') for c in cls[g]) else 'domain_count_anomaly'
                flags.append(dict(species=code, gene=g, type=t, detail=';'.join(cls[g]) + ' @' + ';'.join(f'{a}-{b}' for a, b in dom[g]), support=''))
        flags += split_models(code, pep, rep, gp, hmm)
    with tempfile.TemporaryDirectory() as tmp:
        rbh = blast_rbh(allrep, tmp)
    flags += ortholog_checks(allrep, alldom, rbh)
    keys = ['species', 'gene', 'type', 'detail', 'support']
    with open(os.path.join(od, 'restore_flags.csv'), 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, keys); w.writeheader(); w.writerows(flags)
    tab = collections.Counter((x['species'], x['type']) for x in flags)
    types = sorted({t for _, t in tab}); codes = [s['code'] for s in cfg['species']]
    with open(os.path.join(od, 'restore_summary.csv'), 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.writer(f); w.writerow(['type'] + codes)
        for t in types: w.writerow([t] + [tab[(c, t)] for c in codes])
    print(open(os.path.join(od, 'restore_summary.csv'), encoding='utf-8-sig').read())


if __name__ == '__main__':
    main(sys.argv[1])
