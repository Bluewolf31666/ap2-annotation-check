#!/usr/bin/env python3
"""Stage 6: merge per-species calls, compare with the hand-curated results, write SUMMARY.md (stdout) + tables.
usage: 06_summarize.py <out_dir> [curated_dir]"""
import sys, os, csv, collections, difflib
O = sys.argv[1]; C = sys.argv[2] if len(sys.argv) > 2 else ''
SP = [sp for sp in ['Sp', 'Sl', 'St', 'Sm', 'Ca', 'Na'] if os.path.isdir(f'{O}/{sp}')]
def rd_fa(p):
    d = {}; k = None
    for l in open(p):
        l = l.strip()
        if l.startswith('>'): k = l[1:]; d[k] = ''
        elif k: d[k] += l
    return {a: b.rstrip('*') for a, b in d.items()}
rows = []
for sp in SP:
    p = f'{O}/{sp}/final/classification.tsv'
    if not os.path.exists(p): continue
    for r in csv.DictReader(open(p), delimiter='\t'): r['species'] = sp; rows.append(r)
prot = {}
for sp in SP:
    p = f'{O}/{sp}/final/final_models.faa'
    if os.path.exists(p):
        for k, v in rd_fa(p).items(): prot[k.split()[0]] = v
    p = f'{O}/{sp}/models/best_models.faa'
    if os.path.exists(p):
        for k, v in rd_fa(p).items(): prot.setdefault(k.split()[0], v)
alt = {}
for sp in SP:
    p = f'{O}/{sp}/final/alt_assembly_check.tsv'
    if os.path.exists(p):
        for r in csv.DictReader(open(p), delimiter='\t'):
            if r['filled_model']: alt[r['locus_id']] = r['filled_model']
have_cur = os.path.exists(f'{C}/expected_calls.tsv')
cur = rd_fa(f'{C}/restored_genome_curated18.faa') if have_cur else {}
exp = [e for e in csv.DictReader(open(f'{C}/expected_calls.tsv'), delimiter='\t') if e['species'] in SP] if have_cur else []

def find(e):
    k = e['key']
    for r in rows:
        if r['species'] != e['species']: continue
        if ':' in k:
            s, pos = k.rsplit(':', 1); pos = int(pos)
            ex = [tuple(map(int, x.split('-'))) for x in r['exons_final'].split(',')]
            if r['seqid'] == s and ex[0][0] - 2000 <= pos <= ex[-1][1] + 2000 and not r['genes_spanned_by_model']: return r
        elif k in (r['annotated_genes'] + ';' + r['genes_spanned_by_model']): return r
    return None

print('# AP2/ERF annotation check: summary\n')
print('## 1. Calls per species (all candidate AP2/ERF loci)\n')
print('| species | loci | annotation_error | undetermined | real_degeneration | consistent |')
print('|---|---|---|---|---|---|')
for sp in SP:
    c = collections.Counter(r['call'] for r in rows if r['species'] == sp)
    print(f'| {sp} | {sum(c.values())} | {c["annotation_error"]} | {c["undetermined"]} | {c["real_degeneration"]} | {c["consistent"]} |')
comp = []
if exp:
    print('\n## 2. Hand-curated cases: reproduced automatically?\n')
    print('| species | gene / locus | curated call | pipeline call | pipeline locus | protein vs curated | note |')
    print('|---|---|---|---|---|---|---|')
    for e in exp:
        r = find(e)
        if not r:
            print(f'| {e["species"]} | {e["key"]} | {e["curated_call"]} | **not found** | | | {e["curated_detail"]} |'); comp.append((e, None, 'not found')); continue
        pc = e['curated_protein']
        ps = alt.get(r['locus_id']) or prot.get(r['locus_id'], '')
        if pc and pc in cur:
            cs = cur[pc]
            if ps == cs: pv = 'identical'
            else:
                sm = difflib.SequenceMatcher(None, cs, ps, autojunk=False)
                diffs = [f'{op} {cs[a1:a2][:15] or "-"}->{ps[b1:b2][:15] or "-"} @{a1}' for op, a1, a2, b1, b2 in sm.get_opcodes() if op != 'equal']
                pv = f'differs ({len(cs)} vs {len(ps)} aa): ' + '; '.join(diffs[:3])
        else: pv = '(no curated protein)'
        same = 'yes' if r['call'] == e['curated_call'] else 'NO'
        print(f'| {e["species"]} | {e["key"]} | {e["curated_call"]} ({e["curated_detail"]}) | {r["call"]}: {r["error_type"][:120]} | {r["locus_id"]} | {pv} | call match: {same} |')
        comp.append((e, r, pv))
    n_call = sum(1 for e, r, pv in comp if r and r['call'] == e['curated_call'])
    n_prot = sum(1 for e, r, pv in comp if pv == 'identical')
    n_withprot = sum(1 for e, r, pv in comp if e['curated_protein'])
    print(f'\nCall reproduced: {n_call}/{len(exp)}. Protein identical: {n_prot}/{n_withprot}.\n')
print('## 3. Calls not in the curated list (need a look)\n')
keys = {id(r) for e, r, pv in comp if r}
print('| species | locus | call | type | genes | evidence | len (model/annotation) |')
print('|---|---|---|---|---|---|---|')
for r in rows:
    if id(r) in keys or r['call'] == 'consistent': continue
    print(f'| {r["species"]} | {r["locus_id"]} {r["seqid"]}:{r["exons_final"].split("-")[0]} | {r["call"]} | {r["error_type"][:100]} | {r["genes_spanned_by_model"] or "none"} | {r["evidence"]} | {r["len_final"]}/{r["len_annotation"]} |')
p = f'{O}/ortholog_presence.tsv'
if os.path.exists(p):
    print('\n## 4. AP2-type queries with no orthologous locus (reciprocal-best) in a genome\n')
    print('Absences supported by queries from >= 2 species whose best alignments fall on the same locus (a paralog):\n')
    ab = collections.defaultdict(list)
    for r in csv.DictReader(open(p), delimiter='\t'):
        if r['status'] == 'absent': ab[r['genome']].append(r)
    for g in SP:
        groups = []
        for r in sorted(ab[g], key=lambda x: x['best_locus']):
            loc = r['best_locus']
            for gr in groups:
                if loc and loc == gr['loc'] or (loc and gr['loc'] and loc.split(':')[0] == gr['loc'].split(':')[0] and
                        abs(int(loc.split(':')[1].split('-')[0]) - int(gr['loc'].split(':')[1].split('-')[0])) < 20000):
                    gr['q'].append(r); break
            else: groups.append(dict(loc=loc, q=[r]))
        for gr in groups:
            spp = {x['query'].split('|')[0] for x in gr['q']}
            if len(spp) >= 2:
                print(f'- {g}: ' + ', '.join(x['query'] for x in gr['q']) + f' -> best locus {gr["loc"] or "none"} ({gr["q"][0]["genes_at_locus"]}), identity ' +
                      '/'.join(f'{float(x["identity"]):.2f}' for x in gr['q'] if x['identity']))
with open(f'{O}/all_calls.tsv', 'w') as f:
    cols = ['species'] + [c for c in rows[0].keys() if c != 'species']
    w = csv.DictWriter(f, fieldnames=cols, delimiter='\t', extrasaction='ignore'); w.writeheader(); w.writerows(rows)
