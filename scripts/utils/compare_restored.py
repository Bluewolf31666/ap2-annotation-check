"""Compare pipeline models with the manually curated restored set.
usage: compare_restored.py restored.faa model1.faa [model2.faa ...]"""
import sys, difflib
from Bio.Align import PairwiseAligner, substitution_matrices
def rd(p):
    d = {}; k = None
    for l in open(p):
        l = l.strip()
        if l.startswith('>'): k = l[1:]; d[k] = ''
        elif k: d[k] += l
    return {a: b.rstrip('*') for a, b in d.items()}
ref = rd(sys.argv[1]); mods = {}
for p in sys.argv[2:]: mods.update(rd(p))
al = PairwiseAligner(); al.mode = 'local'; al.substitution_matrix = substitution_matrices.load('BLOSUM62'); al.open_gap_score = -11; al.extend_gap_score = -1
for rk, rs in ref.items():
    sp = rk.split('|')[0]
    cand = [(al.score(rs.replace('*','X'), ms.replace('*','X')), mk) for mk, ms in mods.items() if mk.startswith(sp + '_')]
    if not cand: print(rk, 'NO MODEL'); continue
    sc, mk = max(cand); ms = mods[mk]
    st = 'EXACT' if ms == rs else 'DIFF'
    print(f'{st}\t{rk}\t{len(rs)}\t{mk.split()[0]}\t{len(ms)}\t{mk.split(" ",1)[1] if " " in mk else ""}')
    if st == 'DIFF':
        sm = difflib.SequenceMatcher(None, rs, ms, autojunk=False)
        for op, a1, a2, b1, b2 in sm.get_opcodes():
            if op != 'equal': print(f'    {op} curated[{a1}:{a2}]={rs[a1:a2][:70]}  pipeline[{b1}:{b2}]={ms[b1:b2][:70]}')
