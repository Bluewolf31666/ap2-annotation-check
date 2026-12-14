"""split FASTA into chunks of ~max_bp: split_by_size.py in.fa outdir max_bp"""
import sys, os
src, od, mx = sys.argv[1], sys.argv[2], int(sys.argv[3]); os.makedirs(od, exist_ok=True)
i = 0; size = 0; out = open(f'{od}/c{i:02d}.fa', 'w')
with open(src) as f:
    for l in f:
        if l.startswith('>') and size >= mx:
            out.close(); i += 1; size = 0; out = open(f'{od}/c{i:02d}.fa', 'w')
        if not l.startswith('>'): size += len(l) - 1
        out.write(l)
out.close()
