#!/bin/bash
# Stage 1+2 (annotation independent): 6-frame ORF scan + PF00847 HMM, and miniprot spliced alignment of the query set.
# usage: 01_genome_scan.sh <work_dir> <genome.fa> <query.faa> <AP2.hmm> [chunk_bp=600000000]
set -euo pipefail
BIN=${BIN:-$(dirname "$(command -v hmmsearch)")}; export PATH=$BIN:$PATH
W=$1; G=$(readlink -f $2); Q=$(readlink -f $3); H=$(readlink -f $4); CH=${5:-600000000}
HERE=$(cd $(dirname $0); pwd)
mkdir -p $W; cd $W
[ -f $G.fai ] || samtools faidx $G
# --- 1. ORF scan: split into chunks, getorf (ORF >= 30 aa between stops, all 6 frames), hmmsearch
if [ ! -s ap2_orf.domtbl ]; then
  rm -rf split orf; mkdir split orf
  seqkit split2 -p 16 -O split $G >/dev/null 2>&1
  ls split | xargs -P4 -I{} sh -c 'getorf -sequence split/{} -outseq orf/{}.orf -find 0 -minsize 90 -table 1 -auto'
  # drop ORFs > 50,000 aa (runs of N translate to X)
  cat orf/*.orf | seqkit seq -M 50000 > orfs.faa; rm -rf orf split
  hmmsearch --cpu 4 -E 1 --domE 1 --domtblout ap2_orf.domtbl --noali $H orfs.faa > /dev/null
  rm orfs.faa
fi
# --- 2. miniprot, genome split into chunks of <= CH bp (15 GB RAM)
if ! grep -q MPDONE run.log 2>/dev/null; then
  rm -rf mpchunks; mkdir mpchunks
  python3 -I $HERE/split_by_size.py $G mpchunks $CH
  : > mp.gff
  for c in mpchunks/*; do n=$(basename $c .fa)   # prefix IDs with the chunk name (miniprot restarts IDs per run)
    miniprot -t4 -I --gff --outn=3 -p 0.4 $c $Q 2>>mp.log | grep -v '^##gff-version' | sed "s/ID=MP/ID=${n}_MP/; s/Parent=MP/Parent=${n}_MP/" >> mp.gff; done
  rm -rf mpchunks; echo MPDONE >> run.log
fi
echo STAGE12_DONE
