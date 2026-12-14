#!/bin/bash
# AP2/ERF annotation check: genome scan, cross-species alignment, model rebuild, RNA evidence, classification.
# usage: run_pipeline.sh <genomes_dir> <work_dir> <out_dir> [species...]
#   genomes_dir holds Sp.fa Sl.fa St.fa Sm.fa Ca.fa Na.fa, optionally <sp>_alt.fa (+ <sp>_alt.mmi) for stage 4b
# optional env:
#   PRESET=<file.env>        microexon preset (default presets/AP2-VYL.env)
#   EXTRA_QUERY=<faa>        extra guide proteins ('Species|gene' headers); ALLOW_SELF_GUIDES=1 allows same-species paralogs
#   RNA_JUDGEMENT=<tsv>      per-target RNA verdicts; with RNA_TARGETS=<fa> and RNA_BAM_DIR=<dir> adds calls_after_RNA.tsv
set -euo pipefail
P=$(cd "$(dirname "$0")"; pwd)
GD=$1; W=$2; O=$3; shift 3
SPECIES=${*:-"Sp Sl St Sm Ca Na"}
export BIN=${BIN:-$(dirname "$(command -v hmmsearch)")}; PY=$BIN/python
export QUERY=$P/ref/query_proteins.faa ANN_DIR=$P/ref/annotation
export RNA_COVERAGE=$P/ref/rna/coverage_wholegenome.tsv
PRESET=${PRESET:-$P/presets/AP2-VYL.env}; source "$PRESET"
HMM=$P/${PFAM_HMM:-ref/AP2.hmm}; [ -f "$HMM" ] || HMM=$PFAM_HMM
mkdir -p $W $O
if [ -n "${EXTRA_QUERY:-}" ]; then cat $QUERY $EXTRA_QUERY > $W/query_used.faa; export QUERY=$W/query_used.faa; fi

for sp in $SPECIES; do
  echo "== $sp $(date)"
  bash $P/scripts/01_genome_scan.sh $W/$sp $GD/$sp.fa $QUERY $HMM
  $PY $P/scripts/02_genome_ap2.py $sp $W/$sp $ANN_DIR/$sp/coords.tsv $ANN_DIR/$sp/genes.csv \
      $ANN_DIR/restore_flags.csv $O/$sp/genome > /dev/null
  $PY $P/scripts/03_restore_models.py $sp $GD/$sp.fa $W/$sp $O/$sp/genome $ANN_DIR $QUERY $HMM $O/$sp/models 2> $O/$sp/models.log
  $PY $P/scripts/04_rna_classify.py $sp $GD/$sp.fa $O/$sp/models $ANN_DIR $QUERY $HMM \
      $P/ref/rna/junctions_hybrid_clean.tsv $P/ref/rna $O/$sp/final
  ALT=$GD/${sp}_alt.fa
  if [ -f $ALT ]; then
    [ -f $GD/${sp}_alt.mmi ] && export ALT_INDEX=$GD/${sp}_alt.mmi
    $PY $P/scripts/04b_alt_assembly.py $sp $GD/$sp.fa $ALT $O/$sp/final 2> $O/$sp/alt.log
  fi
done

ARGS=""; for sp in Sp Sl St Sm Ca Na; do [ -f $W/$sp/mp.gff ] && ARGS="$ARGS $sp:$W/$sp"; done
$PY $P/scripts/05_ortholog_presence.py $ANN_DIR $QUERY $O/ortholog_presence.tsv $ARGS
$PY $P/scripts/06_summarize.py $O $P/ref/curated > $O/SUMMARY.md

if [ -n "${RNA_JUDGEMENT:-}" ]; then
  $PY $P/scripts/07a_gene_reads.py $RNA_TARGETS $RNA_BAM_DIR $ANN_DIR $O/gene_primary_reads.tsv
  $PY $P/scripts/07_rna_layer.py $O/all_calls.tsv $RNA_JUDGEMENT $O/calls_after_RNA.tsv $O/gene_primary_reads.tsv > $O/rna_layer.log
fi
echo PIPELINE_DONE
