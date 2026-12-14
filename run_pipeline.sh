#!/bin/bash
# AP2/ERF annotation check: genome scan, cross-species alignment, model rebuild, RNA evidence, classification.
# usage: run_pipeline.sh <genomes_dir> <work_dir> <out_dir> [species...]   (options: see README)
set -euo pipefail
if [ $# -lt 3 ]; then
  echo "usage: $(basename "$0") <genomes_dir> <work_dir> <out_dir> [species...]" >&2
  echo "  genomes_dir holds <sp>.fa for each species (default: Sp Sl St Sm Ca Na); see README for options" >&2
  exit 1
fi
P=$(cd "$(dirname "$0")"; pwd)
GD=$1; W=$2; O=$3; shift 3
SPECIES=${*:-"Sp Sl St Sm Ca Na"}
export QUERY=$P/ref/query_proteins.faa ANN_DIR=$P/ref/annotation
export RNA_COVERAGE=$P/ref/rna/coverage_wholegenome.tsv
PRESET=${PRESET:-$P/presets/AP2-VYL.env}
[ -f "$PRESET" ] || { echo "preset not found: $PRESET" >&2; exit 1; }
source "$PRESET"
if [ -n "${CONFIG:-}" ]; then
  [ -f "$CONFIG" ] || { echo "config not found: $CONFIG" >&2; exit 1; }
  source "$CONFIG"
fi
HMM=$P/${PFAM_HMM:-ref/AP2.hmm}; [ -f "$HMM" ] || HMM=$PFAM_HMM

for t in hmmsearch miniprot getorf seqkit samtools python; do
  command -v $t >/dev/null || [ -x "${BIN:-}/$t" ] || { echo "$t not found (activate the environment, see README)" >&2; exit 1; }
done
export BIN=${BIN:-$(dirname "$(command -v hmmsearch)")}; PY=$BIN/python
for sp in $SPECIES; do
  [ -f $GD/$sp.fa ] || { echo "missing genome: $GD/$sp.fa" >&2; exit 1; }
  for f in coords.tsv genes.csv; do
    [ -f $ANN_DIR/$sp/$f ] || { echo "species '$sp' has no $ANN_DIR/$sp/$f" >&2; exit 1; }
  done
  if [ -f $GD/${sp}_alt.fa ]; then command -v minimap2 >/dev/null || [ -x "$BIN/minimap2" ] || { echo "minimap2 not found" >&2; exit 1; }; fi
done

mkdir -p $W $O
if [ -n "${EXTRA_QUERY:-}" ]; then cat $QUERY $EXTRA_QUERY > $W/query_used.faa; export QUERY=$W/query_used.faa; fi

for sp in $SPECIES; do
  echo "== $sp $(date)"
  bash $P/scripts/01_genome_scan.sh $W/$sp $GD/$sp.fa $QUERY $HMM ${MP_CHUNK_BP:-600000000}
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
