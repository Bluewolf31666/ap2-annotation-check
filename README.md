# ap2-annotation-check

Checks AP2/ERF gene models in six Solanaceae genome annotations and sorts each candidate locus into
**annotation error**, **real degeneration**, **undetermined** or **consistent**. Models are rebuilt from the genome
using cross-species guide proteins, so the call does not depend on the annotation being checked.

Species: *Solanum pennellii* (Sp), *S. lycopersicum* (Sl), *S. tuberosum* (St), *S. melongena* (Sm),
*Capsicum annuum* (Ca), *Nicotiana attenuata* (Na).

## Install

```
micromamba create -f environment.yml      # or conda/mamba
micromamba activate ap2check
```

Tested with miniprot 0.18, HMMER 3.4, EMBOSS 6.6.0, SeqKit 2.14, samtools 1.25, minimap2 2.31, Python 3.11,
Biopython 1.88, pysam 0.24 on Linux (4 cores, 15 GB RAM).

## Run

```
bash run_pipeline.sh <genomes_dir> <work_dir> <out_dir> [species ...]
```

`genomes_dir` must contain `Sp.fa Sl.fa St.fa Sm.fa Ca.fa Na.fa` (see `genomes.tsv` for sources and MD5).
For the pepper alternative-assembly check, add `Ca_alt.fa` (UCD10Xv1.1) and optionally a minimap2 index `Ca_alt.mmi`.
Stages 3-6 take about 30 min for all six species; stages 1-2 (ORF scan and miniprot) take longer and are skipped
when their outputs already exist in `work_dir`.

Optional per-target RNA verdicts are applied as a separate layer:

```
RNA_JUDGEMENT=rna_judgement.tsv RNA_TARGETS=targets_all.fa RNA_BAM_DIR=bams/ bash run_pipeline.sh ...
```

## Stages

| stage | script | what it does |
|---|---|---|
| 1-2 | `01_genome_scan.sh` | 6-frame ORF scan with PF00847; miniprot alignment of the guide set |
| 2b | `02_genome_ap2.py` | candidate loci (unannotated hits, flagged annotated genes) |
| 3 | `03_restore_models.py` | model rebuild per locus from guides; microexon rescue; ranking |
| 4 | `04_rna_classify.py` | RNA junction refinement and the call |
| 4b | `04b_alt_assembly.py` | defects checked in an independent assembly (optional) |
| 5 | `05_ortholog_presence.py` | group presence/absence across genomes |
| 6 | `06_summarize.py` | summary and comparison with the hand-curated calls |
| 7 | `07a_gene_reads.py`, `07_rna_layer.py` | per-target RNA verdicts (optional) |
| - | `08_domain_classes.py`, `09_id_crosswalk.py` | domain-class table and gene ID cross-reference (run separately) |

Main outputs in `out_dir`: `all_calls.tsv`, `<sp>/final/classification.tsv`, `<sp>/final/final_models.faa`,
`ortholog_presence.tsv`, `SUMMARY.md`, and with the RNA layer `calls_after_RNA.tsv`.

## Settings

Cutoffs can be changed through environment variables (defaults in brackets): `MIN_GAIN` [8], `VYL_MIN_BITS` [3],
`INTACT_IDENT` [0.70], `INTACT_COV` [0.90], `MIN_HMM_GAIN` [20], `MAX_INTRON` [25000], `PRESENT_IDENT` [0.75],
`MAX_LEN_RATIO` [1.4], `MIN_NEWGENE_FRAC` [0.7], `MIN_GENE_READS` [5].
The microexon rules come from `presets/AP2-VYL.env` (the 9-nt exon encoding the VYL motif of the AP2 R1 domain);
another gene family needs its own preset.
`GUIDE_QC=0` and `MODEL_QC=0` switch off the guide and model checks.

## Reference inputs (`ref/`)

`query_proteins.faa` (guide set), `AP2.hmm` (Pfam PF00847), `annotation/` (gene coordinates and AP2/ERF gene lists
per species), `rna/` (RNA junction and coverage tables), `curated/` (hand-curated calls used as a check).
`scripts/00_build_query.py` and `scripts/00_coords_from_gff.py` rebuild the guide set and coordinates from the
original annotation files.

## Layout

`scripts/` pipeline stages, `scripts/utils/` small helpers, `presets/` gene-family settings, `ref/` frozen inputs,
`project/` study-specific genome unpacking.

## License

Code: MIT (`LICENSE`). Data tables in `ref/curated/` and `ref/rna/`: CC BY 4.0 (`LICENSE-DATA`).

## Citation

Manuscript in preparation.
