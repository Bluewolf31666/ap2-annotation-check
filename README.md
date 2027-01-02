# ap2-annotation-check

[![DOI](https://img.shields.io/badge/DOI-10.21203%2Frs.3.rs--12112418%2Fv1-0f7c7c)](https://doi.org/10.21203/rs.3.rs-12112418/v1)
[![Software DOI](https://img.shields.io/badge/Zenodo-10.5281%2Fzenodo.25186565-0f7c7c)](https://doi.org/10.5281/zenodo.25186565)
[![GitHub release](https://img.shields.io/github/v/release/Bluewolf31666/ap2-annotation-check?label=release&color=0f7c7c)](https://github.com/Bluewolf31666/ap2-annotation-check/releases/tag/v1.0.0)
[![Website](https://img.shields.io/badge/website-bluewolf31666.github.io-0f7c7c)](https://bluewolf31666.github.io/ap2-annotation-check/)
[![Licenses](https://img.shields.io/badge/licenses-MIT%20(code)%20%C2%B7%20CC%20BY%204.0%20(data)-5f7384)](LICENSE-DATA)

Project website: [bluewolf31666.github.io/ap2-annotation-check](https://bluewolf31666.github.io/ap2-annotation-check/) — overview, interactive tables of the RNA-layer verdicts and the hand-curated calls, verified data summary and reproducibility details.

Checks AP2/ERF gene models in six Solanaceae genome annotations and sorts each candidate locus into
**annotation error**, **real degeneration**, **undetermined** or **consistent**. Models are rebuilt from the genome
using cross-species guide proteins, so the call does not depend on the annotation being checked.

Species: *Solanum pennellii* (Sp), *S. lycopersicum* (Sl), *S. tuberosum* (St), *S. melongena* (Sm),
*Capsicum annuum* (Ca), *Nicotiana attenuata* (Na).

## Install

```
bash setup_env.sh            # creates the 'ap2check' environment from environment.yml
micromamba activate ap2check # or: conda activate ap2check
```

`setup_env.sh` uses micromamba, mamba or conda if one is installed, and otherwise downloads micromamba into `bin/`.
Tested on Linux with the versions pinned in `environment.yml`.

## Run

Reproduce the published results:

```
CONFIG=presets/paper.env bash run_pipeline.sh <genomes_dir> <work_dir> <out_dir>
```

`genomes_dir` must contain `Sp.fa Sl.fa St.fa Sm.fa Ca.fa Na.fa` (sources and MD5 in `genomes.tsv`). For the pepper
alternative-assembly check, add `Ca_alt.fa` (UCD10Xv1.1) and optionally a minimap2 index `Ca_alt.mmi`.
A full run of all six species takes about 22 min on 4 cores with 15 GB RAM. Stage 1-2 outputs in `work_dir` are
reused when present. Species can be given as extra arguments to run a subset.

Main outputs in `out_dir`: `all_calls.tsv`, `<sp>/final/classification.tsv`, `<sp>/final/final_models.faa`,
`ortholog_presence.tsv`, `SUMMARY.md` (includes the comparison with the hand-curated calls), and with the RNA layer
`calls_after_RNA.tsv`.

## Stages

| stage | script | what it does |
|---|---|---|
| 1-2 | `01_genome_scan.sh` | 6-frame ORF scan with PF00847; miniprot alignment of the guide set |
| 2b | `02_genome_ap2.py` | candidate loci (unannotated hits, flagged annotated genes) |
| 3 | `03_restore_models.py` | model rebuild per locus from guides; microexon rescue; ranking |
| 4 | `04_rna_classify.py` | RNA junction refinement and the call |
| 4b | `04b_alt_assembly.py` | defects checked in an independent assembly (when `<sp>_alt.fa` exists) |
| 5 | `05_ortholog_presence.py` | group presence/absence across genomes |
| 6 | `06_summarize.py` | summary and comparison with the hand-curated calls |
| 7 | `07a_gene_reads.py`, `07_rna_layer.py` | per-target RNA verdicts (when `RNA_JUDGEMENT` is set) |

## Options

Set as environment variables. `PRESET` and `CONFIG` files are sourced by `run_pipeline.sh`.

| variable | default | meaning |
|---|---|---|
| `PRESET` | `presets/AP2-VYL.env` | gene-family preset: microexon motif and length, guide motif, Pfam HMM |
| `CONFIG` | none | extra settings file; `presets/paper.env` gives the published run |
| `BIN` | folder of `hmmsearch` on PATH | where the tools are |
| `MP_CHUNK_BP` | 600000000 | genome chunk size for miniprot; lower it if memory runs out |
| `EXTRA_QUERY` | none | extra guide proteins (FASTA, headers `Species\|gene`) |
| `ALLOW_SELF_GUIDES` | 0 | 1 = use same-species paralogs when fewer than 3 guides align |
| `GUIDE_QC` | 1 | drop guides lacking the motif most guides carry; non-motif microexons need guides from >= 2 species |
| `MODEL_QC` | 1 | length cap vs guides, start-Met extension, keep complete annotations |
| `MOTIF_FREE_MICROEXON` | 0 | 1 = also scan for microexons by domain score only (`MOTIF_FREE_BITS`, 9) |
| `ALT_INDEX` | `<sp>_alt.mmi` if present | minimap2 index of the alternative assembly |
| `NONDM_RUNS` | none | RNA runs not from the reference genotype (used for junctions only) |
| `RNA_JUDGEMENT`, `RNA_TARGETS`, `RNA_BAM_DIR` | none | inputs of the RNA layer (bundled in `ref/rna_layer/`) |

Cutoffs: `MIN_GAIN` 8, `VYL_MIN_BITS` 3, `INTACT_IDENT` 0.70, `INTACT_COV` 0.90, `MIN_HMM_GAIN` 20, `MAX_INTRON`
25000, `PRESENT_IDENT` 0.75, `MAX_LEN_RATIO` 1.4, `MIN_NEWGENE_FRAC` 0.7, `DUP_OVERLAP` 0.9, `MIN_GENE_READS` 5.

## Reference inputs (`ref/`)

- `query_proteins.faa`: guide set. `AP2.hmm`: Pfam PF00847.
- `annotation/<sp>/coords.tsv`: gene, seqid, start, end, strand.
- `annotation/<sp>/genes.csv` and `annotation/restore_flags.csv` come from an earlier, protein-only step of the
  study (pipeline v1.1): `ap2_pipeline.py` classifies every annotated PF00847 protein against Arabidopsis reference
  domains (`genes.csv`), and `restore.py` flags annotated models whose structure disagrees with reciprocal-best
  orthologs in the other species (split model, N/C truncation, missing domain part, undetected or partial domain,
  ERF fusion, no start Met). Inputs were whole proteomes and GFF3 of the same releases as `genomes.tsv`.
  The files in `ref/` are byte-identical to that step's output. The scripts and configs are in `project/v1.1/`
  as a record (`ap2_pipeline.py`, `restore.py`, `config_v1.1.json`, `restore_config_v1.1.json`,
  `reference/ref_At_domains_v1.1.fasta`; paths in the configs point to the original working folders); they were not
  re-run from raw files for this release.
- In this pipeline those flags only decide which annotated genes are compared with the cross-species alignments
  (stage 2b: AP2-type genes plus any flagged gene). They do not set a call.
- `rna/`: RNA junction and coverage tables. `rna_layer/`: RNA verdicts, target regions and BAMs (how they were made:
  `project/rna/`).
- `curated/`: `expected_calls.tsv` lists the 19 loci that were examined by hand before the pipeline was written
  (December 2026); `restored_genome_curated18.faa` holds the 18 hand-made proteins. The 19 loci are the candidates
  from the protein-only step above plus unannotated AP2 loci from the annotation-independent genome scan, each
  checked on the genome sequence and, where reads existed, with public RNA-seq. Calls used these rules:
  - annotation error: an intact model exists in the genome (0 frameshifts, 0 in-frame stops, identity >= 0.70 and
    query coverage >= 90% to a guide from another species) that differs from the annotation; for split models,
    RNA junctions joining the two genes where available;
  - real degeneration: stop codons or frameshifts that are also present in an independent assembly (UCD10Xv1.1 for
    pepper) or in a copy with no reads;
  - undetermined: genome and RNA evidence disagree (e.g. only antisense junctions).

  The list is not independent of the pipeline: the same team made it, and the pipeline was developed while comparing
  against it. It shows that the automated rules reproduce the hand calls (19/19), not that the calls are correct;
  external support is the RNA layer, the alternative assembly and RefSeq (Table S, independent validation).
  Note: the three call rules above summarize how the recorded cases were decided; the underlying records do not
  contain them as a pre-written list, except the "intact" criterion.

`scripts/00_build_query.py` and `scripts/00_coords_from_gff.py` rebuild the guide set and coordinates from the
original annotation files.

## Data S1 (`ref/DataS1/`)

Final models and tables for the 89 candidate loci that were not called consistent before the RNA layer:

- `DataS1_models.faa`, `DataS1_models.gff3`: final protein models and GFF3 coordinates for the 89 loci —
  63 `annotation_error`, 13 `undetermined`, 11 `real_degeneration`, 2 `consistent` (after RNA). These are the
  final models for all 89 loci, not 89 "corrected" models.
- `DataS1_RNA_and_manual_model_fixes.faa`: 4 sequences (RNA-junction and manual model corrections). For the 4 loci
  in this file (`Ca_L055`, `St_L056`, `St_L070`, `St_L068`), this file supersedes the corresponding entries in
  `DataS1_models.faa`.
- `Table3_annotation_errors_AP2.tsv`: the 49 AP2-type `annotation_error` loci listed in Table 3.
- `calls_after_RNA.tsv`: calls for all 383 candidate loci before (`call`) and after (`call_after_RNA`) the RNA
  layer, with `rna_verdict`, `rna_detail` and `error_type` (after RNA: 63 `annotation_error`, 13 `undetermined`,
  11 `real_degeneration`, 296 `consistent`).

## Limits

This version reproduces the study's six species. `annotation/<sp>/genes.csv` and `annotation/restore_flags.csv` are
fixed outputs of the earlier, protein-only step of the study (pipeline v1.1; scripts and configs in `project/v1.1/`,
not re-run from raw files for this release), and species lists are written into `02_genome_ap2.py`,
`06_summarize.py`, `07_rna_layer.py` and the stage-5 loop in `run_pipeline.sh`. A new species or gene family
needs these inputs and code edits.

## Other files

`project/`: study-specific helpers, kept as a record. Genome unpacking from the split archives we received, the
RNA-seq notebook and decision rules, the domain-class table (`08_domain_classes.py`), the gene ID cross-reference
(`09_id_crosswalk.py`, needs DM v6.1 and RefSeq BLAST databases) and the v1.1 protein-only scripts and configs
(`project/v1.1/`, which produced `ref/annotation/`). `scripts/utils/`: small helpers.

## License

Code: MIT (`LICENSE`). Data tables and Data S1 files in `ref/curated/`, `ref/rna/`, `ref/rna_layer/` and `ref/DataS1/`: CC BY 4.0 (`LICENSE-DATA`).

## Citation

Choi, H. H. Annotation errors masquerade as domain defects: gene-level verification of AP2/ERF classification in six Solanaceae genomes. *Research Square* (preprint), posted 20 December 2026. https://doi.org/10.21203/rs.3.rs-12112418/v1 (CC BY 4.0)

Software (v1.0.0, archived release): Choi, H. H. (2026). ap2-annotation-check (v1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25186565 (MIT)

Author ORCID: [0000-0003-4248-4587](https://orcid.org/0000-0003-4248-4587)
