# RNA decision rules

Written before the RNA results were seen; later changes are listed at the end.

## General
- Reads: HISAT2, MAPQ >= 1, reads from the same species' target regions only.
- A junction is supported if >= 2 reads (all runs of the species pooled) match the model intron exactly.
- Expression: < 10 aligned reads and no supported junction = `RNA_no_expression`; the genome call is kept and
  absence of reads is never used as evidence.
- Controls: most model introns of rice Os05g0389000, PLT10 and Os06g0657500 must be supported; runs failing this are flagged.
- Runs whose cultivar could not be confirmed are used for junctions only, not for stop codons or SNPs.

## Per defect type
| defect | annotation error confirmed | annotation supported | otherwise |
|---|---|---|---|
| missing VYL microexon | both microexon junctions >= 2 reads and 0 skipping reads | 0 inclusion and >= 3 skipping reads | both isoforms >= 2 reads: report ratio (not an error); else undetermined |
| split model | every joining intron >= 2 reads and >= half of model introns supported | 0 joining reads, >= 20 reads in region and >= 5 primary reads on each spanned gene | undetermined |
| truncation, missing exon, intron retention | >= 80% model introns supported and non-model junction reads <= 20% of supported reads | - | 50-80%: manual review; below: undetermined |
| unannotated gene | multi-exon: >= half of introns supported; single-exon: >= 10 reads | - | undetermined |
| real degeneration | - | an alternative junction avoiding the stop triggers review; otherwise kept | no reads: kept |

RNA only confirms. Calls with 2-4 reads are reported with their read counts.

## Changes after results were seen
1. Split models: a junction that crosses the midpoint of the joining intron with ends in two different annotated
   genes (>= 2 reads) also counts as joining (`confirmed_joined_transcript`, manual check).
2. Split models: "separate transcripts" needs >= 5 primary reads (MAPQ >= 1, no secondary) on each spanned gene
   (applied in `scripts/07a_gene_reads.py` and `scripts/07_rna_layer.py`).

## What the manual checks looked at

Verdicts marked `manual check` or `review` never change a call: `scripts/07_rna_layer.py` records them and keeps
the genome-based call. The rules did not say in advance what a manual check looks at. The checks below were done
on 2026-12-11 and are written down here after the fact.

- `partially_supported` (50-80% of model introns supported): occurred once, in the Arabidopsis control AT5G10510
  (5/6 introns). No Solanaceae locus fell in this range, so no call depends on it. No criterion was set for it.
- `confirmed_joined_transcript` (4 loci; RNA joins the two annotated genes at splice sites other than the model's).
  Checked: whether the RNA junction is canonical (GT-AG, GC-AG), whether it keeps the frame, and whether a model
  rebuilt with that junction matches a protein from an independent assembly or RefSeq better than the pipeline model.
  - Ca T459_24395+24396 (70 reads): canonical; the rebuilt 310-aa model matches RefSeq XP_016540315.2 better.
    Saved as a model fix; call unchanged.
  - St PGSC0003DMG400008264+8265 (221 reads): non-canonical (TG..TT) and frame-shifting; DM reads align without
    mismatches, so read as an assembly structure difference. Call stays undetermined.
  - Sl Solyc03g124110 and Ca T459_26888 (2 reads each): too few reads; not used.
- `review: alternative splicing may bypass defect` (6 loci called real degeneration or undetermined with a stop or
  frameshift). Checked: whether any canonical junction avoids the stop/frameshift and gives an intact ORF, and whether
  the reads carry the assembly's sequence at the defect.
  - Sp_L057, St 0017134, Ca_L073, Na_L059: no canonical junction gives an intact ORF. Degeneration kept.
  - Ca T459_26902 (RAV): all reads carry the UCD10X sequence, none the CM334 sequence (10-nt deletion) -> CM334
    assembly error. Call stays undetermined (set by the alternative-assembly check, stage 4b).
  - Sm Smechr0900299: the annotation is intact and RNA supports all 8 introns; the pipeline model had fused a
    neighbouring gene. Fixed by a stage-4 rule (MODEL_QC), not by the RNA layer; now consistent.

The verdicts and their details are in `ref/rna_layer/rna_judgement.tsv`.
