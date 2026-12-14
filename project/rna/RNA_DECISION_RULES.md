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
