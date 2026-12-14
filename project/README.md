Study-specific files, kept as a record. Not needed to run the pipeline.

- `prepare_genomes_from_uploads.sh`: unpacks the genomes from the split zip archives we received. If you download
  the FASTA files directly, check them against `../genomes.tsv` instead.
- `rna/`: RNA-seq notebook, decision rules and the script that made `ref/rna_layer/rna_judgement.tsv`.
- `08_domain_classes.py`: annotated vs verified PF00847 domain classes (needs a domain table from hmmsearch).
- `09_id_crosswalk.py`: gene ID cross-reference (needs BLAST databases of other releases, e.g. DM v6.1, RefSeq).
