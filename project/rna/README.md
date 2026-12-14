How `ref/rna_layer/rna_judgement.tsv` was made.

- `AP2_RNAseq_all_species.ipynb`: Google Colab notebook. Streams public RNA-seq runs (ENA), aligns them to the
  target regions with HISAT2 and writes junction and coverage tables plus BAMs.
- `judge_rna.py` + `targets_meta.json`: apply `RNA_DECISION_RULES.md` to the notebook output. The script reads
  call tables and coordinates from this study's working folders (paths inside); it is kept as a record, not as a
  general tool.
