# SEQC top residual classification evidence (v4)

`seqc_big_residual_classification.tsv` supports v4 Table 11 and the residual paragraph in the main text.

Columns: `gene_symbol`, `gpu_count`, `public_count`, `classification`, `evidence_or_reason`.

Classification used:
- UCSC refFlat transcript multiplicity and duplicate RefSeq accessions (`refFlat.txt.gz`);
- GENCODE v19 gene-span overlaps and gene types (`gencode.v19.annotation.gtf`);
- public GSE47774 transcript-level matrix rows for the same sample (column `SEQC_ILM_MAY_A_1_L01_ATCACG_BD0E99ACXX`).

Per-gene counts of ambiguous-excluded reads were not retained, and no read/fragment-matched public truth was computed. Where categories cannot be separated, the TSV marks the row unresolved and states the missing measurement. The categories are not mutually exclusive and no causal claim is made.
