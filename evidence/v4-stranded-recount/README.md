# Reverse-stranded recount evidence (v4; canonical in main text)

This directory holds the before/after metrics for the ENCODE ENCSR000AFM rep1 reverse-stranded recount. The reverse-stranded numbers are used in the v4 main text and Tables 2, 4, 5, and 8; the unstranded baseline is retained in Supplementary Table S1 for comparison.

## Files

- `stranded_recount_before_after.csv` — unstranded (v3 baseline) and reverse-stranded metrics for gene and isoform counts: assigned totals, detected counts, assigned ratio, Pearson/Spearman correlations (all, both ≥10, both ≥50), and n values.
- `stranded_recount_metrics.json` — same metrics in JSON form.
- `encode_gpu_gene_counts_reverse_stranded.tsv` — gene-level reverse-stranded counts from the GPU BAM (ENCODE ENCSR000AFM rep1).
- `encode_star_gene_counts_reverse_stranded.tsv` — gene-level reverse-stranded counts from the published STAR BAM (`ENCFF796MMH.bam`), produced by applying the same own counting path.

## Gene-level count files

Both TSV files have 57,821 lines (1 header + 57,820 data rows). They cover the same 57,820-gene GENCODE v19 universe in the same order (n = 57,820; 0 gene ID/name order mismatches).

| File | Data rows | Assigned read sum | Detected genes (>0) | SHA-256 |
| --- | ---: | ---: | ---: | --- |
| `encode_gpu_gene_counts_reverse_stranded.tsv` | 57,820 | 12,044,619 | 20,893 | `36ef84279c98a466bdce57e63aeec3dde838a753f988b89f1ac6873f18baaf41` |
| `encode_star_gene_counts_reverse_stranded.tsv` | 57,820 | 12,057,714 | 17,936 | `e71f9b9699c2cac3758feb6986524a9e1a91a37aa6aa7914eaab3f1d373a89fa` |

### Columns

| Column | Definition |
| --- | --- |
| `gene_id` | GENCODE v19 gene identifier, including the version suffix. |
| `gene_name` | GENCODE v19 gene symbol. |
| `count` | Reverse-stranded read count for the gene (integer). Read-level count: each eligible mate is counted separately; counts are not fragment-collapsed. |
| `length` | Gene length in bp: sum of merged exon interval lengths (union exons) for the gene. |

### Counting filters

- Strand rule: read 1 must be antisense to the gene strand; read 2 must be sense to the gene strand.
- Primary mapped reads only. Secondary, supplementary, duplicate, QC-fail, and unmapped records are excluded.
- MAPQ is not filtered.
- Annotation: GENCODE v19 gene model, merged exon intervals per gene.
- Unique-gene assignment only: reads overlapping more than one gene are excluded as ambiguous (featureCounts-like behavior).
- Gene universe: 57,820 genes. The files contain self-generated count tables; no FASTQ or BAM files are included. Gene identifiers, names, and lengths come from the public GENCODE v19 annotation. These evidence files are released under CC BY-NC 4.0 (see `LICENSE-DOCS`).

## Method summary

- Inputs: the existing GPU BAM from ENCODE ENCSR000AFM rep1 (ENCODE accession ENCSR000AFM; project-run artifact retained outside this public copy) and the published STAR BAM `ENCFF796MMH.bam`, read-only.
- Strand filter added to the existing counting path: read 1 antisense to the gene strand; read 2 sense to the gene strand.
- Guard thresholds: warn 85 °C, resume 80 °C, critical 95 °C, start ≤65 °C. Thermal records were captured with the same guard/hardware monitor.
- Peak Tctl: GPU gene 70.2 °C; STAR gene 77.4 °C; GPU isoform 76.8 °C; STAR isoform 77.0 °C; plain BAM inflate GPU 51.6 °C, STAR 52.9 °C.
- Isoform detected counts use `count_float > 0`, consistent with the v3 baseline (unstranded GPU 65,249; STAR 61,550). Gene detected counts use integer count > 0.

This directory is a public evidence copy; project-internal run paths and logs are not redistributed here and are available on request. The two gene-level TSVs contain no local paths, hostnames, or credentials.
