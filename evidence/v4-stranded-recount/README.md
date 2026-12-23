# Reverse-stranded recount evidence (v4; canonical in main text)

This directory holds the before/after metrics for the ENCODE ENCSR000AFM rep1 reverse-stranded recount. The reverse-stranded numbers are used in the v4 main text and Tables 2, 4, 5, and 8; the unstranded baseline is retained in Supplementary Table S1 for comparison.

## Files

- `stranded_recount_before_after.csv` — unstranded (v3 baseline) and reverse-stranded metrics for gene and isoform counts: assigned totals, detected counts, assigned ratio, Pearson/Spearman correlations (all, both ≥10, both ≥50), and n values.
- `stranded_recount_metrics.json` — same metrics in JSON form.

## Method summary

- Inputs: the existing GPU BAM from ENCODE ENCSR000AFM rep1 (ENCODE accession ENCSR000AFM; project-run artifact retained outside this public copy) and the published STAR BAM `ENCFF796MMH.bam`, read-only.
- Strand filter added to the existing counting path: read 1 antisense to the gene strand; read 2 sense to the gene strand.
- Guard thresholds: warn 85 °C, resume 80 °C, critical 95 °C, start ≤65 °C. Thermal records were captured with the same guard/hardware monitor.
- Peak Tctl: GPU gene 70.2 °C; STAR gene 77.4 °C; GPU isoform 76.8 °C; STAR isoform 77.0 °C; plain BAM inflate GPU 51.6 °C, STAR 52.9 °C.
- Isoform detected counts use `count_float > 0`, consistent with the v3 baseline (unstranded GPU 65,249; STAR 61,550). Gene detected counts use integer count > 0.

This directory is a public evidence copy; project-internal run paths and logs are not redistributed here and are available on request.
