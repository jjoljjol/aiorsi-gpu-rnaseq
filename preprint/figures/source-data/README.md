# Figure source data (v4)

This directory contains the raw CSV data for figures to be produced in coordination with SIM. **No new figure was generated from these CSVs in v4**; only the source data and this README are provided. Figure 1 itself was remade separately as `preprint/figures/mapping-methods-v4.png` (conceptual schematic; no numeric data).

## Files

### 1. `encode_gene_scatter_ma.csv`
Source table for a gene-level scatter plot and MA plot comparing the GPU path and the published STAR BAM on ENCODE ENCSR000AFM rep1.

- Rows: 57,820 shared genes (gene_id), matched by `gene_id` between the GPU count TSV (`gene_counts_c3c.tsv`) and the STAR count TSV (`star_gene_counts.tsv`).
- Totals: GPU assigned 11,913,309; STAR assigned 11,909,970 (ratio 1.00028).
- Columns:
  - `gene_id`, `gene_name`
  - `gpu_count`, `star_count` — raw read-level counts (integer)
  - `gpu_cpm`, `star_cpm` — counts per million of assigned reads
  - `log2_gpu_count`, `log2_star_count` — log2(count + 1)
  - `log2_gpu_cpm`, `log2_star_cpm` — log2(CPM + 1)
  - `mean_log2_cpm` — MA x-axis, (log2_gpu_cpm + log2_star_cpm) / 2
  - `log2fc_gpu_minus_star_cpm` — MA y-axis, log2_gpu_cpm − log2_star_cpm
  - `abs_log2fc_cpm` — absolute value of the above
  - `both_ge10`, `both_ge50` — boolean flags for counts ≥10 or ≥50 in both BAMs
- Scatter: x = `log2_gpu_count`, y = `log2_star_count` (or CPM variants). MA: x = `mean_log2_cpm`, y = `log2fc_gpu_minus_star_cpm`.

### 2. `seqc_junction_support_histogram.csv`
Binned support histogram for SEQC SRR897408 junctions with the three-class annotation used in v4.

- Source: 156,986 junction rows classified against GENCODE v19 (annotated 141,834; gene-span-contained unannotated 8,659; unannotated 6,493). The original class key `known_but_unannotated` is mapped to `gene_span_contained_unannotated` for v4 terminology.
- Columns: `junction_class`, `support_bin`, `support_min`, `support_max`, `n_junctions`, `total_support`.
- Bins: 1, 2, 3–4, 5–9, 10–19, 20–49, 50–99, 100–499, ≥500. `support_max` is blank for ≥500.

### 3. `thermal_gpu_timeseries.csv`
Combined thermal and GPU-utilization time series for the two alignment runs.

- `dataset`: `SEQC_SRR897408_alignment` (6,946 rows) or `ENCODE_ENCSR000AFM_rep1_alignment` (13,703 rows).
- `timestamp`: monitor timestamp (local time as recorded).
- `elapsed_s`: seconds from the first sample of that dataset.
- `phase`, `cpu_pct`, `mem_used_gb`, `gpu_use_pct`, `gpu_vram_used_gb`, `gpu_sclk_mhz`, `gpu_power_w`, `tctl_c`, `edge_c`, `flag`: columns selected from the hardware monitor CSV. Tctl is an AMD control temperature, not a direct die/junction measurement. Sampling interval was configured at 0.25 s; effective row cadence was about 0.58 s in the long ENCODE run.

## Notes

- The CSVs contain no raw reads, alignments, or absolute local paths.
- No figure from these CSVs is included yet; figure production is deferred to SIM coordination.
- See `SHA256SUMS.txt` at the repository root for file hashes.
