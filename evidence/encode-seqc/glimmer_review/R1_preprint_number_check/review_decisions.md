# R1 preprint number check — verified candidate decisions

- Reviewer output: `output.txt` SHA-256 `47b34fc4acc5dcc3273a9725791cc66ff40d28a57b9d2dfab834e8da6910ae7a`
- Reviewer status: advisory only. Numbers were not generated or changed by the reviewer.
- Output limit: `max_tokens=2048` reached (`finish_reason=length`). The stream contains **8 candidate objects**: 7 complete JSON objects + 1 trailing truncated object (`source_mismatch` about the 0.9739 context note, same subject as item 1).
- Deterministic text check: `verify_review_candidates.py` -> `verified_candidates.tsv` / `candidate_verification.json`.
- Human original-text check below was done against the current preprint v2 (SHA-256 at review time `2763697abc06a810…`) and evidence files.

| # | Glimmer candidate | Deterministic + human original-text check | Decision |
|---|---|---|---|
| 1 | Known item 0.9739 / ≥50 correlation: record_missing (high) | Value `0.9739223423003873`, n=11,280, Spearman `0.975522949916` is recorded in `encode_gene_corr/gene_corr_results.json` and README §9 (GPU recomputation 2026-12-23 08:28 KST). Preprint v2 current version also contains it (Results line 135, Table 2 lines 277–278, supplementary note line 325, source K41). Original source record still not found. The fact sheet known-item note used at call time was stale about the preprint text. | **Known item included; value verified; original source record still missing; no numeric error in current preprint.** |
| 2 | `141,834` annotated SEQC junctions vs evidence `141,830` (high) | Both numbers exist. `seqc_site_support/junction_classification_summary.json`: `class_counts.annotated=141,834` (156,986 rows). `seqc_site_support_results.json`: `gpu_class_vs_site_support[annotated].n_gpu_junctions=141,830` (156,982 unique coordinates; 4 coordinates occur on both strands). Preprint Results uses the row count; README §2.5 uses unique coordinates. | **Adopt as clarification candidate (same data, different denominator).** |
| 3 | ENCODE quantification marked reverse-stranded vs summary `inferred=stranded_or_other`, `option_used=unstranded` (medium) | Both strings exist in preprint Table 1 and evidence `encode/gene_counts_c3c_summary.json` / `isoform_counts_c4d_summary.json`. Accuracy record shows reverse-stranded orientation (R1 0.005854, R2 0.993034), but counts were made with the unstranded option. | **Adopt as terminology/option clarification candidate.** |
| 4 | ENCODE junction class percentages 4.9% / 9.2% vs exact fractions (medium) | `accuracy_encode_results.json` fractions: 0.04893314127349153 -> 4.9%, 0.09196128477925754 -> 9.2%. README §1.2 uses 4.9% / 9.2%. | **Rejected: rounding-consistent.** |
| 5 | SEQC alignment peak Tctl 84.4 °C record_missing (medium) | Not in 40-evidence folder; found in cited K5 `hw.summary.txt`: `tctl_c: max=84.40 … PEAK tctl_c=84.4`. | **Verified in cited K file; not a numeric mismatch (evidence-folder scope gap).** |
| 6 | SEQC gene counts 26,291 / 57,820; assigned 6,716,133 record_missing (medium) | Not in 40-evidence folder; found in cited K10 `gene_counts_summary.json`: `detected_genes=26291`, `gene_universe=57820`, `total_assigned_reads=6716133`. | **Verified in cited K file; not a numeric mismatch (evidence-folder scope gap).** |
| 7 | SEQC GSE47774 log2 Pearson 0.949 (n=20,718) record_missing (medium) | Not in 40-evidence folder; found in cited K21 `public_truth_comparison.json`: `raw_log2_all.pearson=0.9489993316767901`, `n=20718`. | **Verified in cited K file; not a numeric mismatch (evidence-folder scope gap).** |
| 8 | Table 2 0.973922342300 row vs fact-sheet note (source_mismatch, low) | Truncated object; same stale fact-sheet context issue as item 1. Value itself matches `encode_gene_corr/gene_corr_results.json` (SHA-256 `68610233b52628e15d06b6c570e293dd6f46ddb1699a10bf698a81c1fad52d50`). | **Duplicate/context only; no numeric mismatch.** |

## Count summary
- Candidates in reviewer output: **8** (7 complete + 1 truncated).
- Actionable clarification candidates after original-text check: **2** (items 2, 3).
- Known open item included: **1** (item 1; 0.9739/≥50).
- Rejected: **1** (item 4, rounding).
- Verified in cited K file outside the evidence folder: **3** (items 5–7).
- Truncated duplicate/context: **1** (item 8).

## Note
The preprint v2 and evidence README were updated by a concurrent task at 08:28–08:37 KST (0.9739 ≥50 recomputation, README §9, `encode_gene_corr/`, preprint K41). This review used the updated files. The fact sheet known-item wording (`facts/evidence_fact_sheet.md`, SHA-256 `1b2271dac1d6177d…`) still described the older preprint; `build_evidence_fact_sheet.py` was corrected afterwards and a corrected fact sheet is saved as `facts/evidence_fact_sheet_corrected.md` for future calls.
