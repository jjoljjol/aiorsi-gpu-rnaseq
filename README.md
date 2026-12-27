# From GPU completion to analysis kernels: restructuring a single-laptop RNA-seq pipeline around an alignment kernel

**Current preprint (complete paper, 2026-12-27):** `preprint/manuscript.md`, with figures in `preprint/figures/` (SVG). Published on Zenodo as Version v2, DOI [10.5281/zenodo.25677830](https://doi.org/10.5281/zenodo.25677830) (2026-12-27); also on Research Square, DOI [10.21203/rs.3.rs-12232924/v1](https://doi.org/10.21203/rs.3.rs-12232924/v1). The manuscript reports the monolithic GPU analysis line and its restructuring around registered analysis kernels, with measured results and stated limits. Earlier manuscript versions (v2–v4) and the supporting evidence below are retained as the historical record.

**현재 프리프린트 (완문, 2026-12-27):** `preprint/manuscript.md`, 피규어는 `preprint/figures/` (SVG). Zenodo Version v2, DOI [10.5281/zenodo.25677830](https://doi.org/10.5281/zenodo.25677830) (2026-12-27) 공개; Research Square DOI [10.21203/rs.3.rs-12232924/v1](https://doi.org/10.21203/rs.3.rs-12232924/v1)에도 공개되어 있다. 모놀리식 GPU 분석 라인과 이를 등록된 분석 커널 중심으로 재구성한 과정, 실측 결과와 한계를 담았다. 아래 이전 원고 버전(v2–v4)과 근거 자료는 역사 기록으로 유지한다.

---

# GPU-first RNA-seq on a single laptop iGPU — preprint and validation evidence (public release)

This repository is the public release of the preprint and selected supporting evidence for GPU-first RNA-seq on one laptop integrated GPU (iGPU): https://github.com/jjoljjol/aiorsi-gpu-rnaseq . The active work is framed for **on-premise analysis of benchtop short-read RNA-seq** in data-export-restricted settings and resource-limited laboratories. "Portable" is retained only in the narrow sense of a **single-laptop configuration**: mains or USB-C PD power is assumed, battery runtime was not measured, and network isolation was not measured. The preprint is publicly available here and has not yet been peer-reviewed. First public commit: `b7dea13`. The repository is public.

## Contents

- `preprint/manuscript.md` — current complete preprint (2026-12-27), Zenodo DOI 10.5281/zenodo.25677830. Figures: `preprint/figures/fig1.svg`–`fig5.svg`, `figS1.svg` (the two monolithic-pipeline figures are PNG in the published PDF and are not in this snapshot).
- `preprint/gpu-rnaseq-preprint-v4.md` — previous public preprint (v4, 2026-12-23). `preprint/gpu-rnaseq-preprint-v3.md` and `preprint/gpu-rnaseq-preprint-v2.md` are retained as historical versions; v1 is not included.
- `preprint/figures/mapping-methods-v4.png` — Figure 1 v4 (full-read seed/candidate stage vs STAR default local alignment; adapter mechanism not validated on these data). `preprint/figures/mapping-methods.png` is the historical v3 figure.
- `preprint/figures/source-data/` — raw CSV data for future figures (gene count scatter + MA, junction support histogram, thermal/GPU-utilization time series) and `README.md`. No new figure was generated from these CSVs in v4; production is deferred to SIM coordination.
- `preprint/references.md` — reference list (v4 adds edgeR [14]).
- `review/external-review-answers-20261223.md` — consolidated external-review answers (Korean) supporting the v3 revisions; paths use public placeholders.
- `evidence/encode-seqc/` — ENCODE ENCSR000AFM rep1 comparison against the published STAR BAM, SEQC site-level junction support comparison, SEQC recall audit, int64 BAM offset patch records, and number-check records.
- `evidence/v4-stranded-recount/` — ENCODE reverse-stranded recount metrics now used in the v4 main text; unstranded baseline retained in Supplementary Table S1 for comparison. README, CSV, JSON, and two gene-level reverse-stranded count TSVs (GPU and STAR).
- `evidence/v4-residuals/` — SEQC top residual classification TSV and README supporting v4 Table 11.
- `evidence/deg-repro/` — exploratory multi-sample DEG reproducibility run on public counts (complete with 12/12 PASS after the `t3fix_20261223/` fix). This is not an end-to-end DEG run on our GPU alignment/quantification counts.
- `NOTICE-GASAL2.md` — GASAL2 attribution, Apache-2.0 license statement, and prebuilt-binary provenance (`commit not recorded`).
- `scripts/` — **selected scripts** (path-independent subset, not the full pipeline implementation): `make_mapping_methods_figure_v4.py` (Figure 1 v4 schematic), `deg_bulk_gpu.py`, `run_gpu_duty_thermal.sh`, `rise_guard.py`, `test_rise_guard.py`, `bam_parse_tx_gpu.py`, `build_transcript_model_gpu.py`, `export_h5ad.py`, `compare_isoform_switching.py`, and C++ helper sources (`bam_parse_c3b.cpp`, `bam_parse_tx.cpp`, `bam_scan_boundaries.cpp`). Build binaries are not included.
- `CITATION.cff`, `.gitignore`, root `SHA256SUMS.txt` (checksums of the public repository files).

## v4 changes from review

- **Figure 1 and adapter narrative corrected.** STAR default is local alignment with soft-clipping, and adapter clipping is optional; the earlier statement that STAR "cuts the read end first, then maps" was wrong. v4 states the actual difference (full read used from the seed/candidate stage), remakes Figure 1 (`mapping-methods-v4.png`), and states in the figure caption and abstract that adapter handling was not validated on these data (ENCODE ENCSR000AFM total RNA, RNA size >200 nt).
- **Framing refocused.** MinION/field introduction was cut down; the work is framed as on-premise benchtop short-read analysis, data-export-restricted settings, and resource-limited laboratories. "Portable" is defined as a single-laptop configuration with mains or USB-C PD power assumed, battery runtime not measured, and network isolation not measured; abstract conclusions were lowered to feasibility and concordance.
- **Factual corrections.** ENCODE sample described as fetal umbilical cord tissue (not "same cell line"); "bagua-style" removed and Go/Weiqi used; Table 4 wording corrected to "own counting applied to STAR BAM"; Next steps uses bioRxiv and removes scRNA-seq/NPU/translator roadmap items.
- **SEQC residual classification.** Added Table 11 and a Results paragraph classifying the largest GSE47774 residuals (EDARADD, VEGFA, ATXN3, RPL13AP5, RPS18, and others) into reference/symbol mapping duplication, overlapping-gene ambiguous-exclusion candidates, annotation/count-unit differences, and other/unresolved cases with the missing measurement stated.
- **Overclaims removed.** Statements that the pipeline could substitute for standard analysis or was expected to give better results were replaced by feasibility and concordance statements.
- **Internal notation removed from main text.** Inline source tags, K1–K46 source key references, `<DATA_ROOT>`/`<REPO_ROOT>`, and internal JSON filenames were removed from the preprint body and Source columns were dropped from tables; the project-internal key is retained outside the main text.
- **DEG moved to supplement.** The Table 4 DEG row and main-text DEG narrative were moved to one Supplementary note paragraph; "option 0" was removed, and edgeR [14] is cited for the NB GLM/Cox–Reid/QL F/BH method. The analysis remains exploratory, uses public counts, and is not end-to-end GPU evidence.
- **Abstract slimmed.** MAY_A recall decomposition and pacing counts were removed; the abstract now uses background–contribution–four key results–limitations structure and states the adapter and scope limits.
- **Discussion strengthened.** Added the meaning of mate-on-different-chromosome records (SEQC 838,778; ENCODE 1,418,271), the GPU BAM 0 secondary vs STAR 1,351,898 secondary records and forced-primary multi-mapper implications, and the "gene-span-contained unannotated" terminology with the ENCODE unannotated excess (10,917 vs 1,292; 8.4-fold) treated as a weakness.
- **Throughput notation.** SEQC wall time 3,644.133 s included 1,910 burst rests totaling 2,872.720 s (78.8%, about 79%); ENCODE wall time 7,988.446 s included 3,116 burst rests totaling 4,689.241 s (58.7%) and 11 pace waits (110.864 s). Both pairs/s figures include pacing and rest.
- **Authorship/disclosure placeholders.** Author Jongbong Park and affiliation DaNAgreen remain; corresponding author, CRediT contributions, and competing interests (AMD/HP support status) are explicit placeholders and were not filled in. The existing generative-AI statement is retained unchanged.
- **GASAL2 license/provenance.** `NOTICE-GASAL2.md` records Apache License 2.0 (official repository and BMC Bioinformatics paper Availability statement), attribution, a gfx1150 prebuilt library, and that the exact version/commit is not recorded (`commit not recorded`).
- **Reverse-stranded recount adopted as canonical.** Existing GPU and STAR BAMs were recounted with a reverse-stranded filter under the existing guard. Approved reverse-stranded values now replace the main-text ENCODE assigned, detected, and correlation rows and the relevant rows in Tables 2, 4, 5, and 8 (Table 8 assigned row only; footnote notes the decomposition was not re-derived). The unstranded baseline remains in Supplementary Table S1 for comparison. Peak Tctl and metrics are in `evidence/v4-stranded-recount/`.

## v3 changes retained

- Added **portable edge computing** framing in v3; v4 narrows this to on-premise single-laptop configuration as described above.
- Title and abstract use **GPU-first**; contribution lists GPU kernels for alignment, junction classification, and quantification, with CPU retained for file I/O, BAM sort/index, and orchestration.
- ENCODE mapped-rate wording avoids implying higher sensitivity: both 84.02% and 73.99% are primary mapped over 24,547,398 primary reads. Added read-category decomposition and C3 wording (+2,469,262 no-exon-overlap, +3,339 assigned, −11,327 ambiguous; assigned ratio 1.00028).
- Added alignment throughput, `rocm-smi` sampling detail (0.25 s configured; about 0.58 s effective), mean GPU use (11.20% / 11.03%) as a host-bound signal, and the un-itemized ~2,742 s ENCODE alignment residual as a limitation.
- Added junction TP/FP/FN/precision/recall/F1 table (≥1/3/5/10/20; exact coordinate+strand; F1 is agreement against STAR), SEQC MAY_A t=1/5/10 table, depth-matched procedure (f=0.008049, threshold 125, thinning 1−exp(−fS), no CI/test recorded), isoform EM/fallback definition (3.0842% GPU, 1.8808% STAR), DEG 12-check definitions and own-baseline limit, and no 95 °C resume verification.
- Corrected guard wording: `thermal_pause_count=0` means the internal pause threshold was not reached; pacing waits/rests occurred. Power-profile files read `balanced`; actual in-run power-saver use is not recorded.
- Added hardware/method/performance/Rust tables, parameter details (k=15/w=10, go_capture, GASAL2 scores, MAPQ rule, unstranded counting), and an Appendix pseudocode reconstructed from `main.cpp`/config.

**Partial code release.** This repository exposes only selected scripts needed for inspection, verification, and reproducibility of the reported checks. The core aligner, index builder, and the full set of GPU kernels are not included. This repository is not a complete source release of the pipeline.

## Exclusions from this public copy

- `seqc_site_support/junction_classification.tsv` (~13.0 MB) and `seqc_site_support/junctions.tsv` (~5.1 MB): full per-junction coordinate tables were excluded as bulky raw coordinate dumps. The summary JSON and summary TSVs are included; the binned histogram CSV for figure source data is included under `preprint/figures/source-data/`.
- `seqc_recall_audit/recall_audit_missing_top200.tsv`: excluded as specified. The main recall audit JSON and other summary TSVs are included.
- Full DEG result tables `gse37704/deg_results.tsv` (~1.9 MB) and `seqc_may_AB/deg_results.tsv` (~4.5 MB): excluded; `deg_summary.json`, `report.json`, and reproducibility metrics are included.
- Glimmer review internal artifacts (prompt, raw response stream, request/response JSON, server log, output text): excluded; the corrected fact sheet, review decisions, metrics, and verified-candidate TSV are included.
- Internal design document `design.md` and internal review prompt/response logs: excluded.
- Original FASTQ/BAM/SAM/RDA files, raw reads, and alignment outputs: excluded. No reads, alignments, or reference indexes are redistributed here.
- Build artifacts and binaries (`hybrid_align_*`, `gpugzip`, `libhybrid_rs.a`, `bam_parse_*`, `bam_scan_boundaries` executables), `__pycache__`, `*.pyc`, `backup_20261222_*`, `RESEARCH-ASSET-INVENTORY`, local generated JSON configs with absolute paths, and path-dependent scripts: excluded.
- No file in this folder is larger than 20 MB.

## What was changed in the public copy

Local absolute paths and identity strings were not retained in this public copy. Internal project evidence identifiers are not used in the v4 main text; the K1–K46 source key and project-internal records are retained outside the main text in project records and are available on request. Only public repository file paths and hashes are listed in the main text and v4 tables.

The per-folder `SHA256SUMS.txt` files inside `evidence/` are original evidence manifests and may not match the public copies where path substitution changed the text. Use the root `SHA256SUMS.txt` for the repository files. The source-of-truth hashes for numerical outputs are recorded in the JSON/TXT files and public evidence.

## Data sources and reproducibility

Public input data used by the experiments:

- **ENCODE ENCSR000AFM replicate 1** paired-end FASTQ (2×101 bp), total RNA library; comparison reference is the published STAR BAM `ENCFF796MMH.bam`. Reference annotation: hg19 + GENCODE v19. The v4 reverse-stranded recount uses the existing GPU BAM and the published STAR BAM read-only.
- **SEQC/MAQC-III**: UHRR sample A replicate 1, run `SRR897408` (paired-end 2×101 bp); site-level junction support tables are from Bioconductor `seqc` 1.48.0 (ILM 6 sites × samples A–D).
- **Public DEG count matrices**: GSE37704 (Figshare featureCounts matrix, Trapnell et al. 2013) and SEQC GSE47774 MAY counts (GEO). The exploratory DEG run uses public counts only (no new downloads, no FASTQ, no CPU statistical libraries) and is not end-to-end GPU evidence.

To inspect or reproduce results: use the commands recorded in the `commands.txt` and README files under `evidence/`. They are historical commands with local paths replaced by placeholders. The scripts expect an AMD ROCm GPU and PyTorch (the recorded runs used ROCm 10.2.0, PyTorch 2.15.0). Raw inputs and reference indexes are not included and must be obtained from their public sources. The exploratory multi-sample DEG reproducibility run is complete (12/12 harness checks pass on both datasets; n=3 vs 3; SEQC A/B are different RNA mixtures and technical lanes; no LFC shrinkage; SIGKILL/thermal-stop resume was not tested).

Figure source data CSVs are under `preprint/figures/source-data/`; they are documentation/source data only, and figure production is deferred to SIM coordination. Figure 1 v4 can be regenerated with `python3 scripts/make_mapping_methods_figure_v4.py` from the repository root.

## License

- **Code and scripts:** AIorSI Research License 1.0 (see `LICENSE`). Non-commercial research, academic, and educational use is allowed. Commercial use requires prior written consultation with the copyright holder, AIorSI. Keep the copyright and license notices; derivative works stay under the same terms; no warranty (as-is).
- **Preprint and evidence documents/figures:** CC BY-NC 4.0 (see `LICENSE-DOCS`), https://creativecommons.org/licenses/by-nc/4.0/
- **GASAL2:** Apache License 2.0; attribution and prebuilt-binary record are in `NOTICE-GASAL2.md`.
- **Commercial use inquiries:** open an issue at `https://github.com/jjoljjol/aiorsi-gpu-rnaseq` or contact AIorSI through the repository profile.
- The non-commercial research license on code is a software use condition; paid analysis service provision is a separate contract/consultation matter.

## Citation

See `CITATION.cff`. The public repository is `https://github.com/jjoljjol/aiorsi-gpu-rnaseq` (first public commit `b7dea13`). No external preprint DOI has been assigned yet; citation metadata will be updated when a DOI is available.

## Identity and secret scan

Earlier scans used a Python regex scan because `gitleaks` was not installed; no package manager was used. Pattern list and results (initial scan and **post-release rescan, 2026-12-23**):

| Pattern | Result |
|---|---:|
| Absolute local filesystem paths | 0 |
| Local username as a filesystem path | 0 |
| Local workstation hostname pattern | 0 |
| Personal name strings (project lead name variants) | 0 |
| Tailscale CGNAT range and private IPv4 addresses | 0 |
| `localhost` or `127.0.0.1` with port | 0 |
| Known API key/token prefixes (GitHub, OpenAI, AWS, Google) | 0 |
| Private key block (`-----BEGIN ... PRIVATE KEY-----`) | 0 |
| Password assignment (`password`/`passwd`/`pwd` = value) | 0 |
| Secret/token assignment (`secret`/`api_key`/`access_token`/`auth_token` = value) | 0 |
| Emails | 7 hits in public copy (5 in GENCODE metadata, 2 in this README), all public GENCODE contact `gencode@sanger.ac.uk` |
| gitleaks v8.30.1 `--no-git` full-tree scan (staging tree and fresh public clone, 2026-12-23) | 0 findings |

**Post-release rescan (2026-12-23):** the same Python patterns were rerun on the public repository files after the public-release edits. Results were unchanged: all listed identity/secret patterns 0 hits; only email hits were the public GENCODE contact `gencode@sanger.ac.uk`.

**gitleaks post-release scan (2026-12-23):** gitleaks **v8.30.1** (official GitHub release, linux x64 tarball; tarball SHA-256 verified against the release `gitleaks_8.30.1_checksums.txt`; binary SHA-256 `88f91962aa2f93ac6ab281d553b9e125f5197bbbce38f9f2437f7299c32e5509`) was downloaded temporarily and run without sudo or apt. Command: `gitleaks detect --no-git --source <public-repository-directory> --report-format json --report-path <report-file> -v`. The scan covered the staging tree and a fresh clone of the public repository at commit `2069124` (about 1.02 MB scanned per tree). Result: **0 findings** (no leaks) on both scans. All earlier Python regex scan results are unchanged.

**v4 scan (2026-12-23, before commit):** Python path/identity/secret regex scan over the v4 tree found 0 local absolute filesystem path hits in v4 files, 0 local username filesystem paths, 0 private-key/API-key/token/password hits, and no new email addresses; the only email hits remained the public GENCODE contact `gencode@sanger.ac.uk`. gitleaks **v8.30.1** `--no-git` full-tree scan on the v4 working tree found **0 findings** (about 8.8 MB scanned). The historical v3/v2 documents retain public `<DATA_ROOT>`/`<REPO_ROOT>` placeholders and a separate repository name containing `danagreen`; these are not local filesystem paths.
