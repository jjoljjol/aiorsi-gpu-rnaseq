# GPU-first RNA-seq on a single laptop iGPU — preprint and validation evidence (public release)

This repository is the public release of the preprint and selected supporting evidence for GPU-first RNA-seq on one laptop integrated GPU (iGPU): https://github.com/jjoljjol/aiorsi-gpu-rnaseq . The work is framed as **portable edge computing**: RNA-seq analysis where data are produced, on a single laptop within measured power and thermal limits, rather than on a remote server or cluster. The preprint is publicly available here and has not yet been peer-reviewed. First public commit: `b7dea13`. The repository is public.

## Contents

- `preprint/gpu-rnaseq-preprint-v3.md` — active public preprint (v3, 2026-12-23). `preprint/gpu-rnaseq-preprint-v2.md` is retained as a historical version; v1 is not included.
- `review/external-review-answers-20261223.md` — consolidated external-review answers (Korean) supporting the v3 revisions; paths use public placeholders.
- `preprint/references.md` — reference list.
- `preprint/figures/mapping-methods.png` — Figure 1 (adapter-handling read orders).
- `evidence/encode-seqc/` — ENCODE ENCSR000AFM rep1 comparison against the published STAR BAM, SEQC site-level junction support comparison, SEQC recall audit, int64 BAM offset patch records, and number-check records. Included: README, SHA256SUMS, JSON summaries, `commands.txt`, small summary/top-100 TSVs, selected logs and review summaries.
- `evidence/deg-repro/` — exploratory multi-sample DEG reproducibility run (option 0 public counts; complete with 12/12 PASS after the `t3fix_20261223/` fix). This is not an end-to-end DEG run on our GPU alignment/quantification counts; end-to-end DEG is the next gate. Included: README, `report.json`, `commands.txt`, summaries, repro metrics, thermal logs. Large score tables (`deg_results.tsv`) are excluded.
- `scripts/` — **selected scripts** (path-independent subset, not the full pipeline implementation): `deg_bulk_gpu.py` (NB GLM, Cox-Reid dispersion, QL F test, BH, diagnostics, reproducibility harness; SHA-256 `aa9026ad254ec6a80efc889b8dd4c17dfcf7da3be8671a2ef825d97a7236a993`), `run_gpu_duty_thermal.sh` (start gate, duty cycle, 90 °C throttle, 95 °C stop), `rise_guard.py`, `test_rise_guard.py`, `bam_parse_tx_gpu.py`, `build_transcript_model_gpu.py`, `export_h5ad.py`, `compare_isoform_switching.py`, and C++ helper sources (`bam_parse_c3b.cpp`, `bam_parse_tx.cpp`, `bam_scan_boundaries.cpp`). Build binaries are not included.
- `CITATION.cff`, `.gitignore`, root `SHA256SUMS.txt` (checksums of the public repository files).

## v3 changes from review

- Added **portable edge computing** framing: field/mobile sequencing versus remote analysis, the research question of local feasibility and maintained accuracy, and the recorded limits of offline, thermal, and validation scope.
- Title and abstract now use **GPU-first**; abstract contribution (b) lists GPU kernels for alignment, junction classification, and quantification, with CPU retained for file I/O, BAM sort/index, and orchestration.
- ENCODE mapped-rate wording no longer implies higher sensitivity: both 84.02% and 73.99% are primary mapped over 24,547,398 primary reads. Added the read-category decomposition and C3 wording (+2,469,262 no-exon-overlap, +3,339 assigned, −11,327 ambiguous; assigned ratio 1.00028).
- Added alignment throughput (1,232 SEQC pairs/s; 1,536 ENCODE pairs/s), `rocm-smi` sampling detail (0.25 s configured; about 0.58 s effective), mean GPU use (11.20% / 11.03%) as a host-bound signal, and the un-itemized ~2,742 s ENCODE alignment residual as a limitation.
- Added junction TP/FP/FN/precision/recall/F1 table (≥1/3/5/10/20; exact coordinate+strand; F1 is agreement against STAR), SEQC MAY_A t=1/5/10 table, depth-matched procedure (f=0.008049, threshold 125, thinning 1−exp(−fS), no CI/test recorded), isoform EM/fallback definition (3.0842% GPU, 1.8808% STAR; 2.44%/97.56% is not recorded), DEG 12-check definitions and own-baseline limit, and no 95 °C resume verification.
- Corrected guard wording: `thermal_pause_count=0` means the internal pause threshold was not reached; pacing waits/rests occurred (ENCODE 11 waits; SEQC 18 waits + 1,910 burst rests). Power-profile files read `balanced`; actual in-run power-saver use is not recorded.
- Added hardware/method/performance/Rust tables, parameter details (k=15/w=10, go_capture, GASAL2 scores, MAPQ rule, unstranded counting, GASAL2 license not recorded), and an Appendix pseudocode reconstructed from `main.cpp`/config. Go/Weiqi-style is marked as a high-level description.

**Partial code release.** This repository exposes only selected scripts needed for inspection, verification, and reproducibility of the reported checks. The core aligner, index builder, and the full set of GPU kernels are not included. This repository is not a complete source release of the pipeline.

## Exclusions from this public copy

- `seqc_site_support/junction_classification.tsv` (~13.0 MB) and `seqc_site_support/junctions.tsv` (~5.1 MB): full per-junction coordinate tables were excluded as bulky raw coordinate dumps. The summary JSON and summary TSVs are included.
- `seqc_recall_audit/recall_audit_missing_top200.tsv`: excluded as specified (recall missing top-200 table). The main recall audit JSON and other summary TSVs are included.
- Full DEG result tables `gse37704/deg_results.tsv` (~1.9 MB) and `seqc_may_AB/deg_results.tsv` (~4.5 MB): excluded; `deg_summary.json`, `report.json`, and reproducibility metrics are included.
- Glimmer review internal artifacts (prompt, raw response stream, request/response JSON, server log, output text): excluded; the corrected fact sheet, review decisions, metrics, and verified-candidate TSV are included.
- Internal design document `design.md` and internal review prompt/response logs: excluded.
- Original FASTQ/BAM/SAM/RDA files, raw reads, and alignment outputs: excluded. No reads, alignments, or reference indexes are redistributed here.
- Build artifacts and binaries (`hybrid_align_*`, `gpugzip`, `libhybrid_rs.a`, `bam_parse_*`, `bam_scan_boundaries` executables), `__pycache__`, `*.pyc`, `backup_20261222_*`, `RESEARCH-ASSET-INVENTORY`, local generated JSON configs with absolute paths, and path-dependent scripts: excluded.
- No file in this folder is larger than 20 MB.

## What was changed in the public copy

Local absolute paths and identity strings were replaced only in this public copy:

- the external data-disk path prefix -> `<DATA_ROOT>/...`
- the user home path prefix -> `<HOME>/...`
- the project tree path prefix -> `<REPO_ROOT>/...`
- other workspace mount paths -> `<AIOS_ROOT>/...`
- the workstation hostname -> `workstation`
- private/tailscale IP addresses -> `<PRIVATE_IP>` placeholders (if present)

The per-folder `SHA256SUMS.txt` files inside `evidence/` are original evidence manifests and may not match the public copies where path substitution changed the text. Use the root `SHA256SUMS.txt` for the repository files. The source-of-truth hashes for numerical outputs are recorded in the JSON/TXT files and in the preprint's source file key.

## Data sources and reproducibility

Public input data used by the experiments:

- **ENCODE ENCSR000AFM replicate 1** paired-end FASTQ (2×101 bp); comparison reference is the published STAR BAM `ENCFF796MMH.bam`. Reference annotation: hg19 + GENCODE v19.
- **SEQC/MAQC-III**: UHRR sample A replicate 1, run `SRR897408` (paired-end 2×101 bp); site-level junction support tables are from Bioconductor `seqc` 1.48.0 (ILM 6 sites × samples A–D).
- **Public DEG count matrices**: GSE37704 (Figshare featureCounts matrix, Trapnell et al. 2013) and SEQC GSE47774 MAY counts (GEO). The DEG run used option 0 (public counts only; no new downloads, no FASTQ, no CPU statistical libraries).

To inspect or reproduce results: use the commands recorded in the `commands.txt` and README files under `evidence/`. They are historical commands with local paths replaced by placeholders. The scripts expect an AMD ROCm GPU and PyTorch (the recorded runs used ROCm 10.2.0, PyTorch 2.15.0, GPU float64 for DEG). Raw inputs and reference indexes are not included and must be obtained from their public sources. The exploratory multi-sample DEG reproducibility run is complete (12/12 harness checks pass on both datasets; n=3 vs 3; SEQC A/B are different RNA mixtures and technical lanes; no LFC shrinkage; SIGKILL/thermal-stop resume was not tested). It uses option 0 public counts and is not an end-to-end DEG run on our GPU alignment/quantification counts; end-to-end DEG using our GPU alignment and quantification counts is the next gate.

## License

- **Code and scripts:** AIorSI Research License 1.0 (see `LICENSE`). Non-commercial research, academic, and educational use is allowed. Commercial use requires prior written consultation with the copyright holder, AIorSI. Keep the copyright and license notices; derivative works stay under the same terms; no warranty (as-is).
- **Preprint and evidence documents/figures:** CC BY-NC 4.0 (see `LICENSE-DOCS`), https://creativecommons.org/licenses/by-nc/4.0/
- **Commercial use inquiries:** open an issue at `https://github.com/jjoljjol/aiorsi-gpu-rnaseq` or contact AIorSI through the repository profile.
- The non-commercial research license on code is a software use condition; paid analysis service provision is a separate contract/consultation matter.

## Citation

See `CITATION.cff`. The public repository is `https://github.com/jjoljjol/aiorsi-gpu-rnaseq` (first public commit `b7dea13`). No external preprint DOI has been assigned yet; citation metadata will be updated when a DOI is available.

## Identity and secret scan

Earlier scans used a Python regex scan because `gitleaks` was not installed; no package manager was used. Pattern list and results (initial scan and **post-release rescan, 2026-12-23**):

| Pattern | Result |
|---|---:|
| Absolute paths `/run/media`, `/home`, `/mnt` | 0 |
| Local username as a filesystem path | 0 |
| Original workstation hostname pattern | 0 |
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

**gitleaks post-release scan (2026-12-23):** gitleaks **v8.30.1** (official GitHub release, linux x64 tarball; tarball SHA-256 verified against the release `gitleaks_8.30.1_checksums.txt`; binary SHA-256 `88f91962aa2f93ac6ab281d553b9e125f5197bbbce38f9f2437f7299c32e5509`) was downloaded to `/tmp` and run without sudo or apt. Command: `gitleaks detect --no-git --source <PUBLIC_REPO_DIR> --report-format json --report-path <REPORT> -v`. The scan covered the staging tree and a fresh clone of the public repository at commit `2069124` (about 1.02 MB scanned per tree). Result: **0 findings** (no leaks) on both scans. All earlier Python regex scan results are unchanged.

