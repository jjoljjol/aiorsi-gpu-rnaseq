# GPU-first RNA-seq on a single laptop iGPU: alignment, junction classification, quantification, and thermal control

**Author:** Jongbong Park  
**Affiliation:** DaNAgreen  
**Version:** v4 public preprint (2026-12-23)  
**Status:** Public preprint, not peer-reviewed.

---

## Abstract

**Background.** Analysis of benchtop short-read RNA-seq data is commonly sent to servers or clusters, a barrier when data export is restricted, network access is limited, or local compute is small. We ask whether a complete paired-end path can run on one laptop integrated GPU (iGPU) with concordance to references, using SEQC/MAQC-III UHRR SRR897408 (HiSeq) and ENCODE ENCSR000AFM rep1. "Portable" means a single-laptop configuration; mains or USB-C PD power is assumed; battery runtime and network isolation were not measured. **Contribution.** We implement a GPU-first FASTQ-to-gene/isoform-count path (GPU BGZF/CRC/SHA-256 checks, alignment, junction classification, counting), with full-read seed/candidate use, GASAL2-HIP extension, and Go/Weiqi candidate search; CPU retains file I/O, BAM parsing, BAM sort/index, and orchestration. **Results.** On SEQC, alignment took 3,644.133 s and mapped 91.39% of 8,980,766 reads; 156,986 junctions were called (90.35% annotated, 5.52% gene-span-contained unannotated, 4.14% unannotated); gene counting assigned 6,716,133 reads (74.78%) to 26,291 genes, with log2 Pearson 0.949 (GSE47774) and Spearman 0.796 (RT-PCR). On ENCODE (24,547,398 reads), using reverse-stranded counting, GPU and STAR BAMs assigned 12,044,619 and 12,057,714 reads (ratio 0.99891); gene log2 Pearson was 0.9520 (0.9740 at counts ≥50), isoform log2 Pearson 0.9445, and junction F1 0.8800 (≥1) / 0.9117 (≥5) against STAR. Alignment peaked at 59.0 °C with mean GPU use 11.03% over 7,988.45 s. **Limitations.** Adapter handling was not validated on these data (ENCODE total RNA, RNA size >200 nt; no pre-trimming or spike-in comparison), and STAR default is local alignment with optional adapter clipping. Equal assigned totals do not establish equivalence; SEQC STAR comparison is missing, recall is a single-lane lower bound, and ENCODE unannotated calls exceed STAR (10,917 vs 1,292). Results support feasibility and concordance on one laptop, not equivalence to standard tools.

**Keywords:** RNA-seq; single-laptop configuration; on-premise analysis; GPU; iGPU; ROCm; GASAL2; junction classification; gene quantification; thermal control; SEQC/MAQC-III; ENCODE

---

## Introduction

Analysis of benchtop short-read RNA-seq data is still commonly sent to servers or clusters. This creates a gap in environments where data export is restricted, network access is limited, or local compute resources are small: sequencing can be done on site, while analysis depends on remote infrastructure. Offline and portable-device analysis precedents exist [9–13], but these address field sequencing, amplicon workflows, small portable devices, smartphone-class hardware, or edge base calling rather than a full human short-read RNA-seq path on a single laptop iGPU. Here, "portable" is used in a narrow sense: a single-laptop configuration; mains or USB-C PD power is assumed, battery runtime was not measured, and network isolation was not measured. The input data tested here are benchtop Illumina HiSeq paired-end short reads, not nanopore or field data. The question is whether a complete FASTQ-to-gene/isoform-count path is feasible on one laptop iGPU and whether its outputs show concordance with reference resources; we do not test a speed ranking against STAR or equivalence to standard tools.

The SEQC/MAQC-III project provides well-characterized human reference RNA samples (UHRR and HBRR), public count matrices, and RT-PCR measurements for accuracy assessment [1]. ENCODE provides public RNA-seq reads from fetal umbilical cord tissue and a published STAR alignment, which allows an alignment and junction comparison without running STAR ourselves. We used SEQC sample SRR897408 (UHRR sample A, replicate 1, Illumina HiSeq, MAY site lane L01) and ENCODE ENCSR000AFM replicate 1 to test an in-house GPU path that starts from paired FASTQ files and ends at gene-level and isoform-level counts. The path does not call STAR, HISAT2, minimap2, or another external aligner at runtime. It uses a GPU minimizer seed, a GASAL2-HIP pairwise extension core [4], a two-pass splice-junction workflow, GPU junction classification against GENCODE v19 [3], and GPU gene and isoform counting. Compression integrity checks and SHA-256 verification also run on the GPU. CPU code is limited to orchestration, file I/O, BAM binary parsing, and a small number of steps described below. The ENCODE STAR BAM was read only as an existing reference; no external tool was newly run for this work.

This report documents the exact configuration, measured outputs, and thermal behaviour of the runs, plus targeted CPU-path optimization in C++ and Rust. We separate measured facts from interpretation, place the operating and verification design in a supplementary note, and list items that were not measured.

---

## Methods

### Hardware and software

All runs were performed on one laptop: HP ZBook Ultra G1a 14" Mobile Workstation with an AMD Ryzen AI Max+ PRO 395 CPU (hardware maximum frequency 5,187,500 kHz, 5.19 GHz) and an integrated AMD Radeon 8060S Graphics GPU (gfx1150; 85.899 GB total VRAM reported by the PyTorch device query). The host ran kernel 7.3.9-2-cachyos. Software versions were ROCm 10.2.0 (`/opt/rocm/.info/version`), HIP 7.17.0 (`hipcc --version`), AMD clang 24.0.0git, and PyTorch 2.15.0. The prebuilt GASAL2 library targets gfx1150 and was run with `HSA_OVERRIDE_GFX_VERSION=11.5.0` and `HIP_VISIBLE_DEVICES=0`. Docker image `drylab-rnaseq:20261204` supplied `samtools` 1.20 / `htslib` 1.24 for the BAM stage.

### Input data and references

**SEQC dataset.** SEQC/MAQC-III UHRR sample A replicate 1, run SRR897408 (sample name `SEQC_ILM_MAY_A_1_L01_ATCACG_BD0E99ACXX`), paired-end 2×101 bp, with 4,490,383 read pairs and 8,980,766 reads. The reference was hg19 (GRCh37) with GENCODE v19 (Ensembl 74) annotation; the GTF header date was 2013-12-05 and the GTF SHA-256 was `946d6e09937fb3b4e9d4af65dff9557621e749794d93b47afd9d7a4a8354985d`. Precomputed GPU index and annotation caches were: `hybrid_k15_w10.idx` (k=15, w=10; 612,850,803 entries; pinned from mmap in 0.065 s in the final run), `junctions.bin` (344,651 annotated introns; SHA-256 `5b6172f612bd41f1bac08631f0a46f6874d274a5268cba72d6740090952c4ad6`), exons (562,680; exon adjacency 514,957), and `gene_model.bin` (57,820 genes; 324,422 merged exon intervals; 93 chromosomes; SHA-256 `13aa32262f5e5640b519676e9e0d59cdc20c662bfb47e128d67d531634750dbb`).

**ENCODE dataset.** ENCODE ENCSR000AFM replicate 1 (biosample ENCBS081RNA, donor ENCDO068AAA), paired-end 2×101 bp, 24,547,398 reads, reverse-stranded library (library metadata). Reads were `ENCFF001SBH.fastq.gz` and `ENCFF001SBI.fastq.gz`; reference was hg19 with GENCODE v19. The STAR comparator was the published ENCODE alignment `ENCFF796MMH.bam` (SHA-256 `903bf8daaae4263d946a9d911322199144312a4d78c52ccfd9f860a635052de1`), used read-only.

### GPU compression, checksum, and verification

Paired SEQC FASTQ files were recoded once from gzip to BGZF (R1: 403,436,321 B, 18,490 blocks; R2: 411,393,551 B, 18,490 blocks). The one-time deflate codec ran on CPU as an approved exception, with block pacing (6 ms sleep every 4 blocks; Tctl cap 78 °C). Runtime BGZF inflate, block CRC checks, and SHA-256 verification ran on the GPU through `gpu_io/gpugzip`. GPU inflate checks reported 0 failed blocks for both mates (455.673 ms and 443.494 ms) and matching SHA-256 values. FASTQ QC used `gpugzip qc` and completed in 2.131 s wall (GPU 1,690.43 ms: inflate 892.98 ms + statistics 797.45 ms; peak Tctl 53.1 °C), reporting 8,980,766 reads, 907,057,366 bases, Q20 0.892183, Q30 0.828661, GC 0.490722, and N fraction 0.000218. The final alignment binary `hybrid_align_mmap_gpugzip` read BGZF through the GPU inflate stream. For ENCODE, the same recode → GPU QC → GPU alignment sequence ran with `run_recode_qc_align.sh`.

### Alignment: adapter handling, candidate search, and GPU DP

The in-house splice-aware hybrid aligner (`hybrid_align_mmap_gpugzip`) used GPU minimizer seeding (`--seed-mode gpu`), GPU candidate selection, GASAL2-HIP pairwise extension [4], splice-aware split and chaining, and two passes; pass 2 added 7,425 novel junctions for 352,076 total in the pass-2 junction set. Genome sequence was accessed by read-only `mmap` (`SeqView`; 50-column line formula; only chromosome headers parsed; `load_genome` 0.000 s), and the index was mapped and pinned with `hipHostRegister` then copied asynchronously to the GPU (no CPU byte loop; `load_index` 0.065 s; `load_junc` 0.388 s). Effective configuration included `batch=512`, `chunk=512`, `resume_reads=5000000`, `chunk_reads=50000`, `max_read_len=101`, `passes=2`, `go_capture=1`, `go_capture_min_qgap=30`, `go_capture_max_span=200000`, `max_cands=6`, `max_chain_cands=10`, `splice_window=5`, `max_split_plans=4`, `burst_cap_s=0.20`, `burst_rest_s=1.50`, `align_pace_abs_c=66.0`, `align_resume_c=62.0`, `align_observe_s=5.0`, `align_max_c=85.0`, `thermal_limit_c=90.0`, and `thermal_abort_c=95.0`; `rise_abort_c` was 0. The minimizer index used k=15 and w=10 (612,850,803 entries; `max_occ=200`; 93 chromosomes). GASAL2 pairwise extension used match=2, mismatch=4, gap open=6, and gap extend=1, with alignment filters `aligned_q ≥ max(15, L/2)` and score ≥ L. GASAL2 is distributed under the Apache License 2.0: the official repository (`https://github.com/nahmedraja/GASAL2`) and the Availability statement of the BMC Bioinformatics paper [4] both state Apache-2.0. Attribution and notice text are in `NOTICE-GASAL2.md` at the repository root. The prebuilt library used here targets gfx1150; its exact upstream commit and build version are not recorded (`commit not recorded`). The exact compiled GASAL2 kernel symbol is also not recorded.

Two alignment design choices are shown in Figure 1. First, our aligner maps reads **with their adapters and linkers still attached**: the full read, including any adapter or linker bases, is used from the seed and candidate-query stage onward, and no adapter pre-trimming is applied. After mapping, bases that do not align to the genome become CIGAR `S` soft clips. STAR's default is local alignment with soft-clipping, and adapter clipping/trimming in STAR is optional rather than a prerequisite; STAR does not simply "cut the read end first, then map" in the default case. Published STAR BAM run options are not recorded here, so the exact STAR adapter settings cannot be reconstructed. The actual observed difference between the two pipelines is therefore at the seed/candidate stage (our full read is used from the start), not a general claim that STAR removes adapters before mapping. This dataset does not isolate or validate the adapter mechanism: no pre-trimming comparison, no adapter-length or soft-clip distribution, and no spike-in with known adapter content were recorded. In particular, ENCODE ENCSR000AFM is a total RNA library with RNA size >200 nt in the protocol metadata; adapter content was not independently measured, so adapter handling is not established as the cause of count or junction differences. Second, candidate exon and junction combinations are enumerated, then expanded in a Go/Weiqi manner: candidate exon/junction combinations are laid out as branches, the combination that explains the read best is chosen, and GPU dynamic programming (DP) extends the path to the end. The Go/Weiqi description is a high-level conceptual description, not a formal published search tree or pseudocode; a pseudocode reconstruction from the code and configuration is provided in the Appendix.

The SEQC alignment produced `out.sam` (2,437,936,071 B; SHA-256 `747d69d69aa559bdf5f0fc4b2b54a2da4729792802abb00382da70c0d15d8571`) and `junctions.tsv` (5,367,380 B; SHA-256 `5246c8f80c25bb98af250adac00a330a6f45bfb6f251387e080445d0b52404f0`). The ENCODE alignment produced `out.sam` SHA-256 `bd0d6a14c5b0430a04a7ddbc9dd5a613348c5d6feed165ffd41b91ce14e2ea6a` and `junctions.tsv` SHA-256 `cf3e58bfbea307b5e544e3d2fde0bc1cef2fbc1a2b63a9a4a2d0aa117d58a8ca`.

![Figure 1. Full-read seed/candidate order compared with STAR local alignment. Left: this pipeline uses the full read, including adapter/linker bases, from the minimizer seed and candidate-query stage; unaligned ends become CIGAR S soft clips after mapping. Right: STAR default local alignment can soft-clip read ends, and adapter clipping is optional; published run options are not recorded. The schematic shows the actual design difference at the seed/candidate stage, not a claim that STAR cuts the read end first. Adapter handling was not validated on these data (ENCODE ENCSR000AFM total RNA, RNA size >200 nt; no pre-trimming or adapter spike-in comparison).](figures/mapping-methods-v4.png)

**Figure 1.** Full-read seed/candidate handling in this pipeline versus STAR default local alignment. Left: the full read, including adapter/linker bases, is used from the seed and candidate-query stage, and unaligned bases are soft-clipped after mapping. Right: STAR's default local alignment can soft-clip read ends, and adapter clipping is optional; exact STAR run options are not recorded. The figure illustrates the actual difference at the seed stage, not a claim that STAR removes adapters before mapping. Adapter handling was not validated on these data (ENCODE ENCSR000AFM total RNA with RNA size >200 nt; no pre-trimming comparison).

### SAM validation, BAM conversion, and int64 BAM offset patch

`out.sam` was scanned for header and CIGAR/query-length consistency. For SEQC, one record, `SRR897408.3450177` (FLAG 73), carried CIGAR `5S2D95M` with SEQ length 101 (query-consuming length 100); `samtools` rejected the original SAM at this record. A derived copy `out.repaired.sam` changed one byte (leading soft clip `5S` to `6S`, giving `6S2D95M`; POS, 2D95M layout, SEQ, QUAL, and flags unchanged); the original `out.sam` was not modified. Coordinate sorting and indexing used `samtools 1.20 / htslib 1.24` in Docker (`--cpuset-cpus 0-3`, `sort -@ 3 -m 2G`) because no GPU SAM/BAM sort/index implementation was available in the repository. BAM equivalence was checked against the repaired SAM by per-record SHA-256 multiset comparison; `quickcheck`, `flagstat`, `idxstats`, and `view -c` were run. For ENCODE, 24,547,398 records were validated and 5 CIGAR/query-length mismatches were repaired in `out.repaired.sam`; errors were 0.

During the ENCODE post-processing, the plain BAM exceeded 2 GiB (5,864,835,033 B) and the boundary scanner failed because record offsets were stored in 32 bits. We patched the offset type from int32 to int64 in `bam_scan_boundaries.cpp`, and the offsets reader in `bam_parse_tx_gpu.py` now reads 8-byte offsets when the offsets file size equals 8 × n_records, else 4-byte offsets. The patched binary was rebuilt and tested on the 5,864,835,033 B plain BAM: it reported 24,547,398 records (matching SAM validation), an offsets file of 196,379,184 B (= 8 × n_records), a last offset of 5,864,834,806 (< BAM size), and scan time 1401.6 ms. Old and new source/binary SHA-256 values are recorded in `int64_patch/`; the backup is `backup_20261223_before_int64_offsets/`.

### Junction classification

Unique junctions in `junctions.tsv` were classified on GPU (`junction_classify_c2_gpu.py`) against the local GENCODE v19 intron cache and gene spans; CPU handled file I/O, GTF header reading, and TSV/JSON serialisation. Classes were defined as: **annotated** = exact `(chrom, start, end, strand)` match to one of the 344,651 GENCODE v19 exon-boundary introns; **gene_span_contained_unannotated** = not annotated but `[start, end]` fully contained in a same-strand GENCODE gene span; **unannotated** = neither. One representative containing gene per row was assigned (largest gene end; deterministic tie order). No external junction catalogue or measurement database was used for the SEQC classification. The same three-class rule was applied to ENCODE and to the published STAR junction BAM.

### Gene-level quantification

Quantification used the sorted BAM in two GPU stages (`gene_count_bam_gpu_c3.py`, script SHA-256 `e480cb4a109c88030ca685bb54fa2911fe511785c476c593742160a7f359c248`). Stage 1 inflated the BAM on GPU via `gpugzip inflate-check --emit` (SEQC: 29,716 BGZF blocks; 1,936,396,021 B uncompressed; 0 failed blocks; GPU inflate 783.275 ms; wall 1.454 s). Stage 2 parsed the BAM binary on CPU (mmap; single thread limited to cores 0–3), then used GPU flag QC, exon-overlap search (`searchsorted` with lookback window 128), unique-gene assignment, and count accumulation (`index_add_`). Counting rules: read-level (each eligible primary mapped mate counted once; not fragment-collapsed); SEQC unstranded (s=0 equivalent), ENCODE reverse-stranded (read 1 antisense / read 2 sense to the gene strand); secondary, supplementary, duplicate (FLAG 0x400), QC-fail (FLAG 0x200), and unmapped reads excluded; reads overlapping more than one gene excluded as ambiguous; MAPQ not filtered; gene model = merged GENCODE v19 exon intervals. Strandedness was inferred from the fraction of uniquely assigned read 1 and read 2 alignments on the same strand as the assigned gene. For ENCODE, gene counting used the Rust-parser variant `c3c`. The library is recorded as reverse-stranded in the ENCODE metadata, and the same read-strand check gave read 1 same-strand 0.005854 and read 2 same-strand 0.993034; the counting summary records `inferred: stranded_or_other` and that the counting setting used was reverse-stranded (read 1 antisense / read 2 sense to the gene strand). For the ENCODE STAR comparison, the same GPU counting path with reverse-stranded counting was applied to the published STAR BAM. The ENCODE STAR BAM was not unique-only: flagstat recorded 25,899,296 total records, 24,547,398 primary records, 18,162,400 primary mapped reads, 19,514,298 mapped reads including secondary alignments, 1,351,898 secondary records, 0 supplementary, and 0 duplicates. Counting used primary mapped reads only; 84.02% and 73.99% are both primary mapped over the same 24,547,398 primary reads. The 75.35% flagstat mapped value uses all 25,899,296 records as its denominator, including secondary alignments.

### Isoform-level quantification

For ENCODE, a GPU isoform counting stage (`transcript_count_bam_gpu_c4d.py`, variant c4e for determinism) assigned reads to 196,520 transcripts; CPU handled only a BAM boundary scan, JSON/TSV I/O, and orchestration. Spliced reads were matched by exact intron-chain plus flanking exon bounds; unspliced reads were matched through a 16 kb bin to unique exon containment and exon-to-transcript candidates; only gene-consistent candidates were used. Ambiguous reads were allocated by sparse EM for 100 iterations. Reads with no transcript candidate were allocated within the assigned gene in proportion to compatible transcript counts, or to GENCODE transcript length when the gene had zero compatible reads; integer counts used largest-remainder rounding that preserves exact gene sums. The stage summary records that ENCODE isoform counting used the reverse-stranded setting (read 1 antisense / read 2 sense to the gene strand), consistent with the reverse-stranded library metadata. The published STAR BAM was counted by the same path as comparator. The unstranded fallback fractions and other unstranded-only derived statistics are retained in the Supplementary note comparison.

### C++ and Rust CPU hot-path work

After GPU offload, the language used for the CPU-side analysis path was itself a bottleneck. The Python CPU path set the wall time and heat of stages that touched large binary or text data, so the paths that directly handle hardware data — BAM record parsing, genome/index loading, and SAM line splitting and writing — were moved to C++ and Rust inside the native aligner and helper binaries. Python remains only a thin orchestration and logging layer. BAM record parsing was re-implemented in Rust (`bam_parse_rs` replacing C++ `bam_parse_c3b`) and index/exon/genome loading in the aligner (`rust_port/hybrid_align_mmap_rs` using a Rust library via FFI, plus `hybrid_load_rs`). Output identity was checked by SHA-256 of count TSV, SAM, junction TSV, and parsed-array hashes, plus binary fingerprints of index, genome, junction, and exon caches. Recorded results of this change: the Rust parser run (C3c) completed the quantification stage in 3.509 s at 52.0 °C peak Tctl with the same count TSV SHA-256 (`942520b7…f1bd`); the boundary scanner offset type was patched from int32 to int64 for BAMs over 2 GiB and re-tested at 24,547,398 records; and isoform counting with fixed integer counts and float64 reductions gave identical TSV hashes across four runs, including a pause/resume run.

### Hardware, method specification, and performance tables

Device verification used a read-only `rocminfo` call (output not saved as a file): `Name: gfx1150`, `Marketing Name: AMD Radeon 8060S Graphics`, `Device Type: GPU`; CPU: AMD Ryzen AI Max+ PRO 395; NPU: `aie2p Strix Halo`. gfx1151 is not the device. A desktop session with `HSA_OVERRIDE_GFX_VERSION=11.5.1` gave HIP error `device kernel image is invalid (200)`; the runner pins `11.5.0`.

**Table 5. Method specification from existing records.**

| Item | Recorded specification |
| --- | --- |
| Reference/index | hg19 + GENCODE v19; minimizer k=15, w=10, 612,850,803 entries, `max_occ=200`, 93 chromosomes; index file 4.6 GB |
| Seed/candidate search | GPU minimizer seed on both strands; `go_capture=1`, `min_qgap=30`, `max_span=200000`; `max_cands=6`, `max_chain_cands=10`, `splice_window=5`, `max_split_plans=4`, `passes=2` |
| DP scoring | GASAL2 `gasal_aln_async`: match=2, mismatch=4, gap_open=6, gap_extend=1; acceptance filters aligned_q ≥ max(15, L/2), score ≥ L |
| MAPQ rule | `best/second` score: second ≤0 →60; second <75% of best →60; <90% →30; <best →10; equal →0; unmapped 0; counting ignores MAPQ (MAPQ ≥0) |
| Rescue/pass 2 | No separate rescue algorithm recorded; pass 2 reuses pass-1 novel junctions to retry unresolved reads (ENCODE retried 5,626,641 reads; 193,141 improved) |
| Strandedness | Aligner preserves strand; SEQC counting uses **unstranded** (`s=0` equivalent, both strands); ENCODE counting uses **reverse-stranded** (read 1 antisense / read 2 sense to gene strand; metadata reverse-stranded, R1 same 0.00585 GPU / 0.00564 STAR) |
| Adapter handling | Full read mapped with adapters attached; unaligned ends output as CIGAR `S` soft clips; no pre-trimming. Soft-clip fraction/length distribution and a pre-trimming comparison are not recorded |
| GASAL2 license | Apache License 2.0 (official repository and BMC Bioinformatics paper Availability statement); attribution in `NOTICE-GASAL2.md`; prebuilt gfx1150 library; commit not recorded |

**Table 6. Alignment performance and memory from existing records (B6).**

| Metric | SEQC alignment | ENCODE alignment |
|---|---:|---:|
| Wall time | 3,644.133 s | 7,988.446 s (stage record 7,989.79 s) |
| GPU-use mean / max (`rocm-smi`) | 11.20% / 86.00% | 11.03% / 60.00% |
| Peak Tctl | 84.4 °C (hw summary); 84.5 °C (stage timing record) | 59.0 °C (hw summary); 56.9 °C (stage JSON) |
| Peak VRAM | 5.18 GB | 6.47 GB |
| Max RSS | 8,533 MiB | 8,560 MiB |
| Recorded GPU stages | seed kernel 45.719 s; candidate kernel 117.112 s; extension 32.903 s | seed kernel 142.275 s; candidate kernel 462.684 s; seed host stage 3,296.900 s; candidate GPU stage 1,501.663 s; extension 119.657 s |
| Throughput | 4,490,383 pairs / 3,644.133 s = **1,232 pairs/s** | 12,273,699 pairs / 7,988.446 s = **1,536 pairs/s** |

GPU-use sampling used `hw-monitor.sh` with `rocm-smi --showuse --showmeminfo vram --showclocks --showtemp --showpower --json`; `GPU use (%)` was stored as `gpu_use_pct`. The configured interval was 0.25 s; the effective row cadence was about 0.58 s (13,703 rows over 7,988.45 s on ENCODE). The recorded ENCODE alignment time components (load index 53.414 s, load reads 48.607 s, write 220.765 s, and the stages above) leave a residual of about 2,742 s that is not itemized in the records. Mean GPU use near 11% is a host/CPU-bound signal (candidate generation, I/O, and orchestration), not evidence of efficient GPU saturation; these are end-to-end rates for this in-house aligner, not a head-to-head comparison with STAR. The ENCODE wall time included 3,116 burst rests (4,689.241 s, 58.7%) and 11 pacing waits (110.864 s); the SEQC wall time included 1,910 burst rests (2,872.720 s, 78.8%) and 18 pace waits (347.536 s); throughput rates include this pacing and rest.

**Table 7. C++/Rust CPU hot-path before/after (B9).**

| Implementation | Wall time | GPU/compute time | Peak Tctl | Output identity |
|---|---:|---:|---:|---|
| C3 Python CPU parser (before) | 21.427 s (guard 24.0 s) | GPU 4.429 s | 93.1 °C | baseline |
| C3b C++ parser (`bam_parse_c3b`) | 3.584 s | GPU 2.122 s; parse 189.3 ms | 53.4 °C | count TSV SHA `942520b7…ef1bd` matches |
| C3c Rust parser (`bam_parse_rs`) | 3.509 s | GPU 2.091 s; parse 147.8 ms | 52.0 °C | count TSV SHA `942520b7…ef1bd` matches |

C3b/C3c parsed-array hashes, index/genome/junction/exon fingerprints, and synthetic SAM/junction SHA values were identical. The 21.4→3.58 s and 93.1→53.4 °C change is C3→C3b (C++ parser); the C3b→C3c (Rust) change is 3.584→3.509 s and 53.4→52.0 °C. Thermal conditions and guard handling differed between runs, so the wall-time change is not attributed solely to the parser.

### Thermal management and guards

Two existing guards were used, with no new background monitor. All SEQC stages used a start gate of Tctl ≤ 65 °C (alignment start 49.6 °C). Guard policy: 90 °C is the allowed ceiling and 95 °C is the hard stop; for long CPU-assisted work we also used a duty cycle (CPU on/off pulses) rather than continuous load.

1. **Alignment-internal pacing and guard.** Outer `run-guarded.sh` warn = 90 °C, abort = 95 °C; internal aligner cap 85 °C, hold at 66 °C and resume at 62 °C after a 5 s observation window, submit bursts of ≤0.2 s followed by a 1.5 s rest, batch 512, `rise_abort` disabled.
2. **BAM validation, sort, and verification.** Existing `thermal_guard_run.py`: pause at 80 °C, resume at ≤75 °C, abort at 92 °C.
3. **Junction classification and gene quantification.** `run-guarded.sh` with warn/pause 85 °C, resume below 80 °C, critical kill 95 °C, start max 65 °C. The first SEQC quantification attempt also had a rise-rate abort (15 °C per 10 s, minimum 78 °C), which fired at 93.5 °C; this rise-rate abort was disabled (`--rise-abort-c 0`) for the final retry while the 85/80/95 thresholds were kept.
4. **ENCODE and SEQC downstream CPU work.** Runs used `run-guarded.sh` with warn 85 °C / resume 80 °C / critical kill 95 °C, and the ENCODE alignment ran with this guard. For the SEQC recall audit, a duty-cycled runner limited to 2 CPU cores used 1.2 s on / 3.0 s off with a 4 s cooldown between phases, under the rule "≤90 °C allowed, ≥95 °C hard stop". The final audit run (wall 222 s) peaked at 93.0 °C; two earlier direct runs without duty cycle were stopped by the guard at 95.2 °C and 95.4 °C with no output.

Hardware temperature (Tctl, edge), GPU use, GPU power, VRAM, clock, CPU use, and memory were logged by `hw-monitor.sh`/`hw-summary.sh`. §0-1 rule targets a step ceiling of 85 °C (2026-12-22 approval in the internal design record).

Tctl is an AMD control temperature read by `sensors`, not a direct die/junction measurement; the monitor also records `edge`. The configured sampling interval was 0.25 s (effective row cadence about 0.58 s in the long ENCODE run). Ambient temperature, a throttle-event counter, and an actual in-run power-profile record are **not recorded**. The recorded ENCODE pre/post power-profile files all read `balanced`; an earlier statement that the run used `power-saver` is not supported by those files. **`thermal_pause_count=0` means only that the internal pause threshold was not reached**: ENCODE alignment had 11 pacing waits (110.864 s) and SEQC alignment had 18 pace waits (347.536 s) plus 1,910 burst rests (2,872.720 s); several downstream stages had actual pause/resume events. A 95 °C stop-and-resume success is **not verified**: two direct SEQC recall-audit attempts were stopped at 95.2/95.4 °C (rc 143, no output), and the highest successful run was 93.0/93.1 °C.

### Determinism and verification

The SEQC count TSV SHA-256 `942520b71a0f80fef85e9b4ac314f4d4af835f1cbea53c5c92e4190cedfef1bd` is reproduced by the C++ and Rust parser variants (C3b, C3c). For the isoform-counting stage (c4e), we removed float32 `index_add_` GPU atomics and `torch.cumsum` (both nondeterministic on this GPU) and used fixed integer counts plus float64 `segment_reduce` with fixed contiguous segments. Four runs were compared: three consecutive runs (`run1`, `run2`, `run3`) and one run with a forced SIGSTOP/SIGCONT pause (`run4_pause`, 6 s inside the existing guard, thresholds unchanged). All four produced **identical** transcript count TSV SHA-256 `a78a78160cb468baaa19123c1becfa0a2d39d1f982ea5165eaf93b4e8ca53772`, identical `isoform_usage` SHA-256 `28336247d1dba7d9f168507c399afad615bb0898c2bc7b7176121522ce4de5f7`, 73,654 detected transcripts, exact gene sums, and equal fingerprints.

### Accuracy evaluation

For SEQC, counts were compared with the public GSE47774 matrix for the same sample (described in the analysis JSON as a public Subread/featureCounts transcript-level matrix mapped to gene symbols via UCSC refFlat) and with GSE56457 RT-PCR (`SEQC_RTPCR_A`; expression proxy = −Ct). Correlations were computed on log2 raw counts and log2 counts per million (CPM) across shared gene symbols, and after restricting to genes with counts ≥10 or ≥50 in both datasets; genes were stratified by the number of RefSeq isoforms in refFlat. For ENCODE, the GPU output was compared against the published STAR BAM for mapping, junction calls (precision, recall, F1 at support thresholds 1, 3, 5, 10, 20), junction class counts, gene counts, and isoform counts; the STAR BAM was extracted read-only, with no STAR execution. For ENCODE gene counts, correlations used shared gene IDs on raw read-level counts with log2(count + 1) (pseudocount +1); thresholded sets required both counts ≥10 or both counts ≥50. For SEQC site-level support, GPU `junctions.tsv` was compared against Bioconductor `seqc` 1.48.0 ILM junction support tables (6 sites × 4 samples, 24 `.rda` files; Subread/Subjunc support) and Supplementary Data 3 (MOESM15) of reference [1]; the coordinate convention was verified by shift scan (`intron_start = Location1 + 1`, `intron_end = Location2`), and `precision proxy` was defined as the fraction of GPU calls present in the reference table (not experimental-truth precision) while recall against site-pooled MAY_A is a single-lane lower bound. For the recall decomposition, boundary 2-mers were verified on hg19 (156,986/156,986 match), depth was modeled from the support-sum ratio f = 0.008049 (~124×), and unmatched MAY_A junctions were split into methodology, depth, and high-support missing buckets.

## Use of generative AI

This content was produced with the assistance of generative AI. 이 콘텐츠는 생성형 AI의 보조로 제작되었습니다.

The author, Jongbong Park, is responsible for the content, validation, and submission. Supplementary note item 2 gives the operational record of the general-purpose AI agent used for parts of the runs and records; that record does not transfer author responsibility.

## Authorship, contributions, and competing interests

- **Corresponding author:** [placeholder — to be completed]
- **CRediT author contributions:** [placeholder — to be completed]
- **Use of generative AI:** See the "Use of generative AI" statement above (unchanged in v4).
- **Competing interests:** [placeholder — AMD/HP support status to be completed]

---

## Results

### SEQC end-to-end run

One full path completed with exit code 0: FASTQ QC → GPU BGZF inflate → alignment (`out.sam`, `junctions.tsv`) → SAM validation and BAM conversion (`out.sorted.bam`, `out.sorted.bam.bai`) → GPU junction 3-class classification → GPU gene-level quantification (`gene_counts.tsv`). Key settings are summarized in Table 1, accuracy metrics in Table 2, temperature/timing in Table 3, and all validation comparisons in Table 4.

### Alignment (SEQC)

Of 8,980,766 reads (4,490,383 pairs), 8,207,853 reads (91.39%) mapped. At pair level, 4,200,556 pairs (93.55%) had at least one mapped mate, and 4,007,297 pairs had both mates mapped. `samtools flagstat` reported 7,069,904 properly paired reads (78.72% of all reads; 86.14% of mapped reads), 8,014,594 reads with both itself and mate mapped, 193,259 singletons (2.15%), and 838,778 reads (651,144 with MAPQ ≥5) with a mate on a different chromosome. There were 1,843,535 spliced reads (CIGAR `N`) and 109,224 reads with two or more junctions. The aligner produced 156,986 unique junctions, and the sum of per-junction support values (`total_support`) was 1,954,431. Alignment wall time was 3,644.133 s; the largest components were seed-candidate processing (1,715.792 s), candidate GPU work (1,074.664 s), SAM writing (135.614 s), and GPU extension (32.903 s). Peak RSS was 8,533 MiB.

### Throughput and GPU utilization

Alignment throughput was **1,232 read pairs/s** on SEQC (4,490,383 pairs / 3,644.133 s) and **1,536 read pairs/s** on ENCODE (12,273,699 pairs / 7,988.446 s). Both rates include pacing and burst rests: SEQC wall time included 1,910 burst rests totaling 2,872.720 s (78.8% of the 3,644.133 s wall time) and 18 pace waits totaling 347.536 s; ENCODE wall time included 3,116 burst rests totaling 4,689.241 s (58.7% of the 7,988.446 s wall time) and 11 pace waits totaling 110.864 s. These are end-to-end alignment-stage rates for this in-house aligner on one laptop, not a head-to-head speed comparison with STAR. Mean GPU-use was **11.20% (max 86%)** on SEQC and **11.03% (max 60%)** on ENCODE (`rocm-smi` sampling, configured 0.25 s, effective row cadence about 0.58 s). The low mean GPU-use shows that the alignment stage was largely CPU/host-bound (candidate generation, I/O, and orchestration); it is not evidence of efficient GPU saturation. The recorded ENCODE alignment time components leave a residual of about 2,742 s that is not itemized in the records.

### Junction classification (SEQC)

Of 156,986 SEQC junction rows, 141,834 (90.35%) matched an annotated GENCODE v19 intron, 8,659 (5.52%) were gene-span-contained unannotated by the gene-span rule, and 6,493 (4.14%) were unannotated (row basis). On a unique-coordinate basis (156,982 unique coordinates; four coordinates occur on both strands), 141,830 coordinates were annotated. The 4-row difference between 141,834 rows and 141,830 coordinates is due to those four duplicated coordinates, all of which are annotated on both strands. Most gene-span-contained unannotated (6,373/8,659; 73.60%) and unannotated (5,262/6,493; 81.04%) junctions had support of 1 read, whereas 47,642 annotated junctions (33.59% of annotated) had support ≥10. Annotated junctions accounted for 1,925,922 of the 1,954,431 total support sum (98.54%); gene-span-contained unannotated and unannotated contributed 14,138 (0.72%) and 14,371 (0.74%), respectively. The classification stage ran in 0.802 s GPU time (wall 4.362 s; guard wall 7.0 s), with 0.0378 GB peak VRAM and peak Tctl 80.8 °C.

### Gene-level quantification (SEQC)

The BAM contained 8,980,766 records: 8,207,853 primary mapped reads (4,091,592 read 1; 4,116,261 read 2), 772,913 unmapped reads, and 0 secondary, supplementary, duplicate, or QC-fail records. Of the 8,207,853 primary mapped reads, 6,716,133 (81.83%) were assigned to exactly one gene, 424,306 (5.17%) overlapped more than one gene and were excluded as ambiguous, and 1,067,414 (13.00%) had no exon overlap. As a fraction of all 8,980,766 reads, 6,716,133 (74.78%) were assigned. Detected genes (count > 0) were 26,291 of 57,820; total assigned count was 6,716,133; median count among detected genes was 47 and maximum gene count was 109,776. Mitochondrial genes (37 genes) received 507,146 assigned reads (7.55% of assigned; 5.65% of total), and ribosomal genes (`RPL`/`RPS`; 929 genes, 431 detected) received 339,889 assigned reads (5.06% of assigned; 3.78% of total).

Strandedness inference gave same-strand fractions of 0.499082 for read 1 (1,671,274 of 3,348,695 assigned read 1 alignments) and 0.492048 for read 2 (1,656,941 of 3,367,438), consistent with an unstranded library; unstranded counting (`s=0` equivalent) was used.

GPU stage 2 ran in 4.429 s (wall 21.427 s; guard-recorded stage wall 24.0 s) with 1.9277 GB peak VRAM and peak Tctl 93.1 °C. The output `gene_counts.tsv` was 1,998,186 B with SHA-256 `942520b71a0f80fef85e9b4ac314f4d4af835f1cbea53c5c92e4190cedfef1bd`. A previous attempt was stopped by the rise-rate guard at a monitor-log peak of 93.5 °C (rc 143, no output).

The BAM stage output `out.sorted.bam` was 650,423,262 B (SHA-256 `47febe4fbabc1d94dc754012acd5758e3e30f8d096fe93b45335d72e4907ce12`) and `out.sorted.bam.bai` was 2,448,840 B (SHA-256 `0a4afdbaa75fdc868b9110162d874ad18a4a9d3190724f2f569701f2b802e56e`). `samtools view -c`, `flagstat`, and `idxstats` matched the SAM counts (8,980,766 total; 8,207,853 mapped; 93 contig rows). BAM records were an exact multiset match to the repaired SAM; 8,980,765 of 8,980,766 records were sort-only identical to the original SAM, and one record had the documented CIGAR repair.

### Concordance with public SEQC references

After mapping to gene symbols, 20,718 symbols were shared between the GPU output and GSE47774. On log2 raw counts, Pearson correlation was 0.949 across all shared symbols (n = 20,718), 0.888 for genes with counts ≥10 in both (n = 13,260), and 0.850 for counts ≥50 in both (n = 10,508); Spearman correlations were 0.944, 0.886, and 0.841, respectively. On log2 CPM, Pearson correlations were 0.943, 0.888, and 0.850 for the same three sets. The comparisons mix count units: the GPU output is read-level (6,716,133 assigned reads), whereas the public GSE47774 matrix is transcript-level (9,723,200 total; 9,246,502 mapped to 23,090 gene symbols; 126,527 ERCC). Against GSE56457 RT-PCR, log2 CPM versus −Ct gave Pearson 0.593 and Spearman 0.796 across 14,966 matched positive genes (Spearman 0.800 for 14,823 genes with Ct ≤35).

Stratification by RefSeq isoform count showed higher agreement for single-isoform genes (n = 4,188 with counts ≥10; log2 CPM Pearson 0.952, Spearman 0.952) than for multi-isoform genes (n = 9,072; Pearson 0.876, Spearman 0.870). Large gene-level residuals included both directions, for example EDARADD (GPU 59 vs public 12,050; log2 CPM difference −6.99; 2 RefSeq isoforms), ATXN3 (116 vs 3,086; −4.12; 31 isoforms), RPL13AP5 (7,662 vs 364; +4.89; 1 isoform), RPS18 (4,439 vs 470; +3.75), and VEGFA (1,791 vs 23,886; −3.20; 20 isoforms). To classify the largest residuals, we inspected refFlat transcript multiplicity, duplicate refFlat accessions, and GENCODE v19 gene-span overlaps (Table 11). None of these observations establishes causality: per-gene counts of ambiguous-excluded reads were not retained, and the public matrix is transcript-level, so summing transcript rows multiplies reads shared by isoforms. For example, EDARADD public 12,050 equals 2 × 6,025 across two refFlat transcripts, and VEGFA public 23,886 is a sum over 18 transcript rows (about 1,327 each). Using the available evidence, residuals fall into four groups: reference/symbol mapping duplication (RPS18 NM_022551 appears on chr6 and alt haplotypes, all under the same symbol), overlapping-gene ambiguous-exclusion candidates, annotation/count-unit differences (multi-isoform public sums), and other/unresolved cases where no per-gene ambiguous count or matched read-level truth was available.

**Table 11. Classification of the largest SEQC GSE47774 residuals (GPU read-level counts vs public transcript-level matrix).**

| Gene | GPU vs public count | Classification | Evidence and reason where classification is not possible |
|---|---:|---|---|
| EDARADD | 59 vs 12,050 | Unresolved; candidates: overlapping-gene ambiguous exclusion and annotation/count-unit difference | Public sum is 2 × 6,025 over two refFlat isoforms; GENCODE gene span overlaps ENO1P1 pseudogene (1,304 bp); no duplicate refFlat accession; per-gene ambiguous-excluded reads not recorded. |
| VEGFA | 1,791 vs 23,886 | Annotation/count-unit difference | Public sum is over 18 refFlat transcript rows (about 1,327 each); only a 188 bp antisense overlap (RP1-261G23.7); no duplicate refFlat accession. |
| ATXN3 | 116 vs 3,086 | Annotation/count-unit difference | Public sum is over 31 refFlat transcript rows (about 100 each); small overlap with RP11-529H20.5 (982 bp); no duplicate refFlat accession. |
| RPL13AP5 | 7,662 vs 364 | Other/unresolved | Pseudogene with no GENCODE gene-span overlap and one refFlat transcript (NR_026712); multi-mapping was not diagnosed; no per-gene ambiguous-read count. |
| RPS18 | 4,439 vs 470 | Reference/symbol mapping duplicate (alt haplotypes); residual direction unresolved | NM_022551 appears six times in refFlat (chr6 plus alt haplotypes), all mapped to RPS18; this does not change the public sum but affects mapping; overlaps VPS52 on the opposite strand (38 bp). |
| CLEC2D | 58 vs 3,252 | Unresolved; candidates: overlapping-gene ambiguous exclusion and annotation/count-unit difference | Public sum is over six refFlat transcript rows; GENCODE overlap with RP11-75L1.2 pseudogene (434 bp); per-gene excluded reads not recorded. |
| NME1-NME2 | 75 vs 2,010 | Overlapping-gene ambiguous-exclusion candidate | Readthrough locus overlaps NME1 and NME2 on the same strand in GENCODE v19; per-gene excluded count not recorded. |
| EIF4A1 | 153 vs 3,915 | Overlapping-gene ambiguous-exclusion candidate | Overlaps SNORA67, SENP3-EIF4A1 and SNORD10; public sum is over two refFlat transcripts; per-gene excluded count not recorded. |
| NBL1 | 93 vs 2,381 | Overlapping-gene ambiguous-exclusion candidate | Overlaps MINOS1-NBL1 readthrough gene (17,502 bp); per-gene excluded count not recorded. |
| CTNND1 | 1,524 vs 26,699 | Overlapping-gene ambiguous-exclusion candidate | Overlaps RP11-691N7.6 and TMX2-CTNND1; public sum is over 22 refFlat transcripts; per-gene excluded count not recorded. |
| STRADA | 65 vs 1,234 | Overlapping-gene ambiguous-exclusion candidate | Overlaps RP11-51F16.8 (39,126 bp); public sum is over 13 refFlat transcripts; per-gene excluded count not recorded. |

The categories are not mutually exclusive. Where the available records cannot separate overlapping-gene exclusion, transcript-level public summation, and mapping differences, the row is marked unresolved and states the missing measurement; no cause is asserted without a per-gene ambiguous-read count or a matched read-level public truth.

### ENCODE ENCSR000AFM rep1: GPU path versus published STAR BAM

**Mapping.** Of 24,547,398 reads, the GPU path mapped 20,623,674 primary reads (84.02%); the published STAR BAM contained 18,162,400 primary mapped reads (73.99%) and 19,514,298 mapped reads (75.35% of 25,899,296 total records) including 1,351,898 secondary records. Both percentages, 84.02% and 73.99%, use the same definition: primary mapped reads divided by 24,547,398 primary reads. The higher GPU mapped count does not demonstrate higher sensitivity; the read-category decomposition is shown below.

**Table 8. ENCODE read-category decomposition (same counting path on both BAMs).**

| Category | GPU | STAR BAM | Difference |
|---|---:|---:|---:|
| Primary mapped | 20,623,674 | 18,162,400 | +2,461,274 |
| Assigned unique gene | 12,044,619 | 12,057,714 | −13,095 |
| Ambiguous multi-gene | 374,358 | 385,685 | −11,327 |
| No exon overlap | 8,336,007 | 5,866,745 | +2,469,262 |
| Primary unmapped | 3,923,724 | 6,384,998 | −2,461,274 |
| Secondary records | 0 | 1,351,898 | −1,351,898 |

**Table 8 footnote:** the stranded recount did not re-derive this decomposition. Only the assigned unique-gene row uses reverse-stranded counts; ambiguous multi-gene and no-exon-overlap rows remain unstranded values, so the row sum no longer equals primary mapped; the unstranded read-category decomposition is retained in the Supplementary note.

The primary-mapped totals are 20,623,674 (GPU) and 18,162,400 (STAR). The extra mapped reads were concentrated in no-exon-overlap reads (+2,469,262), while ambiguous multi-gene reads decreased by 11,327. Under reverse-stranded counting, assigned totals were 12,044,619 vs 12,057,714 (ratio 0.99891), and uniquely assigned reads were 13,095 lower in the GPU BAM. STAR `unknown_chrom_primary_mapped=159,192` is recorded as a separate field; it is not an additional category in the sum check, but its detailed attribution is not recorded. Properly paired reads were 17,915,892 (72.98% of total; 86.87% of mapped) for the GPU path; STAR reported 18,162,400 properly paired primary reads. Both-mates-mapped reads were 20,285,634 for the GPU path versus 18,162,400 for STAR, with 338,040 GPU singletons and 1,418,271 GPU reads whose mate mapped to a different chromosome. The ENCODE alignment ran in 7,988.45 s (2 h 13 min) with peak Tctl 59.0 °C, peak edge 56.0 °C, peak VRAM 6.47 GB, mean GPU use 11.03% (max 60.00%), and zero internal guard pauses or kills (11 pacing waits). Library metadata describe ENCODE ENCSR000AFM as reverse-stranded, and the read-strand check gave read 1 same-strand 0.00585 and read 2 same-strand 0.99303 (STAR 0.00564 / 0.99413), which matches a reverse-stranded library. ENCODE gene and isoform counts use reverse-stranded counting (read 1 antisense / read 2 sense to the gene strand); the counting summary records the strand check as `inferred: stranded_or_other`. For SAM validation, 24,547,398 records were checked and 5 CIGAR query-length mismatches were repaired in the derived `out.repaired.sam`; errors were 0.

**Junctions.** Junction matching used exact `(chrom, 1-based intron_start, intron_end, strand)` agreement with no base-pair tolerance; the support threshold was applied to each call set's own support (GPU calls by GPU support, STAR calls by STAR support). At GPU support ≥1, the GPU path made 118,713 junction calls and STAR 112,473; true positives were 101,717, giving precision 0.8568, recall 0.9044, and F1 0.8800. At support ≥5, calls were 71,727 (GPU) and 74,254 (STAR), with 66,548 true positives, precision 0.9278, recall 0.8962, and F1 0.9117. F1 here is an **agreement metric against the STAR BAM**, not a truth-set F1. Support-weighted precision/recall were 0.9646/0.9799 at ≥1 and 0.9652/0.9623 at ≥5.

**Table 9. ENCODE junction agreement against STAR (exact coordinate + strand match).**

| Threshold | GPU calls | STAR calls | TP | FP (GPU-only) | FN (STAR-only) | Precision | Recall | F1 (agreement) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ≥1 | 118,713 | 112,473 | 101,717 | 16,996 | 10,756 | 0.8568 | 0.9044 | 0.8800 |
| ≥3 | 86,006 | 87,848 | 79,175 | 6,831 | 8,673 | 0.9206 | 0.9013 | 0.9108 |
| ≥5 | 71,727 | 74,254 | 66,548 | 5,179 | 7,706 | 0.9278 | 0.8962 | 0.9117 |
| ≥10 | 51,016 | 53,520 | 47,523 | 3,493 | 5,997 | 0.9315 | 0.8879 | 0.9092 |
| ≥20 | 30,247 | 32,377 | 28,197 | 2,050 | 4,180 | 0.9322 | 0.8709 | 0.9005 |

Coordinate-only comparison (strand ignored) at ≥1 gave TP 101,764, precision 0.8572, recall 0.9061, and F1 0.8810. **Minimum overhang is not recorded:** the published STAR BAM header/logs do not include STAR run arguments, and GPU junction counting has no separate minimum-overhang parameter (only alignment filters such as `aligned_q ≥ max(15, L/2)` and splice-chain constraints); these cannot be equated to STAR minimum overhang. At support ≥1, the GPU three-class split was annotated 101,987 (85.91%), gene-span-contained unannotated 5,809 (4.9%), and unannotated 10,917 (9.2%); STAR was 106,203 / 4,978 / 1,292. For shared junctions, class agreement including strand was 100% and agreement at coordinate level was 99.88%.

**Gene and isoform counts.** ENCODE counts use reverse-stranded counting (read 1 antisense / read 2 sense to the gene strand; library metadata reverse-stranded). Total assigned reads were 12,044,619 for the GPU path and 12,057,714 for STAR, a ratio of 0.99891; detected genes (>0) were 20,893 versus 17,936 across 57,820 shared genes. Gene log2 raw Pearson correlation was 0.9520 across all shared genes (n = 57,820; Spearman 0.9233), 0.9682 at counts ≥10 in both (n = 14,727; Spearman 0.9697), and 0.9740 at counts ≥50 in both (n = 11,233; Spearman 0.9757). Isoform counting covered 196,520 shared transcripts: 62,239 detected (>0) for the GPU path versus 58,723 for STAR; log2 Pearson was 0.9445 across all transcripts (Spearman 0.9081), 0.9597 at counts ≥10 (n = 27,892; Spearman 0.9552), and 0.9621 at counts ≥50 (n = 15,005; Spearman 0.9579). Peak Tctl was 70.2 °C (GPU gene), 77.4 °C (STAR gene), 76.8 °C (GPU isoform), and 77.0 °C (STAR isoform). The unstranded comparison is retained in Supplementary Table S1.

### SEQC site-level junction support and recall decomposition

The SEQC GPU output had 156,986 junction rows (156,982 unique coordinates; four coordinates appeared on both strands). Against the ILM MAY site sample A support table (566,100 junctions; 144,360 matched coordinates), comparison used coordinate keys `(chrom, 1-based intron_start, intron_end)` with exact match after converting `Location1+1` to `intron_start` (strand aggregated); this is a **support-table comparison, not experimental truth**. At support ≥1, 91.96% of GPU called coordinates were present in MAY_A, giving a precision proxy of 0.9196 (F1 0.3993).

**Table 10. SEQC ILM MAY_A coordinate-level support comparison.**

| GPU support threshold | GPU calls | Matched calls | Precision proxy | Recall |
|---|---:|---:|---:|---:|
| ≥1 | 156,982 | 144,360 | 0.9196 | 0.2550 |
| ≥5 | 78,273 | 76,696 | 0.9799 | 0.1355 |
| ≥10 | 47,829 | 46,999 | 0.9826 | 0.0830 |

The GPU support distribution over all 156,982 coordinates was ≥1: 156,982; ≥3: 100,974; ≥5: 78,273; ≥10: 47,829; ≥20: 23,091. Against all six SEQC sites (sample A), 89.56% of GPU calls (140,596 of 156,982) were supported by all six sites; the GPU recovered 47.08% (140,596 of 298,639) of junctions supported by all six sites. Recall against the site-pooled MAY_A table was 25.50% at support ≥1; because the GPU input is MAY site sample A **lane L01 only** (4,490,383 pairs) while the site table pools lanes, this recall is a single-lane lower bound, not a fair comparison with site-level depth.

The recall decomposition attributed the low MAY_A recall mainly to depth. Of 566,100 MAY_A junctions, 421,740 (74.50%) were unmatched; of those, 412,331 (97.77% of unmatched; 72.84% of the reference) had site support S < 125, a range where the single lane has an expected support below one junction read. The depth ratio was `f = gpu_total_support / mayA_total_support = 1,954,431 / 242,808,044 = 0.0080492844`; the effective support threshold was `ceil(1/f) = 125`. Random-lane expectation used the thinning model `1 − exp(−f·S)`, averaged over the MAY_A support distribution. At MAY_A S ≥ 125 (125,193 junctions), the GPU recovered 116,083, giving depth-matched recall 116,083 / 125,193 = **92.7232%** against a random-lane expectation of **94.7012%** (observed/expected 0.9791). **No confidence interval, bootstrap, or statistical test for this difference is recorded**; the 92.72% value is about 1.98 percentage points below the expectation and should not be described as a statistically tested difference. The methodology share was about 0.1% of the reference: 0 reference junctions had a non-canonical motif, 299 were non-genomic/ERCC (0.05%), 20 had a ±1–2 bp boundary shift, and 257 more were explained by ±3–10 bp shifts. On the GPU side, the GT-AG-only convention of the SEQC table excluded 1,634 GPU calls (1.04% of calls) that are non-GT-AG (GC-AG, AT-AC, other); filtering to GT-AG raised the precision proxy from 0.9196 to 0.9293 (+0.97 percentage points). High-support missing junctions numbered 9,090 (1.61% of MAY_A; 7.27% of the 125,193 depth-detectable reference set), with a random-lane expected excess of about 2,476; 8,483 of the 9,090 are present in all 24 site × sample tables and 9,084 in at least 12 tables. The root cause of these high-support misses (for example anchor length or repeats) was not diagnosed in this work.

### CPU hot-path performance

In the quantification helper benchmark, the Rust BAM parser (`bam_parse_rs`) preserved the count TSV SHA-256 (`942520b7…f1bd`; 57,820 rows) with a stage wall time of 3.509 s, GPU 2.091 s, parse 147.8 ms, and peak Tctl 52.0 °C (C3c), compared with the C++ helper (`bam_parse_c3b`) at 3.584 s wall, 2.122 s GPU, 189.3 ms parse, and peak 53.4 °C (C3b). A warm parser benchmark measured 246.937 ms (C++) versus 189.515 ms (Rust), with identical parsed-array SHA-256 (`2e0f5063…f52`). The original guarded C3 run had reported 4.429 s GPU and 21.427 s wall at peak 93.1 °C; the C3b/C3c reruns had different thermal conditions and guard handling, so the wall-time difference is not attributed solely to the parser.

For the aligner loader, C++ total loading was 666.1–704.5 ms across two runs, with exon loading 421.1–426.6 ms and pinning 83.8–97.0 ms. After the Rust FFI loader, total loading was 201.6, 352.2, and 414.1 ms across three runs; exon loading was 78.5–87.3 ms and pinning 82.4–120.6 ms. All seven cache fingerprints were unchanged before and after the port. On a synthetic 100,000-pair human input, the Rust-build aligner produced the same SAM SHA-256 (`27813720c6cbc8149457fa1b79e91b5496daad4b02d0238bade3eab2fefdaabf`) and junction SHA-256 (`d9443e06931c0133b99f89ab72b5179f3efabb7d55605a94c63287090ef64e67`) as the reference, with 199,980 mapped reads (99.99%) in 22.419 s at peak 52.9 °C; after the loader change it ran in 21.88 s at peak 51.5 °C with identical SAM and junction hashes.

### Thermal behaviour and stage timing (SEQC and ENCODE)

The final SEQC alignment ran for 3,644.133 s with `thermal_pause_count=0`, peak Tctl 84.4 °C in the hardware summary (84.5 °C in the corresponding run record), peak GPU edge 54.0 °C, peak GPU use 86%, mean GPU use 11.20%, peak GPU power 57.7 W, and peak VRAM 5.18 GB. Pacing logged 18 waits totaling 347.536 s and 1,910 burst rests totaling 2,872.720 s. All 6,946 hardware samples were flagged `ok`.

Other SEQC stages had higher transient Tctl: SAM validation reached 92.4 °C with 18 pauses (guard pause at 80 °C / resume 75 °C / abort 92 °C); BAM sort ran in 80.17 s with peak 86.1 °C and 2 pauses; BAM equivalence verification reached 89.2 °C with 13 pauses; BAM SHA-256 reached 78.6 °C with 0 pauses. Gene quantification stage 2 reached 93.1 °C with 5 pause/resume events and 0 critical kills (the first attempt reached 93.5 °C and was aborted by the rise-rate guard), while BAM GPU inflate reached 59.5 °C with 0 pauses. Junction classification peaked at 80.8 °C with 0 pauses.

The ENCODE alignment stayed at 59.0 °C peak Tctl with mean GPU use 11.03% and no pauses or kills over 7,988.45 s; it included 3,116 burst rests totaling 4,689.241 s (58.7% of wall time) and 11 pace waits totaling 110.864 s. The SEQC recall audit (a CPU-side comparison with no GPU stage) peaked at 93.0 °C under the 1.2 s on / 3.0 s off duty cycle; two earlier direct runs without duty cycle were stopped at 95.2 °C and 95.4 °C by the 95 °C guard, with no output. Stage timings and guard settings are listed in Table 3.

### Issues found and fixed during execution

Several defects appeared during the runs and were fixed with recorded evidence.

1. **CIGAR/query-length mismatch.** The SEQC SAM had one record (`SRR897408.3450177`) and the ENCODE SAM had five records whose CIGAR query length was one base shorter than SEQ; the repair added one leading soft-clip base in a derived `out.repaired.sam`, preserving the original SAM.
2. **int32 BAM offset overflow.** The plain BAMs exceeded 2 GiB (ENCODE plain BAM 5,864,835,033 B), so 32-bit record offsets failed. The scanner and offsets reader were patched to int64 and re-tested (24,547,398 records; offsets 8 × n_records).
3. **GPU quantification atomics nondeterminism.** Float32 `index_add_` and `torch.cumsum` changed results between calls on this ROCm GPU. The isoform path was changed to fixed integer counts and float64 `segment_reduce`; four runs (including a pause/resume run) then gave identical TSV and usage hashes.
4. **Thermal guard stops.** Two direct runs of the SEQC recall audit (CPU, 2 cores) hit 95.2 °C and 95.4 °C and were stopped by the 95 °C hard stop; the final run used a duty cycle and peaked at 93.0 °C. The first SEQC quantification attempt hit the rise-rate abort at 93.5 °C and was retried with `rise_abort_c=0` while keeping the 85/80/95 thresholds.
5. **Stale hash metadata.** The ENCODE gene-count and isoform summary JSONs carried a BAM SHA-256 from the SEQC BAM and a malformed BAI hash; they were corrected to the actual ENCODE BAM/BAI SHA-256 values (`5e7a73f0…ab906c`, `5876be8e…f109c2`, STAR BAM `903bf8da…52de1`). Counts and comparison results were unchanged; no pipeline rerun was needed.



**Table 4. Summary of all validations.**

| Metric | Our GPU pipeline | Reference / comparison | What the number means | What it says about our method |
| --- | --- | --- | --- | --- |
| ENCODE mapped reads | 20,623,674 / 24,547,398 (84.02%) primary mapped | STAR BAM 18,162,400 (73.99% primary); flagstat mapped 19,514,298 (75.35%) | Share of reads aligned to the reference. | The GPU aligner reported a higher primary mapped count than the published STAR BAM. This does not demonstrate higher sensitivity: +2,469,262 of the extra mapped reads had no exon overlap, and under reverse-stranded counting assigned unique-gene reads were 13,095 lower in the GPU BAM (Table 8). No truth-set or spike-in sensitivity estimate was recorded. |
| ENCODE properly paired reads | 17,915,892 (72.98% of total; 86.87% of mapped) | STAR 18,162,400 properly paired primary reads | Reads whose mate maps in a proper pair. | Pairing is reasonable; STAR flagstat counts all primary mapped reads as properly paired, so definitions differ. |
| ENCODE junction F1 (support ≥1) | P 0.8568 / R 0.9044 / F1 0.8800 (GPU 118,713; STAR 112,473; TP 101,717) | STAR junction calls | Agreement of splice junction calls at ≥1 supporting read. | High recall and moderate precision at low support: the method finds most STAR junctions and adds low-support calls. |
| ENCODE junction F1 (support ≥5) | P 0.9278 / R 0.8962 / F1 0.9117 (GPU 71,727; STAR 74,254; TP 66,548) | STAR junction calls | Agreement of splice junction calls at ≥5 supporting reads. | F1 around 0.91 means the method reproduces known splice junctions well against STAR; a modest support cutoff removes many low-support false positives. |
| ENCODE junction 3-class (support ≥1) | Annotated 101,987 (85.91%); gene-span-contained unannotated 5,809 (4.9%); unannotated 10,917 (9.2%) | STAR classes 106,203 / 4,978 / 1,292 | Split of calls into annotated, gene-span-contained but unannotated, and neither. | Most calls are annotated. The larger unannotated share than STAR marks novel or low-support calls that need orthogonal validation. |
| ENCODE gene correlation | Pearson 0.9520 all (n=57,820); 0.9682 ≥10 (n=14,727); 0.9740 ≥50 (n=11,233); Spearman 0.9233 / 0.9697 / 0.9757 | own counting applied to STAR BAM | Agreement of gene-level log2 counts with STAR. | At sufficient expression (≥50) quantification matches STAR very closely; the lower all-gene value reflects low-count noise. |
| ENCODE isoform correlation | Pearson 0.9445 all (n=196,520); 0.9597 ≥10 (n=27,892); 0.9621 ≥50 (n=15,005); Spearman 0.9081 / 0.9552 / 0.9579 | own counting applied to STAR BAM | Agreement of transcript-level log2 counts. | Isoform agreement is also high, supporting the GPU sparse-EM counting path, with more room for divergence than genes. |
| ENCODE total assigned reads | 12,044,619 | STAR 12,057,714 (ratio 0.99891) | Total reads assigned by the same counting path on both BAMs. | Nearly equal total assignment shows comparable usable read mass; it does not show per-gene identity by itself. |
| SEQC MAY_A site support | 144,360 / 156,982 coordinates present (91.96%); precision proxy 0.9196 | ILM MAY site sample A support table (566,100 junctions) | Share of GPU junction coordinates present in the SEQC MAY_A site table. | Coordinate-level support is high in the matched site/sample. The precision proxy is not experimental-truth precision. |
| SEQC 6-site common recovery | 140,596 / 156,982 GPU calls supported by all six sites (89.56%); recovery 140,596 / 298,639 (47.08%) | Six SEQC ILM sites, sample A | Share of GPU calls seen by all sites, and share of all-site junctions recovered. | Most GPU calls are supported by all six sites; common-junction recovery is limited by single-lane depth. |
| SEQC depth-matched recall | 92.72% (116,083 / 125,193) at MAY_A S ≥ 125, t=1 | Random-lane expectation 94.70% | Recall after restricting to junctions the single lane could expect to detect. | Matching depth reduces the gap to about 2 percentage points; the remaining share reflects single-lane depth and other input limits. |
| SEQC high-support missing junctions | 9,090 unmatched (1.61% of MAY_A; 7.27% of depth-detectable); excess vs random-lane model ~2,476 | MAY_A reference | High-support junctions not called even where L01 depth implies detection. | A small but real miss set remains; the root cause (anchor, repeats, coverage) is not diagnosed. |
| SEQC unmatched decomposition | 421,740 / 566,100 unmatched (74.50%); 412,331 (97.77% of unmatched; 72.84% of reference) at S < 125 | MAY_A reference | Where non-matched MAY_A junctions fall by site support. | Almost all apparent recall loss sits in junctions below single-lane detection depth; the methodology share is about 0.1%. |
| ENCODE alignment runtime and heat | Wall 7,988.45 s (2 h 13 min); peak Tctl 59.0 °C; mean GPU use 11.03%; pauses/kills 0 | Guard warn 85 °C / abort 95 °C (Table 3) | Runtime and thermal load of the full ENCODE alignment. | The alignment stayed far below the thermal ceiling, so long GPU runs are possible with guard pacing. `pauses/kills 0` refers to the internal thermal counter; 11 pacing waits and 3,116 burst rests (4,689.241 s) occurred. Mean GPU use of 11.03% indicates the stage was largely CPU/host-bound. |
| Rust parser C3c performance | Wall 3.509 s; GPU 2.091 s; parse 147.8 ms; peak 52.0 °C; count TSV SHA matches C3 | C++ C3b: wall 3.584 s; parse 189.3 ms; peak 53.4 °C | Quantification stage with the Rust BAM parser versus the C++ helper. | The Rust parser kept the output identical while slightly reducing parse time, wall time, and peak temperature; thermal conditions differed between runs. |
| Determinism | Isoform c4e: 4 runs (3 consecutive + pause/resume) identical TSV SHA-256 `a78a7816…3772` and usage SHA-256 `28336247…e5f7`; 73,654 detected; C3b/C3c count TSV match | Repeated runs of the same input | Whether repeated runs give byte-identical outputs. | Outputs are deterministic on this GPU/ROCm/PyTorch stack after removing float atomics; timing fields still vary. |

ENCODE gene, isoform, and assigned-read rows in Table 4 use reverse-stranded counting (read 1 antisense / read 2 sense to the gene strand); unstranded values are retained in Supplementary Table S1 for comparison.

---

## Discussion

This work shows that a single laptop with an integrated Radeon 8060S GPU can execute a paired-end human short-read RNA-seq path from FASTQ to gene counts without calling an external aligner. On SEQC SRR897408 the run mapped 91.39% of 8,980,766 reads and assigned 74.78% of all reads to genes, and the resulting gene-level counts correlated with two independent SEQC reference resources (public GSE47774 matrix and GSE56457 RT-PCR). On ENCODE ENCSR000AFM rep1 the GPU path reported 84.02% vs 73.99% primary mapped reads; the additional mapped reads were mostly without exon overlap (+2,469,262), so this difference is not evidence of higher sensitivity. The path reached junction agreement F1 0.8800 at support ≥1 and 0.9117 at support ≥5 against STAR, and under reverse-stranded counting agreed closely on total assigned reads (12,044,619 vs 12,057,714; ratio 0.99891), gene log2 Pearson 0.9520, and isoform log2 Pearson 0.9445. The GPU path detected 20,893 genes versus 17,936 for STAR, 2,957 more; most of these additional genes are low-count genes, and this difference is not evidence of higher sensitivity. These numbers support feasibility and local concordance for gene- and isoform-level profiling on one laptop; they do not establish equivalence, interchangeability, or superiority over STAR or other standard tools.

For on-premise benchtop short-read analysis, the relevant result is not a speed ranking against STAR but that the FASTQ-to-gene/isoform-count path ran on one laptop from local files without an external aligner call, in a configuration relevant to data-export-restricted environments and resource-limited laboratories. Existing portable analyses have mostly focused on amplicon workflows and small devices or smartphone-class hardware [11,12]; moving real-time base calling to edge accelerators is a related precedent [13]. The ENCODE alignment completed in 7,988.45 s (2 h 13 min) at peak Tctl 59.0 °C and 6.47 GB peak VRAM; the final SEQC alignment peaked at 84.4/84.5 °C, while later SEQC CPU-assisted stages reached 92.4–93.1 °C (recall audit 93.0 °C), so the thermal envelope holds for alignment but is not uniform across the whole path. Portable here means single-laptop configuration; mains or USB-C PD power assumed, battery runtime not measured; network isolation not measured. Validation scope is also limited: one laptop, two datasets, no SEQC STAR truth comparison, no CI for the depth-matched recall difference, and no truth-set sensitivity estimate. The results support local on-laptop analysis for benchtop short-read data, not a claim of field readiness, battery operation, or equivalence to standard pipelines.

Three contributions stand out. First, the method: our mapper uses the full read, including adapters and linkers, from the seed/candidate stage and trims unaligned ends afterwards as soft clips, searches candidate exon/junction combinations in a Go/Weiqi manner with GPU DP, and classifies junctions into annotated, gene-span-contained unannotated, and unannotated classes (Figure 1) [Figure 1]. Second, the system: GPU kernels for compression checks, seeding, extension, junction classification, and gene/isoform counting ran on the laptop iGPU, while CPU was retained for file I/O, BAM parsing/text handling, BAM sort/index, and orchestration. Third, the engineering: after GPU offload, the remaining deterministic bottlenecks were cut by moving the CPU-side hot paths (BAM parsing, genome/index loading, and SAM line handling) from Python to small C++/Rust code, with Python kept as a thin orchestration layer.

Several design choices enabled completion. First, the heavy data-parallel steps (minimizer seeding, candidate evaluation, GASAL2-HIP extension, junction matching, exon-overlap counting, BGZF inflate, and SHA-256) ran on the GPU. Second, large genome and index files were `mmap`-mapped and transferred with pinned asynchronous copies rather than CPU byte loops; the SEQC alignment reported `load_genome` 0.000 s and `load_index` 0.065 s. Third, thermal control was treated as part of the pipeline: the final SEQC alignment stayed at 84.4 °C peak with zero 85 °C pauses by holding at 66 °C, resuming at 62 °C, and resting for 1.5 s after 0.2 s bursts; the ENCODE alignment, which ran with the guard and short bursts, peaked at 59.0 °C with zero internal thermal pauses, 11 pacing waits, and 3,116 burst rests (4,689.241 s). Fourth, the full-read seed/candidate design uses end information during candidate search; whether this changes behaviour on adapter-rich data was not tested and is not claimed. Fifth, the Go/Weiqi candidate combination search followed by GPU DP gives a structured way to choose among exon/junction pairs before final alignment.

The accuracy comparisons must be read with method differences in mind. The SEQC GSE47774 comparison mixes count units: the GPU path counts reads (each mate separately), whereas the public matrix sums transcript-level counts; a fragment-level comparison was not computed. The direct STAR comparison on ENCODE avoids that unit mismatch because the same GPU gene-counting code, with reverse-stranded counting, was applied to both BAMs. Higher concordance for single-isoform genes than for multi-isoform genes (SEQC Pearson 0.952 vs 0.876 at counts ≥10) is consistent with an annotation/assignment-level difference, but we did not test this mechanism; Table 11 classifies the largest residuals without asserting causes where per-gene evidence is missing. The SEQC site-support comparison shows that the apparent 25.50% recall is dominated by single-lane depth: 97.77% of unmatched MAY_A junctions lie below the expected detection depth, and depth-matched recall is 92.72%, close to the 94.70% random-lane expectation. What remains is a high-support missing set of 9,090 junctions (1.61% of MAY_A), with about 2,476 more than the random-lane model predicts, and no root-cause diagnosis yet. A completed STAR comparison on the same SEQC input is still needed for junction truth scoring. In the SEQC validation run of 2026-12-22 to 2026-12-23, the STAR attempt failed before genome loading (exit 105, missing `genomeParameters.txt` (STAR index directory)).

Four further caveats limit interpretation. First, adapter handling is a design feature, not a validated mechanism in these data: STAR's default is local alignment with soft-clipping and adapter clipping is optional, so the earlier read-order contrast is not correct; our actual difference is full-read use from the seed stage. The ENCODE dataset is a total RNA library with RNA size >200 nt in the protocol metadata, and adapter content was not independently measured; no pre-trimming comparison or adapter spike-in was run, so adapter handling cannot be assigned as the cause of the mapped-read differences. Second, mate-on-different-chromosome records were 838,778 on SEQC (9.34% of all reads; 10.22% of mapped reads) and 1,418,271 on ENCODE (5.78% of all reads; 6.88% of primary mapped reads). These pairs can arise from chimeric or translocation-like fragments, repeat or low-quality mates, or pairing/rescue limits; they were not classified per read and are not evidence of biological translocation or of successful paired rescue. The difference in properly paired definitions between the GPU BAM and STAR flagstat also limits direct pairing comparisons. Third, the GPU BAM has 0 secondary alignments versus 1,351,898 secondary records in the published STAR BAM. The same counting path uses primary mapped reads only, so STAR secondary records do not enter STAR counts either; however, forcing one primary placement for multi-mapping reads can change unique-gene assignment, ambiguous exclusion, and junction support relative to STAR, and this effect was not quantified. Fourth, gene-span-contained unannotated calls are annotation-only candidates, and ENCODE unannotated calls were 10,917 vs STAR 1,292 (8.4-fold higher). This excess is a weakness: these calls are not evidence of novel isoforms, require orthogonal validation, and are likely enriched for low-support or alignment-artefact calls.

Thermal results also show where the current design is weakest. The SEQC alignment and junction classification stayed below the 85 °C target, but later CPU-assisted stages exceeded it: SAM validation (92.4 °C), BAM equivalence (89.2 °C), and quantification (93.1 °C). The quantification stage needed a retry after the first attempt was aborted at 93.5 °C. The SEQC recall audit also reached 93.0 °C even with a duty cycle; two earlier runs were stopped at 95.2–95.4 °C. The pipeline is therefore not yet uniformly below 85 °C on this laptop. Also, the implementation is GPU-first rather than strictly GPU-only: `samtools` in Docker performed sorting and indexing on 4 CPU cores, and BAM parsing and FASTQ/SAM text handling remained on CPU. A GPU BAM sort/index path and batched thermal pacing of the remaining CPU/IO stages are needed before claiming a fully GPU-only implementation.

This case is not an argument that the GPU solves everything. The highest temperatures came from stages that still ran on the CPU, and the Python CPU path itself was a performance and heat bottleneck. After moving the main work to the GPU, we named the bottlenecks that remained and cut them with small system-language code: BAM parsing, genome/index loading, and SAM line handling moved to C++/Rust, and Python was left as a thin layer for orchestration and records. The lesson is to measure the whole path and fix the limit that remains, instead of assuming that GPU offload removes every limit.

### Next steps

Remaining validation items include resume after SIGKILL or thermal stop, which was not tested, and a completed STAR comparison on the same SEQC input. After that validation, the preprint will be posted to bioRxiv with only redistributable outputs (raw FASTQ and BAM files excluded). Further work will focus on the validation gaps identified here (adapter handling, multi-mapping, pairing, and independent truth sets), not on additional platform roadmaps.

---

## Limitations

1. **Few samples, no replicates.** Only SEQC SRR897408 and ENCODE ENCSR000AFM rep1 were processed. For these main SEQC and ENCODE alignment/counting results, no differential expression, residual analysis, or biological replicate comparison was run; no confidence intervals or hypothesis tests are reported. Separately, an exploratory multi-sample DEG reproducibility check on public counts is described in the Supplementary note; it is not an end-to-end DEG run on our GPU alignment/quantification counts.
2. **SEQC STAR comparison missing (SEQC run, 2026-12-22 to 2026-12-23).** In the SEQC validation run of 2026-12-22 to 2026-12-23, a SEQC STAR run failed before genome loading (missing `genomeParameters.txt` (STAR index directory), exit 105). SEQC junction precision/recall against STAR and SEQC alignment accuracy against STAR are not computed; the ENCODE comparison uses the existing published STAR BAM `ENCFF796MMH.bam` read-only (STAR was not newly run for ENCODE in that period).
3. **SEQC site recall is a single-lane lower bound.** The SEQC GPU input is MAY site sample A lane L01 only (4,490,383 pairs), while the Bioconductor site table pools the site. MAY site other-lane GPU results are not available; 6-site common recovery (47.08%) and MAY_A recall (25.50%) therefore cannot separate lane depth from method without the depth model used here.
4. **Different count units in the GSE47774 comparison.** SEQC GPU counts are read-level; the public GSE47774 matrix is transcript-level. A fragment-level comparison has not been made. Properly paired fragments in `flagstat` were 7,069,904/2 = 3,534,952, so fragment-level assigned counts are expected to be lower than read-level counts, but this was not measured directly.
5. **Annotation-only junction classes.** Gene-span-contained unannotated calls use same-strand gene-span containment, not transcript or promoter logic. The SEQC classification used no external junction catalogue; support values come from the aligner's `junctions.tsv` and were not re-evaluated from motifs or read evidence there.
6. **CPU stages remain.** SAM→BAM sorting/indexing used `samtools` on 4 CPU cores; BAM binary parsing, SAM writing, FASTQ recoding (deflate codec), and orchestration ran on CPU. Genome/index loading was changed to mmap + pinned async copy, but these other CPU steps are not eliminated.
7. **Thermal ceiling not uniform.** The final SEQC alignment and junction classification stayed ≤85 °C, but SAM validation, BAM equivalence, and quantification exceeded 85 °C (max 93.1–93.5 °C), and the SEQC recall audit reached 93.0 °C with duty cycling. The quantification retry disabled the rise-rate abort while keeping 85/80/95 thresholds.
8. **One-record SEQC SAM repair and five-record ENCODE repair.** SEQC `out.sam` contained one CIGAR/query-length mismatch (`SRR897408.3450177`, `5S2D95M` vs SEQ length 101); ENCODE had five such records. BAMs were built from derived repaired SAMs; original SAMs were preserved.
9. **Unresolved high-support missing junctions.** In the SEQC MAY_A audit, 9,090 high-support (S ≥ 125) junctions were unmatched (1.61% of MAY_A; excess over the random-lane model about 2,476). The cause (anchor length, repeats, coverage bias) was not diagnosed.
10. **Determinism scope.** Four-run identical hashes were verified for the SEQC isoform-counting stage c4e (including a forced pause/resume run) on this ROCm GPU and PyTorch 2.15.0. Other stages were checked by single-run hashes or C3b/C3c output-hash equality; a full four-run check of every stage was not run.
11. **Public matrix mapping and hardware sensor semantics.** GSE47774 was mapped to gene symbols through UCSC refFlat, and `public_gene_symbols` = 23,090; comparisons cover shared symbols only (20,718). Tctl is a control temperature, not a direct die measurement; only one machine was tested.
12. **Statistical and correlation gaps.** No confidence interval, bootstrap, or statistical test is recorded for the depth-matched recall difference (92.7232% vs 94.7012% random-lane expectation; observed/expected 0.9791). Slope, intercept, CCC, per-count-bin median log2 ratio, and a directly recorded within-2× fraction are not recorded. The reason for the SEQC correlation decrease from 0.949 to 0.888 to 0.850 at stricter count filters was not tested; count-unit mismatch and multi-isoform aggregation are documented candidates only.
13. **Junction agreement limits.** ENCODE junction F1 is agreement against the published STAR BAM, not a truth-set F1. Exact coordinate+strand matching with no ±bp tolerance was used; STAR run arguments and minimum overhang are not recorded, and GPU junction counting has no separate minimum-overhang parameter. A completed STAR comparison on the same SEQC input is still missing (prior attempt exit 105).
14. **Thermal and power-record limits.** Recorded ENCODE pre/post power-profile files all read `balanced`; actual in-run power-saver use, ambient temperature, and throttle counters are not recorded. `thermal_pause_count=0` means the internal pause threshold was not reached; pacing waits/rests and downstream pauses still occurred. A successful 95 °C stop-and-resume was not tested; successful runs peaked at 93.0–93.1 °C.
15. **Method-record gaps.** Soft-clip base fraction and length distribution, a pre-trimming versus post-mapping comparison, and the exact compiled GASAL2 kernel symbol are not recorded. GASAL2 license is Apache-2.0 (official repository and paper Availability statement; see `NOTICE-GASAL2.md`); the prebuilt gfx1150 library's exact version/commit is not recorded (`commit not recorded`). The Go/Weiqi description is a high-level conceptual description; the Appendix pseudocode is reconstructed from the code and configuration, not a formal published search specification.
16. **Isoform fallback definition.** Isoform fallback within a gene allocates reads with no transcript candidate in proportion to compatible transcript counts, or GENCODE transcript length when a gene has no compatible read; integer counts use largest-remainder rounding preserving gene sums. The recorded unstranded fallback fractions are retained in the Supplementary note comparison; reverse-stranded fallback fractions were not recomputed. The exploratory DEG reproducibility baseline and harness are described in the Supplementary note; the baseline is our own prior implementation, not an independent edgeR control, and actual SIGKILL/95 °C resume was not tested.
17. **Alignment time breakdown residual.** Recorded ENCODE alignment components leave a residual of about 2,742 s that is not itemized in the records.
18. **Adapter, pairing, and multi-mapping limits.** Adapter handling was not validated on these data (ENCODE total RNA, RNA size >200 nt; no pre-trimming or spike-in comparison). Mate-on-different-chromosome pairs (SEQC 838,778; ENCODE 1,418,271) were not classified per read, and forcing a single primary placement for multi-mappers (GPU 0 secondary records vs STAR 1,351,898) was not tested for its effect on counts or junctions.

---

## Data and code availability

- **Read data:** NCBI SRA accession SRR897408 (SEQC/MAQC-III UHRR sample A replicate 1); ENCODE ENCSR000AFM replicate 1 (`ENCFF001SBH.fastq.gz`, `ENCFF001SBI.fastq.gz`); published STAR alignment `ENCFF796MMH.bam`. SEQC public comparison data: GEO GSE47774 (count matrix) and GSE56457 (RT-PCR); Bioconductor `seqc` 1.48.0 junction support tables and Nature Biotechnology 2014 Supplementary Data 3 (MOESM15).
- **Reference:** hg19 genome and GENCODE v19 (Ensembl 74) annotation, as described in the Methods.
- **Code:** The public code repository is `https://github.com/jjoljjol/aiorsi-gpu-rnaseq` (first public commit `b7dea13`). It contains selected scripts, summaries, and evidence copies, not the full pipeline implementation. Project-internal evidence identifiers are not used in the main text and are available on request.
- **Run artefacts:** Public evidence copies are under `evidence/encode-seqc/`, `evidence/deg-repro/`, `evidence/v4-stranded-recount/`, `evidence/v4-residuals/`, and root `SHA256SUMS.txt`. Figure 1 source files and future figure source-data CSVs are under `preprint/figures/`. GASAL2 attribution is in `NOTICE-GASAL2.md`.
- **This preprint:** `preprint/gpu-rnaseq-preprint-v4.md`; figure `preprint/figures/mapping-methods-v4.png`; source-data CSVs and README under `preprint/figures/source-data/`; references `preprint/references.md`; external-review answers `review/external-review-answers-20261223.md`. Public repository: `https://github.com/jjoljjol/aiorsi-gpu-rnaseq` (first public commit `b7dea13`), not peer-reviewed.

---

## Tables

### Table 1. Run configuration (SEQC SRR897408 and ENCODE ENCSR000AFM rep1).

| Item | Value / setting |
| --- | --- |
| SEQC sample | SEQC/MAQC-III UHRR sample A rep1, SRR897408 (`SEQC_ILM_MAY_A_1_L01_ATCACG_BD0E99ACXX`) |
| SEQC layout / size | Paired-end 2×101 bp; 4,490,383 pairs; 8,980,766 reads |
| ENCODE sample | ENCODE ENCSR000AFM rep1 (ENCBS081RNA, ENCDO068AAA); 2×101 bp; 24,547,398 reads; reverse-stranded (library metadata) |
| Reference | hg19 (GRCh37), 93 contigs; GENCODE v19 (Ensembl 74), GTF SHA-256 `946d6e09…4985d` |
| Index | k=15, w=10; 612,850,803 entries; pinned from mmap in 0.065 s |
| Annotation caches | 344,651 introns; 562,680 exons; 514,957 exon adjacencies; 57,820 genes; 324,422 merged exon intervals |
| Hardware | HP ZBook Ultra G1a 14"; AMD Ryzen AI Max+ PRO 395; Radeon 8060S (gfx1150); 85.899 GB reported total VRAM |
| Software | ROCm 10.2.0; HIP 7.17.0; PyTorch 2.15.0; `HSA_OVERRIDE_GFX_VERSION=11.5.0`; `samtools` 1.20 / `htslib` 1.24 (Docker `drylab-rnaseq:20261204`) |
| FASTQ handling | One-time gzip→BGZF recode; GPU inflate/CRC/SHA-256 at runtime; SEQC QC: 8,980,766 reads, 907,057,366 bases, Q30 0.828661, GC 0.490722 |
| Aligner | `hybrid_align_mmap_gpugzip`: GPU minimizer seed, GASAL2-HIP extension, adapter-included read mapped then soft-clipped, Go/Weiqi candidate combinations + GPU DP, 2 passes; `go_capture=1`; `batch=512`, `chunk=512`; `resume_reads=5000000` |
| Alignment pacing | `align_max_c=85.0`; hold 66.0 °C / resume 62.0 °C; observe 5 s; burst 0.2 s / rest 1.5 s; outer warn 90 °C / abort 95 °C; `rise_abort_c=0` |
| BAM conversion | Docker `samtools` 1.20, 4/32 cores, `sort -@ 3 -m 2G`; SEQC 1-byte CIGAR repair and ENCODE 5-record CIGAR repair in derived `out.repaired.sam` |
| BAM offset patch | `bam_scan_boundaries.cpp` int32→int64 offsets; offsets reader auto-detects 8×n_records; test 24,547,398 records, 196,379,184 B offsets |
| Junction classes | Annotated (exact GENCODE v19 intron match); gene-span-contained unannotated (same-strand gene-span containment); unannotated (neither) |
| Quantification | Read-level; SEQC unstranded (`s=0` equivalent); ENCODE reverse-stranded (read 1 antisense / read 2 sense to gene strand); ENCODE library metadata reverse-stranded, summary `inferred: stranded_or_other`; unique-gene assignment; secondary/supplementary/duplicate excluded; MAPQ unfiltered; exon model = merged GENCODE v19 intervals; ENCODE isoform EM over 196,520 transcripts |
| Guards (BAM stages) | Pause 80 °C / resume ≤75 °C / abort 92 °C |
| Guards (junction, quant, ENCODE) | Warn/pause 85 °C / resume ≤80 °C / kill 95 °C / start ≤65 °C; SEQC quant attempt 1 rise-abort 15 °C per 10 s (min 78 °C) |
| Guards (CPU audit) | 90 °C allowed / 95 °C hard stop; duty cycle 1.2 s on / 3.0 s off + 4 s cooldown between phases; 2 CPU cores |

### Table 2. Accuracy metrics against public, ENCODE STAR, and SEQC references.

| Metric | Value |
| --- | ---: |
| SEQC mapped reads / total | 8,207,853 / 8,980,766 (91.39%) |
| SEQC pairs with ≥1 mapped mate | 4,200,556 / 4,490,383 (93.55%) |
| SEQC pairs with both mates mapped | 4,007,297 |
| SEQC properly paired reads | 7,069,904 (78.72% of all reads; 86.14% of mapped) |
| SEQC both mates mapped (reads) | 8,014,594 |
| SEQC singletons | 193,259 (2.15%) |
| SEQC mate on different chromosome | 838,778 (651,144 with MAPQ ≥5) |
| SEQC spliced reads (CIGAR `N`) | 1,843,535 |
| SEQC reads with ≥2 junctions | 109,224 |
| SEQC unique junctions | 156,986 |
| SEQC annotated junctions | 141,834 (90.35%; support 1,925,922) |
| SEQC gene-span-contained unannotated junctions | 8,659 (5.52%; support 14,138) |
| SEQC unannotated junctions | 6,493 (4.14%; support 14,371) |
| SEQC total junction support | 1,954,431 |
| SEQC assigned reads | 6,716,133 (74.78% of total; 81.83% of mapped) |
| SEQC ambiguous multi-gene reads | 424,306 |
| SEQC no exon overlap | 1,067,414 |
| SEQC detected genes | 26,291 / 57,820 |
| SEQC mitochondrial assigned reads | 507,146 (7.55% of assigned) |
| SEQC ribosomal assigned reads | 339,889 (5.06% of assigned) |
| SEQC strandedness (same-strand fraction) | Read 1: 0.499082; Read 2: 0.492048 → unstranded |
| SEQC GSE47774, log2 raw Pearson (all / ≥10 / ≥50) | 0.949 (n=20,718) / 0.888 (n=13,260) / 0.850 (n=10,508) |
| SEQC GSE47774, log2 CPM Pearson (all / ≥10 / ≥50) | 0.943 / 0.888 / 0.850 |
| SEQC GSE47774, log2 raw Spearman (all / ≥10 / ≥50) | 0.944 / 0.886 / 0.841 |
| SEQC isoform-stratified log2 CPM Pearson (≥10) | Single-isoform 0.952 (n=4,188); multi-isoform 0.876 (n=9,072) |
| SEQC GSE56457 RT-PCR Spearman (log2 CPM vs −Ct) | 0.796 (n=14,966); Ct ≤35: 0.800 (n=14,823) |
| SEQC count TSV SHA-256 | `942520b71a0f80fef85e9b4ac314f4d4af835f1cbea53c5c92e4190cedfef1bd` |
| ENCODE mapped reads, GPU vs STAR | 20,623,674 (84.02%) vs 18,162,400 (73.99% primary; 19,514,298 / 75.35% flagstat mapped) |
| ENCODE properly paired, GPU vs STAR | 17,915,892 (72.98% total; 86.87% mapped) vs 18,162,400 |
| ENCODE both mapped / singleton / diff chr (GPU) | 20,285,634 / 338,040 / 1,418,271 |
| ENCODE junction F1 vs STAR (support ≥1) | P 0.8568 / R 0.9044 / F1 0.8800 (GPU 118,713; STAR 112,473; TP 101,717) |
| ENCODE junction F1 vs STAR (support ≥5) | P 0.9278 / R 0.8962 / F1 0.9117 (GPU 71,727; STAR 74,254; TP 66,548) |
| ENCODE junction 3-class (support ≥1) | Annotated 101,987 (85.91%); gene-span-contained unannotated 5,809 (4.9%); unannotated 10,917 (9.2%); STAR 106,203 / 4,978 / 1,292 |
| ENCODE gene assigned-read ratio GPU/STAR | 0.99891 (12,044,619 vs 12,057,714) |
| ENCODE detected genes >0, GPU vs STAR | 20,893 vs 17,936 (57,820 shared) |
| ENCODE gene log2 raw Pearson (all / ≥10) | 0.9520 (n=57,820; Spearman 0.9233) / 0.9682 (n=14,727; Spearman 0.9697) |
| ENCODE gene log2 raw Spearman (all / ≥10) | 0.9233 / 0.9697 |
| ENCODE gene log2 raw Pearson (both ≥50) | 0.9740 (n=11,233) |
| ENCODE gene log2 raw Spearman (both ≥50) | 0.9757 (n=11,233) |
| ENCODE gene log2 CPM Pearson (≥10) | not recomputed for reverse-stranded recount (unstranded value in Supplementary note) |
| ENCODE isoform log2 Pearson (all / ≥10 / ≥50) | 0.9445 (n=196,520; Spearman 0.9081) / 0.9597 (n=27,892; Spearman 0.9552) / 0.9621 (n=15,005; Spearman 0.9579) |
| ENCODE isoform detected >0, GPU vs STAR | 62,239 vs 58,723 |
| SEQC MAY_A precision proxy (support ≥1) | 0.9196 (144,360 / 156,982 calls; 91.96% present); F1 0.3993 |
| SEQC MAY_A recall (support ≥1) | 0.2550 (single-lane L01 lower bound; 144,360 / 566,100) |
| SEQC 6-site support of GPU calls | 140,596 / 156,982 (89.56% supported by all 6 sites) |
| SEQC 6-site common junction recovery | 140,596 / 298,639 (47.08%) |
| SEQC MAY_A unmatched junctions | 421,740 (74.50%); 412,331 (97.77% of unmatched) at S < 125 |
| SEQC depth-matched recall (MAY_A S ≥ 125, t=1) | 92.72% (116,083 / 125,193) vs random-lane expectation 94.70% |
| SEQC methodology share | Reference motif mismatch 0; ERCC/non-genomic 299 (0.05%); boundary shift ±1–2 bp 20; GPU non-GT-AG 1,634 calls (1.04%; precision proxy 0.9196→0.9293) |
| SEQC high-support missing junctions | 9,090 (1.61% of MAY_A; 7.27% of depth-detectable; excess vs random-lane ~2,476) |
| SEQC recall audit thermal | Max Tctl 93.0 °C (wall 222 s); two earlier runs stopped at 95.2 / 95.4 °C |
| SEQC c4e determinism (4 runs) | Identical transcript TSV SHA-256 `a78a7816…3772` and usage SHA-256 `28336247…e5f7`; 73,654 detected |

ENCODE gene and isoform rows in Tables 2 and 4 use reverse-stranded counting (read 1 antisense / read 2 sense to the gene strand; library metadata reverse-stranded); unstranded values are retained in Supplementary Table S1 for comparison.

### Table 3. Temperature, guard events, and performance.

| Stage / run | Wall time | GPU / compute time | Peak Tctl (°C) | Peak edge (°C) | Peak VRAM | Guard / pauses |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| SEQC FASTQ QC (`gpugzip qc`) | 2.131 s | 1.690 s | 53.1 | — | 1.762 GB (process) | start gate ≤65 °C; 0 pauses |
| SEQC alignment (final) | 3,644.133 s | GPU seed kernel 45.719 s; candidate kernel 117.112 s; GPU extension 32.903 s; 18,375,291 alignments | 84.4 (hw summary); 84.5 (stage timing record) | 54.0 | 5.18 GB | warn 90 / abort 95; pace 66/62; 0 thermal pauses; 18 pace waits (347.536 s); 1,910 burst rests (2,872.720 s) |
| SEQC SAM validation | 55.02 s | — | 92.4 | — | — | pause 80 / resume 75 / abort 92; 18 pauses |
| SEQC SAM repair | 4.0 s | — | 88.8 | — | — | pause 80/75/92; 1 pause |
| SEQC BAM sort + index | 80.17 s | samtools, 4 cores | 86.1 | — | — | pause 80/75/92; 2 pauses |
| SEQC BAM tools verification | 9.1 s | — | 87.4 | — | — | pause 80/75/92; 2 pauses |
| SEQC BAM equivalence check | 40.73 s | — | 89.2 | — | — | pause 80/75/92; 13 pauses |
| SEQC BAM SHA-256 | 3.0 s | — | 78.6 | — | — | 0 pauses |
| SEQC junction classification | 4.362 s (guard 7.0 s) | GPU 0.802 s | 80.8 | 53.0 | 0.0378 GB | warn 85 / resume 80 / kill 95; 0 pauses |
| SEQC BAM GPU inflate | 1.454 s (stage 3.0 s) | GPU 783.275 ms | 59.5 | 55.0 | 4.93 GB (device) | warn 85/80/95; 0 pauses; 29,716 blocks, 0 fail |
| SEQC quantification attempt 1 (aborted) | 7.0 s | — | 93.5 (monitor; 88.9 hw CSV) | — | — | rise abort (15.3 °C/10 s ≥ 15 °C); rc 143; no output |
| SEQC quantification final (C3) | 21.427 s (guard 24.0 s) | GPU 4.429 s | 93.1 | 58.0 | 1.9277 GB | warn 85 / resume 80 / kill 95; 5 pauses; `rise_abort_c=0` |
| SEQC quantification C3b (C++ parser) | 3.584 s | GPU 2.122 s; parse 189.3 ms | 53.4 | — | — | output SHA matches C3 |
| SEQC quantification C3c (Rust parser) | 3.509 s | GPU 2.091 s; parse 147.8 ms | 52.0 | — | — | output SHA matches C3 |
| Rust loader benchmark (3 runs) | — | total 201.6 / 352.2 / 414.1 ms | 49.9 / 50.8 / 51.4 | — | — | fingerprints unchanged |
| Synthetic 100k-pair aligner (Rust build) | 22.419 s | — | 52.9 | — | — | 0 pauses; SAM/junction SHA match |
| Synthetic 100k-pair aligner (Rust FFI loader) | 21.88 s | — | 51.5 | — | — | 0 pauses; SAM/junction SHA match |
| ENCODE alignment | 7,988.45 s (2 h 13 min) | GPU mean 11.03%, max 60.00% | 59.0 | 56.0 | 6.47 GB | warn 85 / resume 80 / kill 95; 0 internal pauses / kills; 11 pace waits; 3,116 burst rests (4,689.241 s) |
| ENCODE isoform c4d (unstranded baseline; Supplementary comparison) | 26.21 s | GPU 7.917 s | 57.5 | — | 4.93 GB (device; summary peak 12.3956 GB includes inflate) | 0 internal pauses / kills |
| SEQC recall audit (CPU, 2 cores) | 222 s | duty cycle 1.2 s on / 3.0 s off | 93.0 | — | — | ≤90 allowed / ≥95 stop; 0 stop |
| SEQC recall audit direct attempts (2) | — | no duty cycle | 95.2 / 95.4 | — | — | stopped by 95 °C guard (rc 143); no output |

---

## Appendix: Reconstructed search pseudocode

The Go/Weiqi search is a high-level conceptual description in this work. No formal published pseudocode exists in the records. The following pseudocode is reconstructed from `main.cpp` and the recorded configuration; it is a reading aid, not a verbatim specification:

```
for each read pair:
  seed both strands with GPU minimizers -> unique anchors and loci
  if go_capture:
    keep anchors inside the interval bracketed by unique anchors
    (query gap >= go_capture_min_qgap=30, genomic span <= go_capture_max_span=200000)
    drop conflicting or outside anchors
  build candidate loci from unique anchors + GTF exon/junction cache (max_cands=6)
  for each unanswered read:
    tasks = unspliced + known splice + novel + exon-chain (max_chain_cands=10)
    GPU DP extend each candidate (GASAL2: match=2, mismatch=4, gap_open=6, gap_extend=1)
    accept if aligned_q >= max(15, L/2) and score >= L; choose the best score
    if split/chain enabled: try split plans (max_split_plans=4) at exon boundaries
  pass 2: add novel junctions supported in pass 1; retry partial/unmapped reads
  output SAM CIGAR (unaligned ends as soft clips) and junction support
  update MAPQ from best/second score (60/30/10/0)
```

---

## Supplementary note: operating and verification design

This section is separated from the main paper. It records how the runs were operated and verified, not scientific claims.

1. **Numbers come only from run outputs and hashes.** Every numeric value in the main text and tables is tied to a log, JSON, TSV, or SHA-256 record in the supplementary source key. Values that were not present in an output file were left blank or marked "not measured". The ENCODE gene log2 Pearson at counts ≥50 in both (n = 11,280; 0.973922342300, Spearman 0.975522949916; log2(count + 1), pseudocount +1) was recomputed on GPU on 2026-12-23 08:28 KST from the existing count TSVs and added in this version; public result JSON `evidence/encode-seqc/encode_gene_corr/gene_corr_results.json`, SHA-256 `68610233b52628e15d06b6c570e293dd6f46ddb1699a10bf698a81c1fad52d50`.
2. **A general-purpose public agent was used.** Runs were executed and recorded through a general-purpose public AI agent (Freebuff Desktop, Buffy) operating on shell commands, scripts, and files. The agent did not run STAR, salmon, featureCounts, R, or Rscript for this work; the ENCODE STAR BAM was read only as an existing reference. This operational record supports the "Use of generative AI" statement and does not transfer author responsibility.
3. **Unknowns are left empty.** No value is inferred, interpolated, or copied from a similar run. Where a thermal monitor and a stage JSON disagree (for example, 59.0 °C hardware summary vs 56.9 °C stage stats for ENCODE alignment; 84.4 vs 84.5 °C for SEQC alignment; 93.5 °C monitor vs 88.9 °C hardware CSV for the aborted SEQC quantification attempt), both values are reported with their sources.
4. **Evidence copies and hashes.** Public evidence copies are under `evidence/encode-seqc/`, `evidence/deg-repro/`, `evidence/v4-stranded-recount/`, and `evidence/v4-residuals/` in the public repository. Project-internal run summaries and TSVs and the K1–K46 key are retained outside the main text and are available on request.
5. **Reproducibility checks.** Output hashes were compared across C3b/C3c (count TSV), C++/Rust parser arrays, Rust loader cache fingerprints, and four c4e isoform runs (three consecutive + one pause/resume). Summary JSON timestamps and timing fields differ between runs; count TSVs were byte-identical where stated.
6. **No external tool reruns.** The ENCODE STAR BAM (`ENCFF796MMH.bam`) and the SEQC Bioconductor support tables were read-only inputs. No new STAR, salmon, featureCounts, R, or Rscript execution was completed; the single SEQC STAR attempt (2026-12-22 to 2026-12-23) failed before genome loading and produced no comparison (Limitations item 2).

7. **Exploratory multi-sample DEG reproducibility (public counts; not end-to-end).** An exploratory NB GLM analysis with Cox-Reid adjustment, QL F test, and BH correction (edgeR-style [14]) was run on public counts (not our GPU alignment/quantification output) for GSE37704 hoxa1_kd vs control_sirna (n=3 vs 3; total count ≥10: tested 13,783, FDR<0.05 9,436 up 4,705 / down 4,731, FDR<0.01 8,496, convergence-fail flag 27; sensitivity ≥20: tested 13,164, FDR<0.05 9,343, FDR<0.01 8,469, flag 12) and SEQC GSE47774 MAY A vs B technical lanes (n=3 vs 3; TranscriptID: tested 34,999, FDR<0.05 28,611, up 14,730 / down 13,881, FDR<0.01 26,755, convergence-fail flag 1,618). This is not evidence for our GPU alignment/quantification, and SEQC A/B are different mixtures, so DEG counts are not a biological conclusion. No LFC shrinkage was applied; convergence flags were recorded, not filtered. Historical CPU PyDESeq2 record (not rerun): FDR<0.05 8,292, FDR<0.01 7,217. The reproduction harness compared against our own prior implementation, not an independent edgeR control; after the T3 fix GSE37704 and SEQC MAY A/B passed 12/12 checks each (repeat 1; sample permutation seeds 1–5; row permutation seeds 1–3; chunk 256; chunk 1024; checkpoint resume; `chunk_all` separate). Baseline TSV SHA-256 values were GSE `db79fae3…626d` and SEQC `17d46642…e310`; max difference 0 across passing checks; actual SIGKILL and 95 °C stop-and-resume were not tested. Thermal/wall maxima: GSE37704 71.4 °C / 163 s; SEQC 75.6 °C / 400 s.

8. **Reverse-stranded recount (canonical in main text; unstranded retained for comparison).** Because ENCODE ENCSR000AFM is reverse-stranded, the existing GPU and STAR BAMs were recounted with a reverse-stranded filter (read 1 antisense to gene strand; read 2 sense to gene strand) using the same counting path; runs used guard warn 85 °C / resume 80 °C / critical 95 °C / start ≤65 °C. Reverse-stranded values are used in the main text and Tables 2, 4, 5, and 8; unstranded values are retained in Table S1 for comparison. Peak Tctl during reverse-stranded gene and isoform runs: GPU gene 70.2 °C, STAR gene 77.4 °C, GPU isoform 76.8 °C, STAR isoform 77.0 °C (plain BAM inflate 51.6 °C GPU / 52.9 °C STAR). Isoform detected counts use count_float > 0, consistent with the v3 baseline; gene detected counts use integer count > 0. Evidence copy: `evidence/v4-stranded-recount/`.

**Table S1. Reverse-stranded recount and unstranded comparison (reverse-stranded is canonical in main text; unstranded retained for comparison).**

| Level | Counting | GPU assigned / detected | STAR assigned / detected | Ratio assigned | Pearson all / ≥10 / ≥50 | Spearman all / ≥10 / ≥50 |
|---|---|---|---|---|---|---|
| Gene | Unstranded (v3 baseline) | 11,913,309 / 22,695 | 11,909,970 / 19,784 | 1.00028 | 0.9528 (n=57,820) / 0.9684 (n=15,355) / 0.9739 (n=11,280) | 0.9261 / 0.9694 / 0.9755 |
| Gene | Reverse-stranded (canonical) | 12,044,619 / 20,893 | 12,057,714 / 17,936 | 0.99891 | 0.9520 (n=57,820) / 0.9682 (n=14,727) / 0.9740 (n=11,233) | 0.9233 / 0.9697 / 0.9757 |
| Isoform | Unstranded (v3 baseline) | 11,913,309 / 65,249 | 11,909,970 / 61,550 | 1.00028 | 0.9452 (n=196,520) / 0.9587 (n=28,657) / 0.9627 (n=14,984) | 0.9094 / 0.9533 / 0.9590 |
| Isoform | Reverse-stranded (canonical) | 12,044,619 / 62,239 | 12,057,714 / 58,723 | 0.99891 | 0.9445 (n=196,520) / 0.9597 (n=27,892) / 0.9621 (n=15,005) | 0.9081 / 0.9552 / 0.9579 |

Unstranded-only derived statistics not used in the main text were not recomputed for reverse-stranded counting: isoform fallback fractions 367,432 / 11,913,309 = 3.0842% (GPU) and 224,005 / 11,909,970 = 1.8808% (STAR); log2 CPM Pearson at ≥10 0.9695; log2 fold-change mean +0.0167, MAD 0.0170; |FC|>1 2.94% of genes and 5.18% of transcripts; unstranded isoform stage peak 57.5 °C with 4.93 GB VRAM; unstranded read-category decomposition GPU primary mapped = 11,913,309 + 374,358 + 8,336,007 = 20,623,674 and STAR = 11,909,970 + 385,685 + 5,866,745 = 18,162,400, with assigned/primary mapped 57.77% GPU and 65.57% STAR.


---

## Supplementary source key (project-internal; not cited in main text)

K-codes (K1–K46) are project-internal evidence identifiers for run logs, JSON/TSV summaries, and host checks. They are moved out of the main text in v4 and are retained in project records; they are available on request. Public evidence paths used by v4 are `evidence/encode-seqc/`, `evidence/deg-repro/`, `evidence/v4-stranded-recount/`, `evidence/v4-residuals/`, `preprint/figures/mapping-methods-v4.png`, `preprint/figures/source-data/`, and root `SHA256SUMS.txt`. All numeric claims in this preprint map to these records or to the public evidence files.

## References

1. SEQC/MAQC-III Consortium. A comprehensive assessment of RNA-seq accuracy, reproducibility and information content by the Sequencing Quality Control Consortium. *Nature Biotechnology* **32**, 903–914 (2014). doi:10.1038/nbt.2957.
2. Trapnell, C. et al. Differential analysis of gene regulation at transcript resolution with RNA-seq. *Nature Biotechnology* **31**, 46–53 (2013). doi:10.1038/nbt.2450.
3. Harrow, J. et al. GENCODE: the reference human genome annotation for The ENCODE Project. *Genome Research* **22**, 1760–1774 (2012). doi:10.1101/gr.135350.111.
4. Ahmed, N., Lévy, J., Ren, S., Mushtaq, H., Bertels, K. & Al-Ars, Z. GASAL2: a GPU accelerated sequence alignment library for high-throughput NGS data. *BMC Bioinformatics* **20**, 520 (2019). doi:10.1186/s12859-019-3086-9. Correction: *BMC Bioinformatics* **20**, 597 (2019). doi:10.1186/s12859-019-3185-7.
5. Dobin, A. et al. STAR: ultrafast universal RNA-seq aligner. *Bioinformatics* **29**, 15–21 (2013). doi:10.1093/bioinformatics/bts635.
6. Liao, Y., Smyth, G. K. & Shi, W. featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. *Bioinformatics* **30**, 923–930 (2014). doi:10.1093/bioinformatics/btt656.
7. Li, H. et al. The Sequence Alignment/Map format and SAMtools. *Bioinformatics* **25**, 2078–2079 (2009). doi:10.1093/bioinformatics/btp352.
8. AMD. ROCm documentation, version 10.2.0 (2026). https://rocm.docs.amd.com/ (accessed 2026-12-22).
9. Quick, J. et al. Real-time, portable genome sequencing for Ebola surveillance. *Nature* **530**, 228–232 (2016). doi:10.1038/nature16996.
10. Hoenen, T., Groseth, A., Rosenke, K. et al. Nanopore sequencing as a rapidly deployable Ebola outbreak tool. *Emerging Infectious Diseases* **22**(2), 331–334 (2016). doi:10.3201/eid2202.151796.
11. Zorz, J., Li, C., Chakraborty, A. et al. SituSeq: an offline protocol for rapid and remote Nanopore 16S rRNA amplicon sequence analysis. *ISME Communications* **3**, 33 (2023). doi:10.1038/s43705-023-00239-3.
12. Samarakoon, H., Punchihewa, S., Senanayake, A., Hammond, J. M., Stevanovski, I., Ferguson, J. M., Ragel, R., Gamaarachchi, H. & Deveson, I. W. Genopo: a nanopore sequencing analysis toolkit for portable Android devices. *Communications Biology* **3**, 538 (2020). doi:10.1038/s42003-020-01270-z.
13. Perešíni, P., Boža, V., Brejová, B. & Vinař, T. Nanopore base calling on the edge. *Bioinformatics* **37**(24), 4661–4667 (2021). doi:10.1093/bioinformatics/btab528.
14. Robinson, M. D., McCarthy, D. J. & Smyth, G. K. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics* **26**, 139–140 (2010). doi:10.1093/bioinformatics/btp616.
