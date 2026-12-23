# GPU-first RNA-seq on a single laptop iGPU: alignment, junction classification, quantification, and thermal control

**Author:** AI_DryResearchLab Operator  
**Affiliation:** AIorSI  
**Version:** v3 public preprint (2026-12-23)  
**Status:** Public preprint, not peer-reviewed. No PDF prepared.

---

## Abstract

**Background.** Portable sequencers can bring sequencing to the field, but RNA-seq analysis normally still depends on servers or clusters. Portable edge computing asks whether analysis can also run where data are produced, without a network dependency and within a single laptop's power and thermal limits. Here we test whether a paired-end RNA-seq path can run on the integrated GPU (iGPU) of one laptop, using an in-house aligner instead of an external aligner. We test it on two human datasets: a SEQC/MAQC-III UHRR sample and one ENCODE ENCSR000AFM replicate. **Contributions.** We make three contributions: (a) a mapping and junction method that maps reads with adapters attached and trims them after mapping as soft clips, searches candidate exon/junction combinations in a Go/Weiqi-style order with GPU DP, and classifies junctions into three annotation classes; (b) GPU kernels for alignment, junction classification, and quantification, with CPU retained for file I/O, BAM sort/index, and orchestration; and (c) a simple C++/Rust fix for the deterministic bottlenecks that remain after GPU offload, because the Python CPU path itself was a performance and heat bottleneck. **Results.** On SEQC/MAQC-III sample SRR897408 (4,490,383 read pairs, 2×101 bp) against hg19 with GENCODE v19 annotation, on an HP ZBook Ultra G1a (AMD Ryzen AI Max+ PRO 395 with Radeon 8060S, gfx1150; ROCm 10.2.0, HIP 7.17.0), compression checks, alignment, junction classification, and gene quantification ran on the GPU except for file I/O, one-time annotation preparation, and CPU `samtools` BAM sort/index. Alignment completed in 3,644.133 s with 8,207,853 mapped reads (91.39% of 8,980,766 reads) and 156,986 unique junctions (90.35% annotated, 5.52% known but unannotated, 4.14% unannotated). Junction classification took 0.802 s GPU time (peak Tctl 80.8 °C). Gene quantification assigned 6,716,133 reads (74.78% of total; 81.83% of mapped) to 26,291 of 57,820 genes in 4.429 s GPU time. Counts correlated with the public GSE47774 gene matrix (log2 Pearson 0.949; 0.888 at counts ≥10; 0.850 at counts ≥50) and with GSE56457 RT-PCR (Spearman 0.796). On ENCODE ENCSR000AFM rep1 (24,547,398 reads), the GPU path mapped 20,623,674 primary reads (84.02%) versus 18,162,400 (73.99%) for the published STAR BAM (both primary mapped over 24,547,398 primary reads). This mapped difference does not demonstrate higher sensitivity: the extra mapped reads included +2,469,262 with no exon overlap, unique-gene assigned reads increased by only +3,339, and ambiguous multi-gene reads decreased by 11,327. Junction agreement F1 against STAR was 0.8800 at support ≥1 and 0.9117 at support ≥5; gene-level log2 Pearson was 0.9528 (0.9684 at counts ≥10 in both; 0.9739 at counts ≥50 in both); isoform-level log2 Pearson was 0.9452; total assigned reads agreed with STAR at a ratio of 1.00028. Alignment peaked at 59.0 °C with mean GPU use 11.03% over 7,988.45 s (2 h 13 min) and zero internal guard pauses or kills (pacing waits were 11; see Results). Against the SEQC ILM MAY site sample A junction support table, the SEQC single-lane output gave a precision proxy of 0.9196 (91.96% of GPU called coordinates present), and 89.56% of GPU calls were supported by all six sites. The 25.50% MAY_A recall is a single-lane lower bound: 97.77% of unmatched MAY_A junctions had site support below 125 (depth-limited), and depth-matched recall was 92.72% against a 94.70% random-lane expectation. A thermal guard held the final SEQC alignment at 84.4 °C peak Tctl with zero internal thermal pauses; pacing logged 18 waits and 1,910 burst rests. **Conclusions.** A single laptop iGPU can complete a human paired-end RNA-seq path with moderate-to-high concordance to public and STAR references. This supports the feasibility of portable edge computing for local gene- and isoform-level profiling within the measured laptop thermal envelope, but the result rests on few samples, still uses CPU code for BAM sort/index and file parsing, needs thermal pacing for some CPU-assisted stages, and does not include a separately logged network-isolation or battery-power test.

**Keywords:** RNA-seq; portable edge computing; edge computing; GPU; iGPU; ROCm; GASAL2; junction classification; gene quantification; thermal control; SEQC/MAQC-III; ENCODE

---

## Introduction

Portable sequencers such as MinION are already used in field and mobile settings [9], and nanopore sequencing has been deployed as a rapidly deployable outbreak tool [10], but RNA-seq analysis is still commonly sent to servers or clusters. This leaves a gap at the point where data are produced: sequencing can be local, while analysis remains remote. Portable edge computing closes this gap by requiring analysis to run on the device at the data-production site, without a network dependency, within power and thermal limits, and on a single laptop. The question here is therefore not whether the GPU path is faster than STAR, but whether analysis is feasible in field and mobile environments and whether accuracy is maintained. Offline and portable-device analysis precedents exist [11–13], but these address amplicon workflows, small portable devices, smartphone-class hardware, or edge base calling rather than a full human RNA-seq path on a single laptop iGPU. Reference-guided alignment of 10 million paired-end reads, splice-junction detection, and gene-level counting are conventionally assigned to multi-core CPUs or data-centre GPUs [1–5]. Two barriers remain for laptop-class hardware: (i) most spliced aligners do not provide a complete GPU path from FASTQ to gene counts, and (ii) sustained GPU work on a laptop can raise thermal sensor readings (Tctl) to levels that trigger throttling or shutdown.

The SEQC/MAQC-III project provides well-characterized human reference RNA samples (UHRR and HBRR), public count matrices, and RT-PCR measurements for accuracy assessment [1]. ENCODE provides public RNA-seq reads and a published STAR alignment for the same cell line, which allows an alignment and junction comparison without running STAR ourselves. We used SEQC sample SRR897408 (UHRR sample A, replicate 1, Illumina HiSeq, MAY site lane L01) and ENCODE ENCSR000AFM replicate 1 to test an in-house GPU path that starts from paired FASTQ files and ends at gene-level and isoform-level counts. The path does not call STAR, HISAT2, minimap2, or another external aligner at runtime. It uses a GPU minimizer seed, a GASAL2-HIP pairwise extension core [4], a two-pass splice-junction workflow, GPU junction classification against GENCODE v19 [3], and GPU gene and isoform counting. Compression integrity checks and SHA-256 verification also run on the GPU. CPU code is limited to orchestration, file I/O, BAM binary parsing, and a small number of steps described below. The ENCODE STAR BAM was read only as an existing reference; no external tool was newly run for this work.

This report documents the exact configuration, measured outputs, and thermal behaviour of the runs, plus targeted CPU-path optimization in C++ and Rust. We separate measured facts from interpretation, place the operating and verification design in a supplementary note, and list items that were not measured.

---

## Methods

### Hardware and software

All runs were performed on one laptop: HP ZBook Ultra G1a 14" Mobile Workstation with an AMD Ryzen AI Max+ PRO 395 CPU (hardware maximum frequency 5,187,500 kHz, 5.19 GHz) and an integrated AMD Radeon 8060S Graphics GPU (gfx1150; 85.899 GB total VRAM reported by the PyTorch device query) [source: K1; K8; K10]. The host ran kernel 7.3.9-2-cachyos (hostname workstation). Software versions were ROCm 10.2.0 (`/opt/rocm/.info/version`), HIP 7.17.0 (`hipcc --version`), AMD clang 24.0.0git, and PyTorch 2.15.0 [sources: K28; K8; K10]. The prebuilt GASAL2 library targets gfx1150 and was run with `HSA_OVERRIDE_GFX_VERSION=11.5.0` and `HIP_VISIBLE_DEVICES=0` [source: K27; K26]. Docker image `drylab-rnaseq:20261204` supplied `samtools` 1.20 / `htslib` 1.24 for the BAM stage [source: K17; K7].

### Input data and references

**SEQC dataset.** SEQC/MAQC-III UHRR sample A replicate 1, run SRR897408 (sample name `SEQC_ILM_MAY_A_1_L01_ATCACG_BD0E99ACXX`), paired-end 2×101 bp, with 4,490,383 read pairs and 8,980,766 reads [source: K21; K3]. The reference was hg19 (GRCh37) with GENCODE v19 (Ensembl 74) annotation; the GTF header date was 2013-12-05 and the GTF SHA-256 was `946d6e09937fb3b4e9d4af65dff9557621e749794d93b47afd9d7a4a8354985d` [source: K8]. Precomputed GPU index and annotation caches were: `hybrid_k15_w10.idx` (k=15, w=10; 612,850,803 entries; pinned from mmap in 0.065 s in the final run), `junctions.bin` (344,651 annotated introns; SHA-256 `5b6172f612bd41f1bac08631f0a46f6874d274a5268cba72d6740090952c4ad6`), exons (562,680; exon adjacency 514,957), and `gene_model.bin` (57,820 genes; 324,422 merged exon intervals; 93 chromosomes; SHA-256 `13aa32262f5e5640b519676e9e0d59cdc20c662bfb47e128d67d531634750dbb`) [source: K3; K8; K10].

**ENCODE dataset.** ENCODE ENCSR000AFM replicate 1 (biosample ENCBS081RNA, donor ENCDO068AAA), paired-end 2×101 bp, 24,547,398 reads, reverse-stranded library (library metadata) [source: K30; K31]. Reads were `ENCFF001SBH.fastq.gz` and `ENCFF001SBI.fastq.gz`; reference was hg19 with GENCODE v19 [source: K30; K33]. The STAR comparator was the published ENCODE alignment `ENCFF796MMH.bam` (SHA-256 `903bf8daaae4263d946a9d911322199144312a4d78c52ccfd9f860a635052de1`), used read-only [source: K30; K31].

### GPU compression, checksum, and verification

Paired SEQC FASTQ files were recoded once from gzip to BGZF (R1: 403,436,321 B, 18,490 blocks; R2: 411,393,551 B, 18,490 blocks) [source: K24]. The one-time deflate codec ran on CPU as an approved exception, with block pacing (6 ms sleep every 4 blocks; Tctl cap 78 °C) [source: K26; K24]. Runtime BGZF inflate, block CRC checks, and SHA-256 verification ran on the GPU through `gpu_io/gpugzip` [sources: K26; K12]. GPU inflate checks reported 0 failed blocks for both mates (455.673 ms and 443.494 ms) and matching SHA-256 values [source: K24]. FASTQ QC used `gpugzip qc` and completed in 2.131 s wall (GPU 1,690.43 ms: inflate 892.98 ms + statistics 797.45 ms; peak Tctl 53.1 °C), reporting 8,980,766 reads, 907,057,366 bases, Q20 0.892183, Q30 0.828661, GC 0.490722, and N fraction 0.000218 [source: K24]. The final alignment binary `hybrid_align_mmap_gpugzip` read BGZF through the GPU inflate stream [source: K26; K27]. For ENCODE, the same recode → GPU QC → GPU alignment sequence ran with `run_recode_qc_align.sh` [source: K30; K33].

### Alignment: adapter handling, candidate search, and GPU DP

The in-house splice-aware hybrid aligner (`hybrid_align_mmap_gpugzip`) used GPU minimizer seeding (`--seed-mode gpu`), GPU candidate selection, GASAL2-HIP pairwise extension [4], splice-aware split and chaining, and two passes; pass 2 added 7,425 novel junctions for 352,076 total in the pass-2 junction set [source: K3; K4]. Genome sequence was accessed by read-only `mmap` (`SeqView`; 50-column line formula; only chromosome headers parsed; `load_genome` 0.000 s), and the index was mapped and pinned with `hipHostRegister` then copied asynchronously to the GPU (no CPU byte loop; `load_index` 0.065 s; `load_junc` 0.388 s) [source: K3; K4; K25]. Effective configuration included `batch=512`, `chunk=512`, `resume_reads=5000000`, `chunk_reads=50000`, `max_read_len=101`, `passes=2`, `go_capture=1`, `go_capture_min_qgap=30`, `go_capture_max_span=200000`, `max_cands=6`, `max_chain_cands=10`, `splice_window=5`, `max_split_plans=4`, `burst_cap_s=0.20`, `burst_rest_s=1.50`, `align_pace_abs_c=66.0`, `align_resume_c=62.0`, `align_observe_s=5.0`, `align_max_c=85.0`, `thermal_limit_c=90.0`, and `thermal_abort_c=95.0`; `rise_abort_c` was 0 [source: K3; K27]. The minimizer index used k=15 and w=10 (612,850,803 entries; `max_occ=200`; 93 chromosomes). GASAL2 pairwise extension used match=2, mismatch=4, gap open=6, and gap extend=1, with alignment filters `aligned_q ≥ max(15, L/2)` and score ≥ L. The exact compiled GASAL2 kernel symbol and GASAL2 license text are not recorded.

Two alignment design choices matter for comparison with STAR and are shown in Figure 1. First, reads are mapped **with their adapters and linkers still attached**. The full read, including any adapter or linker sequence, is used as the seed and extension query. After mapping, adapter bases that do not align to the genome are cut as soft clips; the read itself is not pre-trimmed. STAR follows the opposite order: it cuts the read end first and then maps the remaining insert, so bases removed before mapping cannot support an exon boundary. Our order keeps the full read length for candidate search and keeps the end information for later trimming [source: Figure 1; K26]. Second, candidate exon and junction combinations are enumerated, then expanded like a Go/Weiqi life-and-death search tree: candidate exon/junction combinations are laid out as branches, the combination that explains the read best is chosen, and GPU dynamic programming (DP) extends the path to the end. Adapter bases that do not belong to an exon become soft clips after mapping [source: Figure 1; K26]. The Go/Weiqi-style description is a high-level conceptual description, not a formal published search tree or pseudocode; a pseudocode reconstruction from `main.cpp` and configuration is provided in the Appendix.

The SEQC alignment produced `out.sam` (2,437,936,071 B; SHA-256 `747d69d69aa559bdf5f0fc4b2b54a2da4729792802abb00382da70c0d15d8571`) and `junctions.tsv` (5,367,380 B; SHA-256 `5246c8f80c25bb98af250adac00a330a6f45bfb6f251387e080445d0b52404f0`) [source: K1; K21]. The ENCODE alignment produced `out.sam` SHA-256 `bd0d6a14c5b0430a04a7ddbc9dd5a613348c5d6feed165ffd41b91ce14e2ea6a` and `junctions.tsv` SHA-256 `cf3e58bfbea307b5e544e3d2fde0bc1cef2fbc1a2b63a9a4a2d0aa117d58a8ca` [source: K30; K40].

![Figure 1. Two read orders for adapter handling. Left: STAR cuts the read end (adapter/linker) first, then maps the remaining insert; end information is lost before mapping. Right: the GPU pipeline maps the full read including adapter/linker, enumerates candidate exon/junction combinations in a Go/Weiqi-style search, extends with GPU DP, and trims adapter bases as soft clips after mapping. Numbers in the figure come from the ENCODE ENCSR000AFM rep1 comparison.](figures/mapping-methods.png)

**Figure 1.** Two read orders for adapter handling. Left: STAR trims the read end before mapping. Right: our GPU pipeline maps the full read including adapter/linker, selects candidate exon/junction combinations ("Go/Weiqi-style" search), extends with GPU DP, and trims adapters as soft clips after mapping.

### SAM validation, BAM conversion, and int64 BAM offset patch

`out.sam` was scanned for header and CIGAR/query-length consistency. For SEQC, one record, `SRR897408.3450177` (FLAG 73), carried CIGAR `5S2D95M` with SEQ length 101 (query-consuming length 100); `samtools` rejected the original SAM at this record [source: K7]. A derived copy `out.repaired.sam` changed one byte (leading soft clip `5S` to `6S`, giving `6S2D95M`; POS, 2D95M layout, SEQ, QUAL, and flags unchanged); the original `out.sam` was not modified [source: K7; K1]. Coordinate sorting and indexing used `samtools 1.20 / htslib 1.24` in Docker (`--cpuset-cpus 0-3`, `sort -@ 3 -m 2G`) because no GPU SAM/BAM sort/index implementation was available in the repository [source: K7]. BAM equivalence was checked against the repaired SAM by per-record SHA-256 multiset comparison; `quickcheck`, `flagstat`, `idxstats`, and `view -c` were run [source: K7]. For ENCODE, 24,547,398 records were validated and 5 CIGAR/query-length mismatches were repaired in `out.repaired.sam`; errors were 0 [source: K30; K32].

During the ENCODE post-processing, the plain BAM exceeded 2 GiB (5,864,835,033 B) and the boundary scanner failed because record offsets were stored in 32 bits. We patched the offset type from int32 to int64 in `bam_scan_boundaries.cpp`, and the offsets reader in `bam_parse_tx_gpu.py` now reads 8-byte offsets when the offsets file size equals 8 × n_records, else 4-byte offsets. The patched binary was rebuilt and tested on the 5,864,835,033 B plain BAM: it reported 24,547,398 records (matching SAM validation), an offsets file of 196,379,184 B (= 8 × n_records), a last offset of 5,864,834,806 (< BAM size), and scan time 1401.6 ms. Old and new source/binary SHA-256 values are recorded in `int64_patch/`; the backup is `backup_20261223_before_int64_offsets/` [source: K30; K39].

### Junction classification

Unique junctions in `junctions.tsv` were classified on GPU (`junction_classify_c2_gpu.py`) against the local GENCODE v19 intron cache and gene spans; CPU handled file I/O, GTF header reading, and TSV/JSON serialisation [source: K8]. Classes were defined as: **annotated** = exact `(chrom, start, end, strand)` match to one of the 344,651 GENCODE v19 exon-boundary introns; **known_but_unannotated** = not annotated but `[start, end]` fully contained in a same-strand GENCODE gene span; **unannotated** = neither [source: K8]. One representative containing gene per row was assigned (largest gene end; deterministic tie order). No external junction catalogue or measurement database was used for the SEQC classification [source: K8]. The same three-class rule was applied to ENCODE and to the published STAR junction BAM [source: K30; K31].

### Gene-level quantification

Quantification used the sorted BAM in two GPU stages (`gene_count_bam_gpu_c3.py`, script SHA-256 `e480cb4a109c88030ca685bb54fa2911fe511785c476c593742160a7f359c248`) [source: K10]. Stage 1 inflated the BAM on GPU via `gpugzip inflate-check --emit` (SEQC: 29,716 BGZF blocks; 1,936,396,021 B uncompressed; 0 failed blocks; GPU inflate 783.275 ms; wall 1.454 s) [source: K12; K10]. Stage 2 parsed the BAM binary on CPU (mmap; single thread limited to cores 0–3), then used GPU flag QC, exon-overlap search (`searchsorted` with lookback window 128), unique-gene assignment, and count accumulation (`index_add_`) [source: K10]. Counting rules: read-level (each eligible primary mapped mate counted once; not fragment-collapsed); unstranded (s=0 equivalent); secondary, supplementary, duplicate (FLAG 0x400), QC-fail (FLAG 0x200), and unmapped reads excluded; reads overlapping more than one gene excluded as ambiguous; MAPQ not filtered; gene model = merged GENCODE v19 exon intervals [source: K10]. Strandedness was inferred from the fraction of uniquely assigned read 1 and read 2 alignments on the same strand as the assigned gene [source: K10]. For ENCODE, gene counting used the Rust-parser variant `c3c`. The library is recorded as reverse-stranded in the ENCODE metadata, and the same read-strand check gave read 1 same-strand 0.005854 and read 2 same-strand 0.993034; the counting summary JSON records `inferred: stranded_or_other` with `option_used: unstranded (s=0 equivalent; both strands counted)` [source: K38; K42; K31]. For the ENCODE STAR comparison, the same GPU counting path was applied to the published STAR BAM [source: K30; K31]. The ENCODE STAR BAM was not unique-only: flagstat recorded 25,899,296 total records, 24,547,398 primary records, 18,162,400 primary mapped reads, 19,514,298 mapped reads including secondary alignments, 1,351,898 secondary records, 0 supplementary, and 0 duplicates. Counting used primary mapped reads only; 84.02% and 73.99% are both primary mapped over the same 24,547,398 primary reads. The 75.35% flagstat mapped value uses all 25,899,296 records as its denominator, including secondary alignments [source: K31; K30].

### Isoform-level quantification

For ENCODE, a GPU isoform counting stage (`transcript_count_bam_gpu_c4d.py`, variant c4e for determinism) assigned reads to 196,520 transcripts; CPU handled only a BAM boundary scan, JSON/TSV I/O, and orchestration. Spliced reads were matched by exact intron-chain plus flanking exon bounds; unspliced reads were matched through a 16 kb bin to unique exon containment and exon-to-transcript candidates; only gene-consistent candidates were used. Ambiguous reads were allocated by sparse EM for 100 iterations. Reads with no transcript candidate were allocated within the assigned gene in proportion to compatible transcript counts, or to GENCODE transcript length when the gene had zero compatible reads; integer counts used largest-remainder rounding that preserves exact gene sums. The recorded fallback fraction was 367,432 / 11,913,309 = 3.0842% on the GPU BAM and 224,005 / 11,909,970 = 1.8808% on the STAR BAM. The stage summary JSON records `option_used: unstranded (s=0 equivalent; both strands counted)` (separate from the library metadata direction) [source: K38; K37]. The published STAR BAM was counted by the same path as comparator [source: K31].

### C++ and Rust CPU hot-path work

After GPU offload, the language used for the CPU-side analysis path was itself a bottleneck. The Python CPU path set the wall time and heat of stages that touched large binary or text data, so the paths that directly handle hardware data — BAM record parsing, genome/index loading, and SAM line splitting and writing — were moved to C++ and Rust inside the native aligner and helper binaries. Python remains only a thin orchestration and logging layer [sources: K18; K19; K3; K26]. BAM record parsing was re-implemented in Rust (`bam_parse_rs` replacing C++ `bam_parse_c3b`) and index/exon/genome loading in the aligner (`rust_port/hybrid_align_mmap_rs` using a Rust library via FFI, plus `hybrid_load_rs`) [sources: K18; K19; K20]. Output identity was checked by SHA-256 of count TSV, SAM, junction TSV, and parsed-array hashes, plus binary fingerprints of index, genome, junction, and exon caches [sources: K18; K19]. Recorded results of this change: the Rust parser run (C3c) completed the quantification stage in 3.509 s at 52.0 °C peak Tctl with the same count TSV SHA-256 (`942520b7…f1bd`); the boundary scanner offset type was patched from int32 to int64 for BAMs over 2 GiB and re-tested at 24,547,398 records; and isoform counting with fixed integer counts and float64 reductions gave identical TSV hashes across four runs, including a pause/resume run [sources: K18; K39; K30; K37].

### Hardware, method specification, and performance tables

Device verification used a read-only `rocminfo` call (output not saved as a file): `Name: gfx1150`, `Marketing Name: AMD Radeon 8060S Graphics`, `Device Type: GPU`; CPU: AMD Ryzen AI Max+ PRO 395; NPU: `aie2p Strix Halo`. gfx1151 is not the device. A desktop session with `HSA_OVERRIDE_GFX_VERSION=11.5.1` gave HIP error `device kernel image is invalid (200)`; the runner pins `11.5.0`.

**Table 5. Method specification from existing records.**

| Item | Recorded specification | Source |
|---|---|---|
| Reference/index | hg19 + GENCODE v19; minimizer k=15, w=10, 612,850,803 entries, `max_occ=200`, 93 chromosomes; index file 4.6 GB | `align_stats.json`; `main.cpp`; reference directory |
| Seed/candidate search | GPU minimizer seed on both strands; `go_capture=1`, `min_qgap=30`, `max_span=200000`; `max_cands=6`, `max_chain_cands=10`, `splice_window=5`, `max_split_plans=4`, `passes=2` | `align_stats.json`; `run_stats.json`; `main.cpp` |
| DP scoring | GASAL2 `gasal_aln_async`: match=2, mismatch=4, gap_open=6, gap_extend=1; acceptance filters aligned_q ≥ max(15, L/2), score ≥ L | `gasal_batch.hpp`; `main.cpp` |
| MAPQ rule | `best/second` score: second ≤0 →60; second <75% of best →60; <90% →30; <best →10; equal →0; unmapped 0; counting ignores MAPQ (MAPQ ≥0) | `main.cpp` `mapq_from_scores`; gene summary `mapq_filter: none` |
| Rescue/pass 2 | No separate rescue algorithm recorded; pass 2 reuses pass-1 novel junctions to retry unresolved reads (ENCODE retried 5,626,641 reads; 193,141 improved) | `align_stats.json`; `main.cpp` |
| Strandedness | Aligner preserves strand; gene and isoform counting use **unstranded** (`s=0` equivalent, both strands) for SEQC and ENCODE; ENCODE metadata is reverse-stranded (R1 same 0.00585 GPU / 0.00564 STAR) | gene/isoform summaries; `accuracy_encode_results.json` |
| Adapter handling | Full read mapped with adapters attached; unaligned ends output as CIGAR `S` soft clips; no pre-trimming. Soft-clip fraction/length distribution and a pre-trimming comparison are not recorded | `main.cpp`; scripts |
| GASAL2 license | License file and notice text are not recorded in the local repo or evidence | local checks |

**Table 6. Alignment performance and memory from existing records (B6).**

| Metric | SEQC alignment | ENCODE alignment |
|---|---:|---:|
| Wall time | 3,644.133 s | 7,988.446 s (stage record 7,989.79 s) |
| GPU-use mean / max (`rocm-smi`) | 11.20% / 86.00% | 11.03% / 60.00% |
| Peak Tctl | 84.4 °C (hw summary); 84.5 °C (`run_stats`) | 59.0 °C (hw summary); 56.9 °C (stage JSON) |
| Peak VRAM | 5.18 GB | 6.47 GB |
| Max RSS | 8,533 MiB | 8,560 MiB |
| Recorded GPU stages | seed kernel 45.719 s; candidate kernel 117.112 s; extension 32.903 s | seed kernel 142.275 s; candidate kernel 462.684 s; seed host stage 3,296.900 s; candidate GPU stage 1,501.663 s; extension 119.657 s |
| Throughput | 4,490,383 pairs / 3,644.133 s = **1,232 pairs/s** | 12,273,699 pairs / 7,988.446 s = **1,536 pairs/s** |

GPU-use sampling used `hw-monitor.sh` with `rocm-smi --showuse --showmeminfo vram --showclocks --showtemp --showpower --json`; `GPU use (%)` was stored as `gpu_use_pct`. The configured interval was 0.25 s; the effective row cadence was about 0.58 s (13,703 rows over 7,988.45 s on ENCODE). The recorded ENCODE alignment time components (load index 53.414 s, load reads 48.607 s, write 220.765 s, and the stages above) leave a residual of about 2,742 s that is not itemized in the records. Mean GPU use near 11% is a host/CPU-bound signal (candidate generation, I/O, and orchestration), not evidence of efficient GPU saturation; these are end-to-end rates for this in-house aligner, not a head-to-head comparison with STAR.

**Table 7. C++/Rust CPU hot-path before/after (B9).**

| Implementation | Wall time | GPU/compute time | Peak Tctl | Output identity |
|---|---:|---:|---:|---|
| C3 Python CPU parser (before) | 21.427 s (guard 24.0 s) | GPU 4.429 s | 93.1 °C | baseline |
| C3b C++ parser (`bam_parse_c3b`) | 3.584 s | GPU 2.122 s; parse 189.3 ms | 53.4 °C | count TSV SHA `942520b7…ef1bd` matches |
| C3c Rust parser (`bam_parse_rs`) | 3.509 s | GPU 2.091 s; parse 147.8 ms | 52.0 °C | count TSV SHA `942520b7…ef1bd` matches |

C3b/C3c parsed-array hashes, index/genome/junction/exon fingerprints, and synthetic SAM/junction SHA values were identical. The 21.4→3.58 s and 93.1→53.4 °C change is C3→C3b (C++ parser); the C3b→C3c (Rust) change is 3.584→3.509 s and 53.4→52.0 °C. Thermal conditions and guard handling differed between runs, so the wall-time change is not attributed solely to the parser.

### Thermal management and guards

Two existing guards were used, with no new background monitor [sources: K1; K7; K11]. All SEQC stages used a start gate of Tctl ≤ 65 °C (alignment start 49.6 °C) [source: K16; K24]. Guard policy: 90 °C is the allowed ceiling and 95 °C is the hard stop; for long CPU-assisted work we also used a duty cycle (CPU on/off pulses) rather than continuous load.

1. **Alignment-internal pacing and guard.** Outer `run-guarded.sh` warn = 90 °C, abort = 95 °C; internal aligner cap 85 °C, hold at 66 °C and resume at 62 °C after a 5 s observation window, submit bursts of ≤0.2 s followed by a 1.5 s rest, batch 512, `rise_abort` disabled [sources: K3; K4; K1].
2. **BAM validation, sort, and verification.** Existing `thermal_guard_run.py`: pause at 80 °C, resume at ≤75 °C, abort at 92 °C [source: K7].
3. **Junction classification and gene quantification.** `run-guarded.sh` with warn/pause 85 °C, resume below 80 °C, critical kill 95 °C, start max 65 °C [sources: K8; K11]. The first SEQC quantification attempt also had a rise-rate abort (15 °C per 10 s, minimum 78 °C), which fired at 93.5 °C; this rise-rate abort was disabled (`--rise-abort-c 0`) for the final retry while the 85/80/95 thresholds were kept [source: K11].
4. **ENCODE and SEQC downstream CPU work.** Runs used `run-guarded.sh` with warn 85 °C / resume 80 °C / critical kill 95 °C, and the ENCODE alignment ran with this guard [source: K30; K33]. For the SEQC recall audit, a duty-cycled runner limited to 2 CPU cores used 1.2 s on / 3.0 s off with a 4 s cooldown between phases, under the rule "≤90 °C allowed, ≥95 °C hard stop". The final audit run (wall 222 s) peaked at 93.0 °C; two earlier direct runs without duty cycle were stopped by the guard at 95.2 °C and 95.4 °C with no output [source: K35; K30].

Hardware temperature (Tctl, edge), GPU use, GPU power, VRAM, clock, CPU use, and memory were logged by `hw-monitor.sh`/`hw-summary.sh` [sources: K5; K14; K9]. §0-1 rule targets a step ceiling of 85 °C (2026-12-22 approval in the internal design record) [source: K25].

Tctl is an AMD control temperature read by `sensors`, not a direct die/junction measurement; the monitor also records `edge`. The configured sampling interval was 0.25 s (effective row cadence about 0.58 s in the long ENCODE run). Ambient temperature, a throttle-event counter, and an actual in-run power-profile record are **not recorded**. The recorded ENCODE pre/post power-profile files all read `balanced`; an earlier statement that the run used `power-saver` is not supported by those files. **`thermal_pause_count=0` means only that the internal pause threshold was not reached**: ENCODE alignment had 11 pacing waits (110.864 s) and SEQC alignment had 18 pace waits (347.536 s) plus 1,910 burst rests (2,872.720 s); several downstream stages had actual pause/resume events. A 95 °C stop-and-resume success is **not verified**: two direct SEQC recall-audit attempts were stopped at 95.2/95.4 °C (rc 143, no output), and the highest successful run was 93.0/93.1 °C.

### Determinism and verification

The SEQC count TSV SHA-256 `942520b71a0f80fef85e9b4ac314f4d4af835f1cbea53c5c92e4190cedfef1bd` is reproduced by the C++ and Rust parser variants (C3b, C3c) [source: K18]. For the isoform-counting stage (c4e), we removed float32 `index_add_` GPU atomics and `torch.cumsum` (both nondeterministic on this GPU) and used fixed integer counts plus float64 `segment_reduce` with fixed contiguous segments. Four runs were compared: three consecutive runs (`run1`, `run2`, `run3`) and one run with a forced SIGSTOP/SIGCONT pause (`run4_pause`, 6 s inside the existing guard, thresholds unchanged). All four produced **identical** transcript count TSV SHA-256 `a78a78160cb468baaa19123c1becfa0a2d39d1f982ea5165eaf93b4e8ca53772`, identical `isoform_usage` SHA-256 `28336247d1dba7d9f168507c399afad615bb0898c2bc7b7176121522ce4de5f7`, 73,654 detected transcripts, exact gene sums, and equal fingerprints [source: K37].

### Accuracy evaluation

For SEQC, counts were compared with the public GSE47774 matrix for the same sample (described in the analysis JSON as a public Subread/featureCounts transcript-level matrix mapped to gene symbols via UCSC refFlat) and with GSE56457 RT-PCR (`SEQC_RTPCR_A`; expression proxy = −Ct) [source: K21]. Correlations were computed on log2 raw counts and log2 counts per million (CPM) across shared gene symbols, and after restricting to genes with counts ≥10 or ≥50 in both datasets; genes were stratified by the number of RefSeq isoforms in refFlat [source: K21]. For ENCODE, the GPU output was compared against the published STAR BAM for mapping, junction calls (precision, recall, F1 at support thresholds 1, 3, 5, 10, 20), junction class counts, gene counts, and isoform counts; the STAR BAM was extracted read-only, with no STAR execution [source: K30; K31]. For ENCODE gene counts, correlations used shared gene IDs on raw read-level counts with log2(count + 1) (pseudocount +1); thresholded sets required both counts ≥10 or both counts ≥50 [source: K31; K41]. For SEQC site-level support, GPU `junctions.tsv` was compared against Bioconductor `seqc` 1.48.0 ILM junction support tables (6 sites × 4 samples, 24 `.rda` files; Subread/Subjunc support) and Supplementary Data 3 (MOESM15) of reference [1]; the coordinate convention was verified by shift scan (`intron_start = Location1 + 1`, `intron_end = Location2`), and `precision proxy` was defined as the fraction of GPU calls present in the reference table (not experimental-truth precision) while recall against site-pooled MAY_A is a single-lane lower bound [source: K34; K30]. For the recall decomposition, boundary 2-mers were verified on hg19 (156,986/156,986 match), depth was modeled from the support-sum ratio f = 0.008049 (~124×), and unmatched MAY_A junctions were split into methodology, depth, and high-support missing buckets [source: K35; K30].

---

## Results

### SEQC end-to-end run

One full path completed with exit code 0: FASTQ QC → GPU BGZF inflate → alignment (`out.sam`, `junctions.tsv`) → SAM validation and BAM conversion (`out.sorted.bam`, `out.sorted.bam.bai`) → GPU junction 3-class classification → GPU gene-level quantification (`gene_counts.tsv`) [sources: K15; K3; K7; K8; K10]. Key settings are summarized in Table 1, accuracy metrics in Table 2, temperature/timing in Table 3, and all validation comparisons in Table 4.

### Alignment (SEQC)

Of 8,980,766 reads (4,490,383 pairs), 8,207,853 reads (91.39%) mapped [source: K3; K6]. At pair level, 4,200,556 pairs (93.55%) had at least one mapped mate, and 4,007,297 pairs had both mates mapped [sources: K3; K7]. `samtools flagstat` reported 7,069,904 properly paired reads (78.72% of all reads; 86.14% of mapped reads), 8,014,594 reads with both itself and mate mapped, 193,259 singletons (2.15%), and 838,778 reads (651,144 with MAPQ ≥5) with a mate on a different chromosome [sources: K6; K7]. There were 1,843,535 spliced reads (CIGAR `N`) and 109,224 reads with two or more junctions [sources: K7; K3]. The aligner produced 156,986 unique junctions, and the sum of per-junction support values (`total_support`) was 1,954,431 [sources: K3; K8]. Alignment wall time was 3,644.133 s; the largest components were seed-candidate processing (1,715.792 s), candidate GPU work (1,074.664 s), SAM writing (135.614 s), and GPU extension (32.903 s) [source: K3]. Peak RSS was 8,533 MiB [source: K3].

### Throughput and GPU utilization

Alignment throughput was **1,232 read pairs/s** on SEQC (4,490,383 pairs / 3,644.133 s) and **1,536 read pairs/s** on ENCODE (12,273,699 pairs / 7,988.446 s). These are end-to-end alignment-stage rates for this in-house aligner on one laptop, not a head-to-head speed comparison with STAR. Mean GPU-use was **11.20% (max 86%)** on SEQC and **11.03% (max 60%)** on ENCODE (`rocm-smi` sampling, configured 0.25 s, effective row cadence about 0.58 s). The low mean GPU-use shows that the alignment stage was largely CPU/host-bound (candidate generation, I/O, and orchestration); it is not evidence of efficient GPU saturation. The recorded ENCODE alignment time components leave a residual of about 2,742 s that is not itemized in the records [source: K3; K31; K36].

### Junction classification (SEQC)

Of 156,986 SEQC junction rows, 141,834 (90.35%) matched an annotated GENCODE v19 intron, 8,659 (5.52%) were known-but-unannotated by the gene-span rule, and 6,493 (4.14%) were unannotated (row basis) [source: K8]. On a unique-coordinate basis (156,982 unique coordinates; four coordinates occur on both strands), 141,830 coordinates were annotated [source: K34; K30]. The 4-row difference between 141,834 rows and 141,830 coordinates is due to those four duplicated coordinates, all of which are annotated on both strands [source: K8; K34]. Most known-but-unannotated (6,373/8,659; 73.60%) and unannotated (5,262/6,493; 81.04%) junctions had support of 1 read, whereas 47,642 annotated junctions (33.59% of annotated) had support ≥10 [source: K8]. Annotated junctions accounted for 1,925,922 of the 1,954,431 total support sum (98.54%); known-but-unannotated and unannotated contributed 14,138 (0.72%) and 14,371 (0.74%), respectively [source: K8]. The classification stage ran in 0.802 s GPU time (wall 4.362 s; guard wall 7.0 s), with 0.0378 GB peak VRAM and peak Tctl 80.8 °C [source: K8].

### Gene-level quantification (SEQC)

The BAM contained 8,980,766 records: 8,207,853 primary mapped reads (4,091,592 read 1; 4,116,261 read 2), 772,913 unmapped reads, and 0 secondary, supplementary, duplicate, or QC-fail records [source: K10]. Of the 8,207,853 primary mapped reads, 6,716,133 (81.83%) were assigned to exactly one gene, 424,306 (5.17%) overlapped more than one gene and were excluded as ambiguous, and 1,067,414 (13.00%) had no exon overlap [source: K10]. As a fraction of all 8,980,766 reads, 6,716,133 (74.78%) were assigned [source: K10]. Detected genes (count > 0) were 26,291 of 57,820; total assigned count was 6,716,133; median count among detected genes was 47 and maximum gene count was 109,776 [source: K10]. Mitochondrial genes (37 genes) received 507,146 assigned reads (7.55% of assigned; 5.65% of total), and ribosomal genes (`RPL`/`RPS`; 929 genes, 431 detected) received 339,889 assigned reads (5.06% of assigned; 3.78% of total) [source: K10].

Strandedness inference gave same-strand fractions of 0.499082 for read 1 (1,671,274 of 3,348,695 assigned read 1 alignments) and 0.492048 for read 2 (1,656,941 of 3,367,438), consistent with an unstranded library; unstranded counting (`s=0` equivalent) was used [source: K10].

GPU stage 2 ran in 4.429 s (wall 21.427 s; guard-recorded stage wall 24.0 s) with 1.9277 GB peak VRAM and peak Tctl 93.1 °C [sources: K10; K11]. The output `gene_counts.tsv` was 1,998,186 B with SHA-256 `942520b71a0f80fef85e9b4ac314f4d4af835f1cbea53c5c92e4190cedfef1bd` [source: K10]. A previous attempt was stopped by the rise-rate guard at a monitor-log peak of 93.5 °C (rc 143, no output) [source: K11].

The BAM stage output `out.sorted.bam` was 650,423,262 B (SHA-256 `47febe4fbabc1d94dc754012acd5758e3e30f8d096fe93b45335d72e4907ce12`) and `out.sorted.bam.bai` was 2,448,840 B (SHA-256 `0a4afdbaa75fdc868b9110162d874ad18a4a9d3190724f2f569701f2b802e56e`) [source: K7]. `samtools view -c`, `flagstat`, and `idxstats` matched the SAM counts (8,980,766 total; 8,207,853 mapped; 93 contig rows) [source: K7]. BAM records were an exact multiset match to the repaired SAM; 8,980,765 of 8,980,766 records were sort-only identical to the original SAM, and one record had the documented CIGAR repair [source: K7].

### Concordance with public SEQC references

After mapping to gene symbols, 20,718 symbols were shared between the GPU output and GSE47774 [source: K21]. On log2 raw counts, Pearson correlation was 0.949 across all shared symbols (n = 20,718), 0.888 for genes with counts ≥10 in both (n = 13,260), and 0.850 for counts ≥50 in both (n = 10,508); Spearman correlations were 0.944, 0.886, and 0.841, respectively [source: K21]. On log2 CPM, Pearson correlations were 0.943, 0.888, and 0.850 for the same three sets [source: K21]. The comparisons mix count units: the GPU output is read-level (6,716,133 assigned reads), whereas the public GSE47774 matrix is transcript-level (9,723,200 total; 9,246,502 mapped to 23,090 gene symbols; 126,527 ERCC) [source: K21]. Against GSE56457 RT-PCR, log2 CPM versus −Ct gave Pearson 0.593 and Spearman 0.796 across 14,966 matched positive genes (Spearman 0.800 for 14,823 genes with Ct ≤35) [source: K21].

Stratification by RefSeq isoform count showed higher agreement for single-isoform genes (n = 4,188 with counts ≥10; log2 CPM Pearson 0.952, Spearman 0.952) than for multi-isoform genes (n = 9,072; Pearson 0.876, Spearman 0.870) [source: K21]. Large gene-level residuals included both directions, for example EDARADD (GPU 59 vs public 12,050; log2 CPM difference −6.99; 2 RefSeq isoforms), ATXN3 (116 vs 3,086; −4.12; 31 isoforms), RPL13AP5 (7,662 vs 364; +4.89; 1 isoform), RPS18 (4,439 vs 470; +3.75), and VEGFA (1,791 vs 23,886; −3.20; 20 isoforms) [source: K22; K21]. We did not assign causes to these residuals; they are reported as observations.

### ENCODE ENCSR000AFM rep1: GPU path versus published STAR BAM

**Mapping.** Of 24,547,398 reads, the GPU path mapped 20,623,674 primary reads (84.02%); the published STAR BAM contained 18,162,400 primary mapped reads (73.99%) and 19,514,298 mapped reads (75.35% of 25,899,296 total records) including 1,351,898 secondary records [source: K31; K30]. Both percentages, 84.02% and 73.99%, use the same definition: primary mapped reads divided by 24,547,398 primary reads. The higher GPU mapped count does not demonstrate higher sensitivity; the read-category decomposition is shown below.

**Table 8. ENCODE read-category decomposition (same counting path on both BAMs).**

| Category | GPU | STAR BAM | Difference |
|---|---:|---:|---:|
| Primary mapped | 20,623,674 | 18,162,400 | +2,461,274 |
| Assigned unique gene | 11,913,309 | 11,909,970 | +3,339 |
| Ambiguous multi-gene | 374,358 | 385,685 | −11,327 |
| No exon overlap | 8,336,007 | 5,866,745 | +2,469,262 |
| Primary unmapped | 3,923,724 | 6,384,998 | −2,461,274 |
| Secondary records | 0 | 1,351,898 | −1,351,898 |

GPU primary mapped = 11,913,309 + 374,358 + 8,336,007 = 20,623,674; STAR primary mapped = 11,909,970 + 385,685 + 5,866,745 = 18,162,400. The extra mapped reads were concentrated in no-exon-overlap reads (+2,469,262), while ambiguous multi-gene reads decreased by 11,327 and uniquely assigned reads increased by 3,339; assigned totals were 11,913,309 vs 11,909,970 (ratio 1.00028). GPU assigned/primary mapped was 57.77% vs 65.57% for STAR. STAR `unknown_chrom_primary_mapped=159,192` is recorded as a separate field; it is not an additional category in the sum check, but its detailed attribution is not recorded [source: K31; K42]. Properly paired reads were 17,915,892 (72.98% of total; 86.87% of mapped) for the GPU path; STAR reported 18,162,400 properly paired primary reads. Both-mates-mapped reads were 20,285,634 for the GPU path versus 18,162,400 for STAR, with 338,040 GPU singletons and 1,418,271 GPU reads whose mate mapped to a different chromosome [source: K31]. The ENCODE alignment ran in 7,988.45 s (2 h 13 min) with peak Tctl 59.0 °C, peak edge 56.0 °C, peak VRAM 6.47 GB, mean GPU use 11.03% (max 60.00%), and zero internal guard pauses or kills (11 pacing waits) [source: K30; K31; K36]. Library metadata describe ENCODE ENCSR000AFM as reverse-stranded, and the read-strand check gave read 1 same-strand 0.00585 and read 2 same-strand 0.99303 (STAR 0.00564 / 0.99413), which matches a reverse-stranded library [source: K31; K30]. In the counting summary JSON, the strand check is recorded as `inferred: stranded_or_other`, and the counting option actually used is `unstranded (s=0 equivalent; both strands counted)`; ENCODE gene and isoform counts therefore use the unstranded option [source: K38; K42]. For SAM validation, 24,547,398 records were checked and 5 CIGAR query-length mismatches were repaired in the derived `out.repaired.sam`; errors were 0 [source: K32].

**Junctions.** Junction matching used exact `(chrom, 1-based intron_start, intron_end, strand)` agreement with no base-pair tolerance; the support threshold was applied to each call set's own support (GPU calls by GPU support, STAR calls by STAR support). At GPU support ≥1, the GPU path made 118,713 junction calls and STAR 112,473; true positives were 101,717, giving precision 0.8568, recall 0.9044, and F1 0.8800. At support ≥5, calls were 71,727 (GPU) and 74,254 (STAR), with 66,548 true positives, precision 0.9278, recall 0.8962, and F1 0.9117 [source: K31]. F1 here is an **agreement metric against the STAR BAM**, not a truth-set F1. Support-weighted precision/recall were 0.9646/0.9799 at ≥1 and 0.9652/0.9623 at ≥5 [source: K31].

**Table 9. ENCODE junction agreement against STAR (exact coordinate + strand match).**

| Threshold | GPU calls | STAR calls | TP | FP (GPU-only) | FN (STAR-only) | Precision | Recall | F1 (agreement) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ≥1 | 118,713 | 112,473 | 101,717 | 16,996 | 10,756 | 0.8568 | 0.9044 | 0.8800 |
| ≥3 | 86,006 | 87,848 | 79,175 | 6,831 | 8,673 | 0.9206 | 0.9013 | 0.9108 |
| ≥5 | 71,727 | 74,254 | 66,548 | 5,179 | 7,706 | 0.9278 | 0.8962 | 0.9117 |
| ≥10 | 51,016 | 53,520 | 47,523 | 3,493 | 5,997 | 0.9315 | 0.8879 | 0.9092 |
| ≥20 | 30,247 | 32,377 | 28,197 | 2,050 | 4,180 | 0.9322 | 0.8709 | 0.9005 |

Coordinate-only comparison (strand ignored) at ≥1 gave TP 101,764, precision 0.8572, recall 0.9061, and F1 0.8810 [source: K31]. **Minimum overhang is not recorded:** the published STAR BAM header/logs do not include STAR run arguments, and GPU junction counting has no separate minimum-overhang parameter (only alignment filters such as `aligned_q ≥ max(15, L/2)` and splice-chain constraints); these cannot be equated to STAR minimum overhang. At support ≥1, the GPU three-class split was annotated 101,987 (85.91%), known-but-unannotated 5,809 (4.9%), and unannotated 10,917 (9.2%); STAR was 106,203 / 4,978 / 1,292 [source: K31; K30]. For shared junctions, class agreement including strand was 100% and agreement at coordinate level was 99.88% [source: K30].

**Gene and isoform counts.** Total assigned reads were 11,913,309 for the GPU path and 11,909,970 for STAR, a ratio of 1.00028; detected genes (>0) were 22,695 versus 19,784 across 57,820 shared genes [source: K31]. Gene log2 raw Pearson correlation was 0.9528 across all shared genes (n = 57,820; Spearman 0.9261), 0.9684 at counts ≥10 in both (n = 15,355; Spearman 0.9694; log2 CPM Pearson 0.9695), and 0.9739 at counts ≥50 in both (n = 11,280; full value 0.973922342300; Spearman 0.975522949916; both raw counts ≥50, pseudocount +1) [source: K41]. Log2 fold change (CPM, ≥10) had mean +0.0167, MAD 0.0170, and 2.94% of genes with |FC|>1 [source: K31]. Isoform counting covered 196,520 shared transcripts: 65,249 detected (>0) for the GPU path versus 61,550 for STAR; log2 Pearson was 0.9452 across all transcripts (Spearman 0.9094) and 0.9587 at counts ≥10 (n = 28,657; Spearman 0.9533), with 5.18% of transcripts at |FC|>1 [source: K31; K38]. The isoform stage peaked at 57.5 °C with 4.93 GB VRAM and zero pauses or kills [source: K30].

### SEQC site-level junction support and recall decomposition

The SEQC GPU output had 156,986 junction rows (156,982 unique coordinates; four coordinates appeared on both strands) [source: K34; K30]. Against the ILM MAY site sample A support table (566,100 junctions; 144,360 matched coordinates), comparison used coordinate keys `(chrom, 1-based intron_start, intron_end)` with exact match after converting `Location1+1` to `intron_start` (strand aggregated); this is a **support-table comparison, not experimental truth**. At support ≥1, 91.96% of GPU called coordinates were present in MAY_A, giving a precision proxy of 0.9196 (F1 0.3993).

**Table 10. SEQC ILM MAY_A coordinate-level support comparison.**

| GPU support threshold | GPU calls | Matched calls | Precision proxy | Recall |
|---|---:|---:|---:|---:|
| ≥1 | 156,982 | 144,360 | 0.9196 | 0.2550 |
| ≥5 | 78,273 | 76,696 | 0.9799 | 0.1355 |
| ≥10 | 47,829 | 46,999 | 0.9826 | 0.0830 |

The GPU support distribution over all 156,982 coordinates was ≥1: 156,982; ≥3: 100,974; ≥5: 78,273; ≥10: 47,829; ≥20: 23,091 [source: K34; K35; K30]. Against all six SEQC sites (sample A), 89.56% of GPU calls (140,596 of 156,982) were supported by all six sites; the GPU recovered 47.08% (140,596 of 298,639) of junctions supported by all six sites [source: K34; K30]. Recall against the site-pooled MAY_A table was 25.50% at support ≥1; because the GPU input is MAY site sample A **lane L01 only** (4,490,383 pairs) while the site table pools lanes, this recall is a single-lane lower bound, not a fair comparison with site-level depth [source: K34; K30].

The recall decomposition attributed the low MAY_A recall mainly to depth. Of 566,100 MAY_A junctions, 421,740 (74.50%) were unmatched; of those, 412,331 (97.77% of unmatched; 72.84% of the reference) had site support S < 125, a range where the single lane has an expected support below one junction read [source: K35; K30]. The depth ratio was `f = gpu_total_support / mayA_total_support = 1,954,431 / 242,808,044 = 0.0080492844`; the effective support threshold was `ceil(1/f) = 125`. Random-lane expectation used the thinning model `1 − exp(−f·S)`, averaged over the MAY_A support distribution. At MAY_A S ≥ 125 (125,193 junctions), the GPU recovered 116,083, giving depth-matched recall 116,083 / 125,193 = **92.7232%** against a random-lane expectation of **94.7012%** (observed/expected 0.9791). **No confidence interval, bootstrap, or statistical test for this difference is recorded**; the 92.72% value is about 1.98 percentage points below the expectation and should not be described as a statistically tested difference [source: K35]. The methodology share was about 0.1% of the reference: 0 reference junctions had a non-canonical motif, 299 were non-genomic/ERCC (0.05%), 20 had a ±1–2 bp boundary shift, and 257 more were explained by ±3–10 bp shifts. On the GPU side, the GT-AG-only convention of the SEQC table excluded 1,634 GPU calls (1.04% of calls) that are non-GT-AG (GC-AG, AT-AC, other); filtering to GT-AG raised the precision proxy from 0.9196 to 0.9293 (+0.97 percentage points) [source: K35; K30]. High-support missing junctions numbered 9,090 (1.61% of MAY_A; 7.27% of the 125,193 depth-detectable reference set), with a random-lane expected excess of about 2,476; 8,483 of the 9,090 are present in all 24 site × sample tables and 9,084 in at least 12 tables [source: K35; K30]. The root cause of these high-support misses (for example anchor length or repeats) was not diagnosed in this work [source: K30; K35].

### CPU hot-path performance

In the quantification helper benchmark, the Rust BAM parser (`bam_parse_rs`) preserved the count TSV SHA-256 (`942520b7…f1bd`; 57,820 rows) with a stage wall time of 3.509 s, GPU 2.091 s, parse 147.8 ms, and peak Tctl 52.0 °C (C3c), compared with the C++ helper (`bam_parse_c3b`) at 3.584 s wall, 2.122 s GPU, 189.3 ms parse, and peak 53.4 °C (C3b) [source: K18]. A warm parser benchmark measured 246.937 ms (C++) versus 189.515 ms (Rust), with identical parsed-array SHA-256 (`2e0f5063…f52`) [source: K18]. The original guarded C3 run had reported 4.429 s GPU and 21.427 s wall at peak 93.1 °C; the C3b/C3c reruns had different thermal conditions and guard handling, so the wall-time difference is not attributed solely to the parser.

For the aligner loader, C++ total loading was 666.1–704.5 ms across two runs, with exon loading 421.1–426.6 ms and pinning 83.8–97.0 ms [source: K18]. After the Rust FFI loader, total loading was 201.6, 352.2, and 414.1 ms across three runs; exon loading was 78.5–87.3 ms and pinning 82.4–120.6 ms [source: K19]. All seven cache fingerprints were unchanged before and after the port [source: K19]. On a synthetic 100,000-pair human input, the Rust-build aligner produced the same SAM SHA-256 (`27813720c6cbc8149457fa1b79e91b5496daad4b02d0238bade3eab2fefdaabf`) and junction SHA-256 (`d9443e06931c0133b99f89ab72b5179f3efabb7d55605a94c63287090ef64e67`) as the reference, with 199,980 mapped reads (99.99%) in 22.419 s at peak 52.9 °C; after the loader change it ran in 21.88 s at peak 51.5 °C with identical SAM and junction hashes [sources: K18; K19].

### Thermal behaviour and stage timing (SEQC and ENCODE)

The final SEQC alignment ran for 3,644.133 s with `thermal_pause_count=0`, peak Tctl 84.4 °C in the hardware summary (84.5 °C in `run_stats.json`), peak GPU edge 54.0 °C, peak GPU use 86%, mean GPU use 11.20%, peak GPU power 57.7 W, and peak VRAM 5.18 GB [sources: K5; K3]. Pacing logged 18 waits totaling 347.536 s and 1,910 burst rests totaling 2,872.720 s [source: K3]. All 6,946 hardware samples were flagged `ok` [source: K5].

Other SEQC stages had higher transient Tctl: SAM validation reached 92.4 °C with 18 pauses (guard pause at 80 °C / resume 75 °C / abort 92 °C); BAM sort ran in 80.17 s with peak 86.1 °C and 2 pauses; BAM equivalence verification reached 89.2 °C with 13 pauses; BAM SHA-256 reached 78.6 °C with 0 pauses [source: K7]. Gene quantification stage 2 reached 93.1 °C with 5 pause/resume events and 0 critical kills (the first attempt reached 93.5 °C and was aborted by the rise-rate guard), while BAM GPU inflate reached 59.5 °C with 0 pauses [sources: K11; K13]. Junction classification peaked at 80.8 °C with 0 pauses [source: K8].

The ENCODE alignment stayed at 59.0 °C peak Tctl with mean GPU use 11.03% and no pauses or kills over 7,988.45 s [sources: K30; K36]. The SEQC recall audit (a CPU-side comparison with no GPU stage) peaked at 93.0 °C under the 1.2 s on / 3.0 s off duty cycle; two earlier direct runs without duty cycle were stopped at 95.2 °C and 95.4 °C by the 95 °C guard, with no output [source: K35; K30]. Stage timings and guard settings are listed in Table 3.

### Issues found and fixed during execution

Several defects appeared during the runs and were fixed with recorded evidence [source: K30; K32; K39; K37].

1. **CIGAR/query-length mismatch.** The SEQC SAM had one record (`SRR897408.3450177`) and the ENCODE SAM had five records whose CIGAR query length was one base shorter than SEQ; the repair added one leading soft-clip base in a derived `out.repaired.sam`, preserving the original SAM [source: K7; K32].
2. **int32 BAM offset overflow.** The plain BAMs exceeded 2 GiB (ENCODE plain BAM 5,864,835,033 B), so 32-bit record offsets failed. The scanner and offsets reader were patched to int64 and re-tested (24,547,398 records; offsets 8 × n_records) [source: K30; K39].
3. **GPU quantification atomics nondeterminism.** Float32 `index_add_` and `torch.cumsum` changed results between calls on this ROCm GPU. The isoform path was changed to fixed integer counts and float64 `segment_reduce`; four runs (including a pause/resume run) then gave identical TSV and usage hashes [source: K37].
4. **Thermal guard stops.** Two direct runs of the SEQC recall audit (CPU, 2 cores) hit 95.2 °C and 95.4 °C and were stopped by the 95 °C hard stop; the final run used a duty cycle and peaked at 93.0 °C [source: K35; K30]. The first SEQC quantification attempt hit the rise-rate abort at 93.5 °C and was retried with `rise_abort_c=0` while keeping the 85/80/95 thresholds [source: K11].
5. **Stale hash metadata.** The ENCODE gene-count and isoform summary JSONs carried a BAM SHA-256 from the SEQC BAM and a malformed BAI hash; they were corrected to the actual ENCODE BAM/BAI SHA-256 values (`5e7a73f0…ab906c`, `5876be8e…f109c2`, STAR BAM `903bf8da…52de1`). Counts and comparison results were unchanged; no pipeline rerun was needed [source: K30; K32].

**DEG reproducibility definitions (exploratory).** The 12 harness checks are: repeat (1), sample permutation seeds 1–5 (5), row permutation seeds 1–3 (3), chunk 256 (1), chunk 1024 (1), and checkpoint resume (1); `chunk_all` is a separate PASS check and is not counted in 12. The comparison baseline is our own prior implementation, not an independent edgeR statistical control. Passing checks required identical TSV SHA-256, log2FC/padj maxdiff 0, r=1, and Jaccard=1. All 12 checks were rerun after the `betacf` fix and passed; the root pre-fix report remains a historical 10/12 FAIL. T4 checked in-process and CLI stop/resume (RC 75→0, identical SHA), but actual SIGKILL and 95 °C stop-and-resume were not tested.

**Table 4. Summary of all validations.**

| Metric | Our GPU pipeline | Reference / comparison | What the number means | What it says about our method | Source |
|---|---|---|---|---|---|
| ENCODE mapped reads | 20,623,674 / 24,547,398 (84.02%) primary mapped | STAR BAM 18,162,400 (73.99% primary); flagstat mapped 19,514,298 (75.35%) | Share of reads aligned to the reference. | The GPU aligner reported a higher primary mapped count than the published STAR BAM. This does not demonstrate higher sensitivity: +2,469,262 of the extra mapped reads had no exon overlap and assigned unique-gene reads increased by only +3,339 (Table 8). No truth-set or spike-in sensitivity estimate was recorded. | K31; K30 |
| ENCODE properly paired reads | 17,915,892 (72.98% of total; 86.87% of mapped) | STAR 18,162,400 properly paired primary reads | Reads whose mate maps in a proper pair. | Pairing is reasonable; STAR flagstat counts all primary mapped reads as properly paired, so definitions differ. | K31 |
| ENCODE junction F1 (support ≥1) | P 0.8568 / R 0.9044 / F1 0.8800 (GPU 118,713; STAR 112,473; TP 101,717) | STAR junction calls | Agreement of splice junction calls at ≥1 supporting read. | High recall and moderate precision at low support: the method finds most STAR junctions and adds low-support calls. | K31 |
| ENCODE junction F1 (support ≥5) | P 0.9278 / R 0.8962 / F1 0.9117 (GPU 71,727; STAR 74,254; TP 66,548) | STAR junction calls | Agreement of splice junction calls at ≥5 supporting reads. | F1 around 0.91 means the method reproduces known splice junctions well against STAR; a modest support cutoff removes many low-support false positives. | K31 |
| ENCODE junction 3-class (support ≥1) | Annotated 101,987 (85.91%); known-but-unannotated 5,809 (4.9%); unannotated 10,917 (9.2%) | STAR classes 106,203 / 4,978 / 1,292 | Split of calls into annotated, gene-span-contained but unannotated, and neither. | Most calls are annotated. The larger unannotated share than STAR marks novel or low-support calls that need orthogonal validation. | K31; K30 |
| ENCODE gene correlation | Pearson 0.9528 all (n=57,820); 0.9684 ≥10 (n=15,355); 0.973922342300 ≥50 (n=11,280; Spearman 0.975522949916) | STAR gene counts from published BAM | Agreement of gene-level log2 counts with STAR. | At sufficient expression (≥50) quantification matches STAR very closely; the lower all-gene value reflects low-count noise. | K31; K41 |
| ENCODE isoform correlation | Pearson 0.9452 all (n=196,520); 0.9587 ≥10 (n=28,657) | STAR isoform counts | Agreement of transcript-level log2 counts. | Isoform agreement is also high, supporting the GPU sparse-EM counting path, with more room for divergence than genes. | K31 |
| ENCODE total assigned reads | 11,913,309 | STAR 11,909,970 (ratio 1.00028) | Total reads assigned by the same counting path on both BAMs. | Nearly equal total assignment shows comparable usable read mass; it does not show per-gene identity by itself. | K31 |
| SEQC MAY_A site support | 144,360 / 156,982 coordinates present (91.96%); precision proxy 0.9196 | ILM MAY site sample A support table (566,100 junctions) | Share of GPU junction coordinates present in the SEQC MAY_A site table. | Coordinate-level support is high in the matched site/sample. The precision proxy is not experimental-truth precision. | K34; K30 |
| SEQC 6-site common recovery | 140,596 / 156,982 GPU calls supported by all six sites (89.56%); recovery 140,596 / 298,639 (47.08%) | Six SEQC ILM sites, sample A | Share of GPU calls seen by all sites, and share of all-site junctions recovered. | Most GPU calls are supported by all six sites; common-junction recovery is limited by single-lane depth. | K34; K30 |
| SEQC depth-matched recall | 92.72% (116,083 / 125,193) at MAY_A S ≥ 125, t=1 | Random-lane expectation 94.70% | Recall after restricting to junctions the single lane could expect to detect. | Matching depth reduces the gap to about 2 percentage points; the remaining share reflects single-lane depth and other input limits. | K35 |
| SEQC high-support missing junctions | 9,090 unmatched (1.61% of MAY_A; 7.27% of depth-detectable); excess vs random-lane model ~2,476 | MAY_A reference | High-support junctions not called even where L01 depth implies detection. | A small but real miss set remains; the root cause (anchor, repeats, coverage) is not diagnosed. | K35; K30 |
| SEQC unmatched decomposition | 421,740 / 566,100 unmatched (74.50%); 412,331 (97.77% of unmatched; 72.84% of reference) at S < 125 | MAY_A reference | Where non-matched MAY_A junctions fall by site support. | Almost all apparent recall loss sits in junctions below single-lane detection depth; the methodology share is about 0.1%. | K35 |
| ENCODE alignment runtime and heat | Wall 7,988.45 s (2 h 13 min); peak Tctl 59.0 °C; mean GPU use 11.03%; pauses/kills 0 | Guard warn 85 °C / abort 95 °C (Table 3) | Runtime and thermal load of the full ENCODE alignment. | The alignment stayed far below the thermal ceiling, so long GPU runs are possible with guard pacing. `pauses/kills 0` refers to the internal thermal counter; 11 pacing waits occurred. Mean GPU use of 11.03% indicates the stage was largely CPU/host-bound. | K31; K36; K30 |
| Rust parser C3c performance | Wall 3.509 s; GPU 2.091 s; parse 147.8 ms; peak 52.0 °C; count TSV SHA matches C3 | C++ C3b: wall 3.584 s; parse 189.3 ms; peak 53.4 °C | Quantification stage with the Rust BAM parser versus the C++ helper. | The Rust parser kept the output identical while slightly reducing parse time, wall time, and peak temperature; thermal conditions differed between runs. | K18 |
| Determinism | Isoform c4e: 4 runs (3 consecutive + pause/resume) identical TSV SHA-256 `a78a7816…3772` and usage SHA-256 `28336247…e5f7`; 73,654 detected; C3b/C3c count TSV match | Repeated runs of the same input | Whether repeated runs give byte-identical outputs. | Outputs are deterministic on this GPU/ROCm/PyTorch stack after removing float atomics; timing fields still vary. | K37; K18 |
| DEG reproducibility (multi-sample) | GSE37704 hoxa1_kd vs control_sirna (n=3 vs 3; total count ≥10): tested 13,783, DEG FDR<0.05 9,436 (up 4,705 / down 4,731), FDR<0.01 8,496, convergence-fail flag 27; sensitivity ≥20: tested 13,164, FDR<0.05 9,343, FDR<0.01 8,469, flag 12. SEQC MAY A vs B (technical lanes, n=3 vs 3; TranscriptID): tested 34,999, DEG FDR<0.05 28,611 (up 14,730 / down 13,881), FDR<0.01 26,755, convergence-fail flag 1,618. Baseline TSV SHA-256: GSE `db79fae3…626d`; SEQC `17d46642…e310`. Repro harness after T3 fix: GSE37704 12/12 PASS, SEQC MAY A/B 12/12 PASS (T0, T1 5 seeds, T2 3 seeds, T3 chunks 256/1024/all, T4 all SHA match with max difference 0; separate CLI T4 stop RC=75 → resume RC=0 matches baseline SHA `db79fae3…`). Thermal/wall: GSE37704 suite max 71.4 °C / 163 s; SEQC suite max 75.6 °C / 400 s; 0 events above 90 °C or at 95 °C. | Historical CPU PyDESeq2 record (not rerun): FDR<0.05 8,292, FDR<0.01 7,217 | NB GLM with Cox-Reid adjustment, QL F test, and BH on option-0 public counts (GSE37704 and SEQC GSE47774), plus determinism harness. | Exploratory n=3 vs 3; public counts (option 0) mean this is not end-to-end evidence for our GPU alignment and quantification; no LFC shrinkage; complete separation or non-convergence flagged (27 / 1,618), not filtered; SEQC A/B are different mixtures, so DEG counts cannot be read as a biological conclusion. The earlier T3 1-ULP failure came from `deg_bulk_gpu.py::betacf` stopping on the maximum over the whole chunk; per-element convergence with freeze (SHA `aa9026ad…`) made `betai` bit-identical across chunks 256/1024/4096/all. Statistical method, filters, BH, and TSV format did not change; DEG counts and convergence flags stayed the same. Resume after SIGKILL or thermal stop was not tested. | K43; K45; K46 |

### What the validation numbers mean together

Within the two benchmark datasets tested here (ENCODE ENCSR000AFM rep1 and SEQC SRR897408), the validation numbers point in one direction. On ENCODE, gene-level log2 Pearson was 0.973922 at counts ≥50 (n = 11,280) and 0.9528 across all shared genes, isoform log2 Pearson was 0.9452, junction F1 was 0.8800 at support ≥1 and 0.9117 at support ≥5, and total assigned reads agreed with STAR at a ratio of 1.00028 [sources: K31; K41]. On SEQC, the MAY_A precision proxy was 0.9196, depth-matched recall was 92.72% against a 94.70% random-lane expectation, and the remaining gap of about 2 percentage points was decomposed into input limits such as single-lane depth and junctions with site support S < 125 [sources: K34; K35]. Taken together, these results show that, **in the range validated by these two benchmarks**, the GPU pipeline's quantification, junction calling, and recall agree closely enough with the standard pipeline to substitute for and use standard analysis on the GPU. This is not a claim of equivalence for all data or all conditions.

Our method also has points that compare favourably with the standard route, with the limits stated. (a) On ENCODE, primary mapped reads were 84.02% versus 73.99% for the published STAR BAM, but this mapped difference does not demonstrate higher sensitivity: the extra mapped reads included +2,469,262 with no exon overlap, assigned unique-gene reads increased by only +3,339, and ambiguous multi-gene reads decreased by 11,327 (Table 8) [source: K31; K30; K42]. Mapping reads with adapters attached and cutting them afterwards as soft clips is consistent with this pattern and is expected to help on adapter-rich or low-quality read data, but this dataset does not isolate that mechanism [source: Figure 1; K26]. (b) The whole ENCODE alignment ran on one laptop iGPU: wall 7,988.45 s, peak Tctl 59.0 °C, mean GPU use 11.03%, and zero internal guard pauses or kills; pacing logged 11 waits [sources: K31; K36; K30]. Thus the path can run on a laptop without a standard CPU or high-memory server. (c) The Rust CPU path (C3c) ran in 3.509 s at 52.0 °C, and four runs (including a pause/resume run) gave identical TSV and usage hashes, so the output is deterministic on this stack [sources: K18; K37]. (d) Three-class junction reporting (101,987 annotated, 5,809 known-but-unannotated, 10,917 unannotated) and the layer that narrows novel candidates against a junction database give information that a standard aligner output does not directly provide [sources: K31; K30]. These classes flag candidates for follow-up; they are not themselves evidence of novel isoforms.

These strengths lead to concrete expectations, which are labelled as expectations rather than validated results. On adapter-rich short-read data, the adapter-included mapping order is expected to retain more usable reads. On laptop or iGPU-class low-memory and low-power hardware, and under thermal or power limits, the recorded runtime and temperature numbers show that this path is allowed to be used within those limits. For splice-junction discovery and novel isoform candidate screening, the three-class layer is expected to help prioritise candidates, but its usefulness for discovery has not yet been tested directly. Multi-sample behaviour and differential-expression reproducibility were not measured [source: Table 4].

In short, our method is a compatible alternative to current standard analysis, and under the conditions above it is allowed to expect better results than the standard route. The exploratory multi-sample DEG reproducibility run is now recorded in Table 4, with 12/12 harness checks passing on both datasets after the T3 chunking fix.

### Next steps

The multi-sample DEG reproducibility run is now recorded in Table 4 (NB GLM with Cox-Reid adjustment, QL F test, and BH correction under option 0 on local GSE37704 and SEQC GSE47774 counts), and after the T3 chunking fix both datasets pass 12/12 harness checks; remaining validation items include resume after SIGKILL or thermal stop, which was not tested. After that validation, we will clean up the public repository (pipeline, evidence, and preprint) and post the preprint to bioRxiv, including only redistributable outputs and excluding raw FASTQ and BAM files. The next extension is to widen the same GPU path to scRNA-seq QC, integration, clustering, and marker analysis. For the NPU (XDNA 2), we will first document int8 inference suitability and attach it only if on/off output identity, GPU comparison, temperature, and execution-provider evidence all pass. The CPU-to-GPU automatic translator will start after the portfolio and repository are finished, with a limited set of patterns and hash-based scoring. Remaining limits are recall differences from single-lane depth, review-model speed on long prompts, and the lack of direct validation of novel isoform validity. Table 4 and this subsection now reflect the completed exploratory DEG reproducibility run, including the T3 fix (12/12 harness checks pass on both datasets), and will be updated again if further validation is done.

---

## Discussion

This work shows that a single laptop with an integrated Radeon 8060S GPU can execute a paired-end human RNA-seq path from FASTQ to gene counts without calling an external aligner. On SEQC SRR897408 the run mapped 91.39% of 8,980,766 reads and assigned 74.78% of all reads to genes, and the resulting gene-level counts correlated with two independent SEQC reference resources (public GSE47774 matrix and GSE56457 RT-PCR). On ENCODE ENCSR000AFM rep1 the GPU path reported 84.02% vs 73.99% primary mapped reads; the additional mapped reads were mostly without exon overlap (+2,469,262), so this difference is not evidence of higher sensitivity. The path reached junction agreement F1 0.8800 at support ≥1 and 0.9117 at support ≥5 against STAR, and agreed closely on total assigned reads (ratio 1.00028), gene log2 Pearson 0.9528, and isoform log2 Pearson 0.9452. These numbers support a usable local path for gene- and isoform-level profiling, while the remaining differences show that this is not an equivalence claim against established CPU tools.

For portable edge computing, the relevant result is not a speed ranking against STAR but that the FASTQ-to-gene/isoform-count path ran on one laptop from local files without an external aligner call. Existing portable analyses have mostly focused on amplicon workflows and small devices or smartphone-class hardware [11,12]. Moving real-time base calling to edge accelerators is a related precedent [13]. The ENCODE alignment completed in 7,988.45 s (2 h 13 min) at peak Tctl 59.0 °C and 6.47 GB peak VRAM; the final SEQC alignment peaked at 84.4/84.5 °C, while later SEQC CPU-assisted stages reached 92.4–93.1 °C (recall audit 93.0 °C), so the thermal envelope holds for alignment but is not uniform across the whole path. Network isolation was not separately logged or tested; no battery-power or runtime-on-battery measurement, ambient temperature, or throttling counter is recorded. Validation scope is also limited: one laptop, two datasets, no SEQC STAR truth comparison, no CI for the depth-matched recall difference, and no truth-set sensitivity estimate. The results support local on-laptop analysis as a step toward portable edge computing, not a claim of field readiness or long-duration battery operation.

Three contributions stand out. First, the method: our mapper keeps adapters and linkers during mapping and trims them afterwards as soft clips, searches candidate exon/junction combinations in a Go/Weiqi-style order with GPU DP, and classifies junctions into annotated, known-but-unannotated, and unannotated classes (Figure 1) [sources: Figure 1; K26; K8]. Second, the system: GPU kernels for compression checks, seeding, extension, junction classification, and gene/isoform counting ran on the laptop iGPU, while CPU was retained for file I/O, BAM parsing/text handling, BAM sort/index, and orchestration [sources: K8; K10; K24]. Third, the engineering: after GPU offload, the remaining deterministic bottlenecks were cut by moving the CPU-side hot paths (BAM parsing, genome/index loading, and SAM line handling) from Python to small C++/Rust code, with Python kept as a thin orchestration layer [sources: K18; K19; K3; K26; K37; K39].

Several design choices enabled completion. First, the heavy data-parallel steps (minimizer seeding, candidate evaluation, GASAL2-HIP extension, junction matching, exon-overlap counting, BGZF inflate, and SHA-256) ran on the GPU. Second, large genome and index files were `mmap`-mapped and transferred with pinned asynchronous copies rather than CPU byte loops; the SEQC alignment reported `load_genome` 0.000 s and `load_index` 0.065 s [source: K3]. Third, thermal control was treated as part of the pipeline: the final SEQC alignment stayed at 84.4 °C peak with zero 85 °C pauses by holding at 66 °C, resuming at 62 °C, and resting for 1.5 s after 0.2 s bursts [sources: K5; K3; K1]; the ENCODE alignment, which ran with the guard and short bursts, peaked at 59.0 °C with zero internal thermal pauses and 11 pacing waits [source: K36; K31]. Fourth, mapping reads with adapters attached and trimming them as soft clips after mapping (Figure 1) keeps end information during candidate search and avoids losing exon-boundary evidence before alignment. Fifth, the bagua-style candidate combination search followed by GPU DP gives a structured way to choose among exon/junction pairs before final alignment.

The accuracy comparisons must be read with method differences in mind. The SEQC GSE47774 comparison mixes count units: the GPU path counts reads (each mate separately), whereas the public matrix sums transcript-level counts; a fragment-level comparison was not computed [source: K21]. The direct STAR comparison on ENCODE avoids that unit mismatch because the same GPU gene-counting code was applied to both BAMs [source: K30; K31]. Higher concordance for single-isoform genes than for multi-isoform genes (SEQC Pearson 0.952 vs 0.876 at counts ≥10) is consistent with an annotation/assignment-level difference, but we did not test this mechanism [source: K21]. The SEQC site-support comparison shows that the apparent 25.50% recall is dominated by single-lane depth: 97.77% of unmatched MAY_A junctions lie below the expected detection depth, and depth-matched recall is 92.72%, close to the 94.70% random-lane expectation. What remains is a high-support missing set of 9,090 junctions (1.61% of MAY_A), with about 2,476 more than the random-lane model predicts, and no root-cause diagnosis yet [source: K35]. A completed STAR comparison on the same SEQC input is still needed for junction truth scoring. In the SEQC validation run of 2026-12-22 to 2026-12-23, the STAR attempt failed before genome loading (exit 105, missing `/ref/star_index/genomeParameters.txt`) [source: K23].

Thermal results also show where the current design is weakest. The SEQC alignment and junction classification stayed below the 85 °C target, but later CPU-assisted stages exceeded it: SAM validation (92.4 °C), BAM equivalence (89.2 °C), and quantification (93.1 °C). The quantification stage needed a retry after the first attempt was aborted at 93.5 °C [sources: K7; K11]. The SEQC recall audit also reached 93.0 °C even with a duty cycle; two earlier runs were stopped at 95.2–95.4 °C [source: K35]. The pipeline is therefore not yet uniformly below 85 °C on this laptop. Also, the implementation is GPU-first rather than strictly GPU-only: `samtools` in Docker performed sorting and indexing on 4 CPU cores, and BAM parsing and FASTQ/SAM text handling remained on CPU [sources: K7; K10]. A GPU BAM sort/index path and batched thermal pacing of the remaining CPU/IO stages are needed before claiming a fully GPU-only implementation.

This case is not an argument that the GPU solves everything. The highest temperatures came from stages that still ran on the CPU, and the Python CPU path itself was a performance and heat bottleneck. After moving the main work to the GPU, we named the bottlenecks that remained and cut them with small system-language code: BAM parsing, genome/index loading, and SAM line handling moved to C++/Rust, and Python was left as a thin layer for orchestration and records. The lesson is to measure the whole path and fix the limit that remains, instead of assuming that GPU offload removes every limit [sources: K3; K7; K11; K18; K19; K35; K37; K39].

---

## Limitations

1. **Few samples, no replicates.** Only SEQC SRR897408 and ENCODE ENCSR000AFM rep1 were processed. For these main SEQC and ENCODE alignment/counting results, no differential expression, residual analysis, or biological replicate comparison was run; no confidence intervals or hypothesis tests are reported. Separately, an exploratory multi-sample DEG reproducibility run is complete (12/12 harness checks pass on both datasets; Table 4), but it uses option 0 public counts and is not an end-to-end DEG run on our GPU alignment/quantification counts; end-to-end DEG on our GPU alignment and quantification counts is the next gate.
2. **SEQC STAR comparison missing (SEQC run, 2026-12-22 to 2026-12-23).** In the SEQC validation run of 2026-12-22 to 2026-12-23, a SEQC STAR run failed before genome loading (missing `/ref/star_index/genomeParameters.txt`, exit 105). SEQC junction precision/recall against STAR and SEQC alignment accuracy against STAR are not computed; the ENCODE comparison uses the existing published STAR BAM `ENCFF796MMH.bam` read-only (STAR was not newly run for ENCODE in that period).
3. **SEQC site recall is a single-lane lower bound.** The SEQC GPU input is MAY site sample A lane L01 only (4,490,383 pairs), while the Bioconductor site table pools the site. MAY site other-lane GPU results are not available; 6-site common recovery (47.08%) and MAY_A recall (25.50%) therefore cannot separate lane depth from method without the depth model used here.
4. **Different count units in the GSE47774 comparison.** SEQC GPU counts are read-level; the public GSE47774 matrix is transcript-level. A fragment-level comparison has not been made. Properly paired fragments in `flagstat` were 7,069,904/2 = 3,534,952, so fragment-level assigned counts are expected to be lower than read-level counts, but this was not measured directly.
5. **Annotation-only junction classes.** `known_but_unannotated` uses same-strand gene-span containment, not transcript or promoter logic. The SEQC classification used no external junction catalogue; support values come from the aligner's `junctions.tsv` and were not re-evaluated from motifs or read evidence there.
6. **CPU stages remain.** SAM→BAM sorting/indexing used `samtools` on 4 CPU cores; BAM binary parsing, SAM writing, FASTQ recoding (deflate codec), and orchestration ran on CPU. Genome/index loading was changed to mmap + pinned async copy, but these other CPU steps are not eliminated.
7. **Thermal ceiling not uniform.** The final SEQC alignment and junction classification stayed ≤85 °C, but SAM validation, BAM equivalence, and quantification exceeded 85 °C (max 93.1–93.5 °C), and the SEQC recall audit reached 93.0 °C with duty cycling. The quantification retry disabled the rise-rate abort while keeping 85/80/95 thresholds.
8. **One-record SEQC SAM repair and five-record ENCODE repair.** SEQC `out.sam` contained one CIGAR/query-length mismatch (`SRR897408.3450177`, `5S2D95M` vs SEQ length 101); ENCODE had five such records. BAMs were built from derived repaired SAMs; original SAMs were preserved.
9. **Unresolved high-support missing junctions.** In the SEQC MAY_A audit, 9,090 high-support (S ≥ 125) junctions were unmatched (1.61% of MAY_A; excess over the random-lane model about 2,476). The cause (anchor length, repeats, coverage bias) was not diagnosed.
10. **Determinism scope.** Four-run identical hashes were verified for the SEQC isoform-counting stage c4e (including a forced pause/resume run) on this ROCm GPU and PyTorch 2.15.0. Other stages were checked by single-run hashes or C3b/C3c output-hash equality; a full four-run check of every stage was not run.
11. **Public matrix mapping and hardware sensor semantics.** GSE47774 was mapped to gene symbols through UCSC refFlat, and `public_gene_symbols` = 23,090; comparisons cover shared symbols only (20,718). Tctl is a control temperature, not a direct die measurement; only one machine was tested.
12. **Statistical and correlation gaps.** No confidence interval, bootstrap, or statistical test is recorded for the depth-matched recall difference (92.7232% vs 94.7012% random-lane expectation; observed/expected 0.9791). Slope, intercept, CCC, per-count-bin median log2 ratio, and a directly recorded within-2× fraction are not recorded. The reason for the SEQC correlation decrease from 0.949 to 0.888 to 0.850 at stricter count filters was not tested; count-unit mismatch and multi-isoform aggregation are documented candidates only.
13. **Junction agreement limits.** ENCODE junction F1 is agreement against the published STAR BAM, not a truth-set F1. Exact coordinate+strand matching with no ±bp tolerance was used; STAR run arguments and minimum overhang are not recorded, and GPU junction counting has no separate minimum-overhang parameter. A completed STAR comparison on the same SEQC input is still missing (prior attempt exit 105).
14. **Thermal and power-record limits.** Recorded ENCODE pre/post power-profile files all read `balanced`; actual in-run power-saver use, ambient temperature, and throttle counters are not recorded. `thermal_pause_count=0` means the internal pause threshold was not reached; pacing waits/rests and downstream pauses still occurred. A successful 95 °C stop-and-resume was not tested; successful runs peaked at 93.0–93.1 °C.
15. **Method-record gaps.** Soft-clip base fraction and length distribution, a pre-trimming versus post-mapping comparison, the exact compiled GASAL2 kernel symbol, and GASAL2 license text are not recorded. The Go/Weiqi-style description is a high-level conceptual description; the Appendix pseudocode is reconstructed from `main.cpp` and configuration, not a formal published search specification.
16. **Isoform fallback definition and DEG baseline.** Isoform fallback within a gene allocates reads with no transcript candidate in proportion to compatible transcript counts, or GENCODE transcript length when a gene has no compatible read; integer counts use largest-remainder rounding preserving gene sums. Recorded fallback fractions are 367,432 / 11,913,309 = 3.0842% (GPU) and 224,005 / 11,909,970 = 1.8808% (STAR). The DEG 12/12 reproducibility harness is defined as repeat (1), sample permutation seeds 1–5 (5), row permutation seeds 1–3 (3), chunk 256, chunk 1024, and checkpoint resume (1); `chunk_all` is a separate PASS check. The baseline is our own prior implementation, not an independent edgeR control, and actual SIGKILL/95 °C resume was not tested. The historical pre-fix report remains 10/12 FAIL.
17. **Alignment time breakdown residual.** Recorded ENCODE alignment components leave a residual of about 2,742 s that is not itemized in the records.

---

## Data and code availability

- **Read data:** NCBI SRA accession SRR897408 (SEQC/MAQC-III UHRR sample A replicate 1); ENCODE ENCSR000AFM replicate 1 (`ENCFF001SBH.fastq.gz`, `ENCFF001SBI.fastq.gz`); published STAR alignment `ENCFF796MMH.bam`. SEQC public comparison data: GEO GSE47774 (count matrix) and GSE56457 (RT-PCR); Bioconductor `seqc` 1.48.0 junction support tables and Nature Biotechnology 2014 Supplementary Data 3 (MOESM15).
- **Reference:** hg19 genome and GENCODE v19 (Ensembl 74) annotation, as described in the Methods and the source files listed below.
- **Code:** The pipeline scripts are in `<DATA_ROOT>/AIOS_DATA/portfolio/scripts/rnaseq_full_gpu/`. The public code repository for this work is `https://github.com/jjoljjol/aiorsi-gpu-rnaseq` (first public commit `b7dea13`); `danagreen-digital-twin` is a separate planned repository and is not part of this release.
- **Run artefacts:** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_real_seqc_srr897408_gpugzip_align_bam4_resume/`, `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_rust_port_20261222/`, `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_seqc_accuracy_20261222/`, `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_encode_ENCSR000AFM_20261222/`, `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_seqc_site_support_20261223/`, `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_isoform_c4d_gpu_20261222/`, and the evidence folder `<REPO_ROOT>/40-evidence/RNA-SEQ-GPU-ENCODE-SEQC-20261223/`.
- **This preprint:** `<REPO_ROOT>/70-docs/preprint/gpu-rnaseq-preprint-v3.md`; figure in `figures/mapping-methods.png`; references in `references.md`; consolidated external-review answers in `review/external-review-answers-20261223.md`. Public repository: `https://github.com/jjoljjol/aiorsi-gpu-rnaseq` (first public commit `b7dea13`), not peer-reviewed. No PDF was produced.

---

## Tables

### Table 1. Run configuration (SEQC SRR897408 and ENCODE ENCSR000AFM rep1).

| Item | Value / setting | Source |
|---|---|---|
| SEQC sample | SEQC/MAQC-III UHRR sample A rep1, SRR897408 (`SEQC_ILM_MAY_A_1_L01_ATCACG_BD0E99ACXX`) | `public_truth_comparison.json` |
| SEQC layout / size | Paired-end 2×101 bp; 4,490,383 pairs; 8,980,766 reads | `run_stats.json` |
| ENCODE sample | ENCODE ENCSR000AFM rep1 (ENCBS081RNA, ENCDO068AAA); 2×101 bp; 24,547,398 reads; reverse-stranded (library metadata) | `accuracy_encode_results.json`; README |
| Reference | hg19 (GRCh37), 93 contigs; GENCODE v19 (Ensembl 74), GTF SHA-256 `946d6e09…4985d` | `junction_classification_summary.json` |
| Index | k=15, w=10; 612,850,803 entries; pinned from mmap in 0.065 s | `run_stats.json` |
| Annotation caches | 344,651 introns; 562,680 exons; 514,957 exon adjacencies; 57,820 genes; 324,422 merged exon intervals | `run_stats.json`; `gene_counts_summary.json` |
| Hardware | HP ZBook Ultra G1a 14"; AMD Ryzen AI Max+ PRO 395; Radeon 8060S (gfx1150); 85.899 GB reported total VRAM | `70-docs/RNA-SEQ-LAPTOP-GPU-KNOWHOW-20261222.md`; stage JSON |
| Software | ROCm 10.2.0; HIP 7.17.0; PyTorch 2.15.0; `HSA_OVERRIDE_GFX_VERSION=11.5.0`; `samtools` 1.20 / `htslib` 1.24 (Docker `drylab-rnaseq:20261204`) | Host check; stage JSON; `samtools_version.txt` |
| FASTQ handling | One-time gzip→BGZF recode; GPU inflate/CRC/SHA-256 at runtime; SEQC QC: 8,980,766 reads, 907,057,366 bases, Q30 0.828661, GC 0.490722 | `RNA-SEQ-GPU-GZIP-REAL-RUN-REPORT-20261222.md` |
| Aligner | `hybrid_align_mmap_gpugzip`: GPU minimizer seed, GASAL2-HIP extension, adapter-included read mapped then soft-clipped, bagua-style candidate combinations + GPU DP, 2 passes; `go_capture=1`; `batch=512`, `chunk=512`; `resume_reads=5000000` | `run_stats.json`; config JSON; Figure 1 |
| Alignment pacing | `align_max_c=85.0`; hold 66.0 °C / resume 62.0 °C; observe 5 s; burst 0.2 s / rest 1.5 s; outer warn 90 °C / abort 95 °C; `rise_abort_c=0` | `run_stats.json`; `run.log` |
| BAM conversion | Docker `samtools` 1.20, 4/32 cores, `sort -@ 3 -m 2G`; SEQC 1-byte CIGAR repair and ENCODE 5-record CIGAR repair in derived `out.repaired.sam` | `bam4_manifest.json`; `sam_validation.json` |
| BAM offset patch | `bam_scan_boundaries.cpp` int32→int64 offsets; offsets reader auto-detects 8×n_records; test 24,547,398 records, 196,379,184 B offsets | README §3; `int64_patch/` |
| Junction classes | Annotated (exact GENCODE v19 intron match); known-but-unannotated (same-strand gene-span containment); unannotated (neither) | `junction_classification_summary.json` |
| Quantification | Read-level; unstranded counting option (`s=0` equivalent, both strands counted) for SEQC and ENCODE; ENCODE library metadata reverse-stranded, summary `inferred: stranded_or_other`; unique-gene assignment; secondary/supplementary/duplicate excluded; MAPQ unfiltered; exon model = merged GENCODE v19 intervals; ENCODE isoform EM over 196,520 transcripts | `gene_counts_summary.json`; `gene_counts_c3c_summary.json`; `isoform_counts_c4d_summary.json`; `accuracy_encode_results.json` |
| Guards (BAM stages) | Pause 80 °C / resume ≤75 °C / abort 92 °C | `bam4_manifest.json` |
| Guards (junction, quant, ENCODE) | Warn/pause 85 °C / resume ≤80 °C / kill 95 °C / start ≤65 °C; SEQC quant attempt 1 rise-abort 15 °C per 10 s (min 78 °C) | `junction_classification_summary.json`; `gene_counts_thermal.json`; `config_encode.json` |
| Guards (CPU audit) | 90 °C allowed / 95 °C hard stop; duty cycle 1.2 s on / 3.0 s off + 4 s cooldown between phases; 2 CPU cores | README §7; `recall_audit_results.json` |

### Table 2. Accuracy metrics against public, ENCODE STAR, and SEQC references.

| Metric | Value | Source |
|---|---:|---|
| SEQC mapped reads / total | 8,207,853 / 8,980,766 (91.39%) | `run_stats.json`; `bam_flagstat.txt` |
| SEQC pairs with ≥1 mapped mate | 4,200,556 / 4,490,383 (93.55%) | `run_stats.json` |
| SEQC pairs with both mates mapped | 4,007,297 | `bam4_manifest.json` |
| SEQC properly paired reads | 7,069,904 (78.72% of all reads; 86.14% of mapped) | `bam_flagstat.txt` |
| SEQC both mates mapped (reads) | 8,014,594 | `bam_flagstat.txt` |
| SEQC singletons | 193,259 (2.15%) | `bam_flagstat.txt` |
| SEQC mate on different chromosome | 838,778 (651,144 with MAPQ ≥5) | `bam_flagstat.txt` |
| SEQC spliced reads (CIGAR `N`) | 1,843,535 | `bam4_manifest.json` |
| SEQC reads with ≥2 junctions | 109,224 | `run_stats.json` |
| SEQC unique junctions | 156,986 | `run_stats.json` |
| SEQC annotated junctions | 141,834 (90.35%; support 1,925,922) | `junction_classification_summary.json` |
| SEQC known-but-unannotated junctions | 8,659 (5.52%; support 14,138) | `junction_classification_summary.json` |
| SEQC unannotated junctions | 6,493 (4.14%; support 14,371) | `junction_classification_summary.json` |
| SEQC total junction support | 1,954,431 | `junction_classification_summary.json` |
| SEQC assigned reads | 6,716,133 (74.78% of total; 81.83% of mapped) | `gene_counts_summary.json` |
| SEQC ambiguous multi-gene reads | 424,306 | `gene_counts_summary.json` |
| SEQC no exon overlap | 1,067,414 | `gene_counts_summary.json` |
| SEQC detected genes | 26,291 / 57,820 | `gene_counts_summary.json` |
| SEQC mitochondrial assigned reads | 507,146 (7.55% of assigned) | `gene_counts_summary.json` |
| SEQC ribosomal assigned reads | 339,889 (5.06% of assigned) | `gene_counts_summary.json` |
| SEQC strandedness (same-strand fraction) | Read 1: 0.499082; Read 2: 0.492048 → unstranded | `gene_counts_summary.json` |
| SEQC GSE47774, log2 raw Pearson (all / ≥10 / ≥50) | 0.949 (n=20,718) / 0.888 (n=13,260) / 0.850 (n=10,508) | `public_truth_comparison.json` |
| SEQC GSE47774, log2 CPM Pearson (all / ≥10 / ≥50) | 0.943 / 0.888 / 0.850 | `public_truth_comparison.json` |
| SEQC GSE47774, log2 raw Spearman (all / ≥10 / ≥50) | 0.944 / 0.886 / 0.841 | `public_truth_comparison.json` |
| SEQC isoform-stratified log2 CPM Pearson (≥10) | Single-isoform 0.952 (n=4,188); multi-isoform 0.876 (n=9,072) | `public_truth_comparison.json` |
| SEQC GSE56457 RT-PCR Spearman (log2 CPM vs −Ct) | 0.796 (n=14,966); Ct ≤35: 0.800 (n=14,823) | `public_truth_comparison.json` |
| SEQC count TSV SHA-256 | `942520b71a0f80fef85e9b4ac314f4d4af835f1cbea53c5c92e4190cedfef1bd` | `gene_counts_summary.json` |
| ENCODE mapped reads, GPU vs STAR | 20,623,674 (84.02%) vs 18,162,400 (73.99% primary; 19,514,298 / 75.35% flagstat mapped) | `accuracy_encode_results.json` |
| ENCODE properly paired, GPU vs STAR | 17,915,892 (72.98% total; 86.87% mapped) vs 18,162,400 | `accuracy_encode_results.json` |
| ENCODE both mapped / singleton / diff chr (GPU) | 20,285,634 / 338,040 / 1,418,271 | `accuracy_encode_results.json` |
| ENCODE junction F1 vs STAR (support ≥1) | P 0.8568 / R 0.9044 / F1 0.8800 (GPU 118,713; STAR 112,473; TP 101,717) | `accuracy_encode_results.json` |
| ENCODE junction F1 vs STAR (support ≥5) | P 0.9278 / R 0.8962 / F1 0.9117 (GPU 71,727; STAR 74,254; TP 66,548) | `accuracy_encode_results.json` |
| ENCODE junction 3-class (support ≥1) | Annotated 101,987 (85.91%); known-but-unannotated 5,809 (4.9%); unannotated 10,917 (9.2%); STAR 106,203 / 4,978 / 1,292 | `accuracy_encode_results.json`; README |
| ENCODE gene assigned-read ratio GPU/STAR | 1.00028 (11,913,309 vs 11,909,970) | `accuracy_encode_results.json` |
| ENCODE detected genes >0, GPU vs STAR | 22,695 vs 19,784 (57,820 shared) | `accuracy_encode_results.json` |
| ENCODE gene log2 raw Pearson (all / ≥10) | 0.9528 (n=57,820; Spearman 0.9261) / 0.9684 (n=15,355; Spearman 0.9694) | `accuracy_encode_results.json` |
| ENCODE gene log2 raw Spearman (all / ≥10) | 0.9261 / 0.9694 | `accuracy_encode_results.json` |
| ENCODE gene log2 raw Pearson (both ≥50) | 0.973922342300 (n=11,280; rounded 0.9739) | `encode_gene_corr/gene_corr_results.json` |
| ENCODE gene log2 raw Spearman (both ≥50) | 0.975522949916 (n=11,280) | `encode_gene_corr/gene_corr_results.json` |
| ENCODE gene log2 CPM Pearson (≥10) | 0.9695 | `accuracy_encode_results.json` |
| ENCODE isoform log2 Pearson (all / ≥10) | 0.9452 (n=196,520; Spearman 0.9094) / 0.9587 (n=28,657; Spearman 0.9533) | `accuracy_encode_results.json` |
| ENCODE isoform detected >0, GPU vs STAR | 65,249 vs 61,550 | `accuracy_encode_results.json` |
| SEQC MAY_A precision proxy (support ≥1) | 0.9196 (144,360 / 156,982 calls; 91.96% present); F1 0.3993 | `seqc_site_support_results.json`; README |
| SEQC MAY_A recall (support ≥1) | 0.2550 (single-lane L01 lower bound; 144,360 / 566,100) | `seqc_site_support_results.json`; README |
| SEQC 6-site support of GPU calls | 140,596 / 156,982 (89.56% supported by all 6 sites) | README §2.4 |
| SEQC 6-site common junction recovery | 140,596 / 298,639 (47.08%) | README §2.4 |
| SEQC MAY_A unmatched junctions | 421,740 (74.50%); 412,331 (97.77% of unmatched) at S < 125 | `recall_audit_results.json`; README §7 |
| SEQC depth-matched recall (MAY_A S ≥ 125, t=1) | 92.72% (116,083 / 125,193) vs random-lane expectation 94.70% | `recall_audit_results.json` |
| SEQC methodology share | Reference motif mismatch 0; ERCC/non-genomic 299 (0.05%); boundary shift ±1–2 bp 20; GPU non-GT-AG 1,634 calls (1.04%; precision proxy 0.9196→0.9293) | `recall_audit_results.json`; README §7 |
| SEQC high-support missing junctions | 9,090 (1.61% of MAY_A; 7.27% of depth-detectable; excess vs random-lane ~2,476) | `recall_audit_results.json` |
| SEQC recall audit thermal | Max Tctl 93.0 °C (wall 222 s); two earlier runs stopped at 95.2 / 95.4 °C | `recall_audit_results.json`; README §7 |
| SEQC c4e determinism (4 runs) | Identical transcript TSV SHA-256 `a78a7816…3772` and usage SHA-256 `28336247…e5f7`; 73,654 detected | `DETERMINISM_SUMMARY.json` |

### Table 3. Temperature, guard events, and performance.

| Stage / run | Wall time | GPU / compute time | Peak Tctl (°C) | Peak edge (°C) | Peak VRAM | Guard / pauses | Source |
|---|---:|---:|---:|---:|---:|---|---|
| SEQC FASTQ QC (`gpugzip qc`) | 2.131 s | 1.690 s | 53.1 | — | 1.762 GB (process) | start gate ≤65 °C; 0 pauses | `RNA-SEQ-GPU-GZIP-REAL-RUN-REPORT-20261222.md` |
| SEQC alignment (final) | 3,644.133 s | GPU seed kernel 45.719 s; candidate kernel 117.112 s; GPU extension 32.903 s; 18,375,291 alignments | 84.4 (hw summary); 84.5 (`run_stats`) | 54.0 | 5.18 GB | warn 90 / abort 95; pace 66/62; 0 thermal pauses; 18 pace waits (347.536 s); 1,910 burst rests (2,872.720 s) | `run_stats.json`; `hw.summary.txt` |
| SEQC SAM validation | 55.02 s | — | 92.4 | — | — | pause 80 / resume 75 / abort 92; 18 pauses | `bam4_manifest.json` |
| SEQC SAM repair | 4.0 s | — | 88.8 | — | — | pause 80/75/92; 1 pause | `bam4_manifest.json` |
| SEQC BAM sort + index | 80.17 s | samtools, 4 cores | 86.1 | — | — | pause 80/75/92; 2 pauses | `bam4_manifest.json` |
| SEQC BAM tools verification | 9.1 s | — | 87.4 | — | — | pause 80/75/92; 2 pauses | `bam4_manifest.json` |
| SEQC BAM equivalence check | 40.73 s | — | 89.2 | — | — | pause 80/75/92; 13 pauses | `bam4_manifest.json` |
| SEQC BAM SHA-256 | 3.0 s | — | 78.6 | — | — | 0 pauses | `bam4_manifest.json` |
| SEQC junction classification | 4.362 s (guard 7.0 s) | GPU 0.802 s | 80.8 | 53.0 | 0.0378 GB | warn 85 / resume 80 / kill 95; 0 pauses | `junction_classification_summary.json` |
| SEQC BAM GPU inflate | 1.454 s (stage 3.0 s) | GPU 783.275 ms | 59.5 | 55.0 | 4.93 GB (device) | warn 85/80/95; 0 pauses; 29,716 blocks, 0 fail | `gene_count_bam_inflate.json`; `gene_counts_thermal.json` |
| SEQC quantification attempt 1 (aborted) | 7.0 s | — | 93.5 (monitor; 88.9 hw CSV) | — | — | rise abort (15.3 °C/10 s ≥ 15 °C); rc 143; no output | `gene_counts_thermal.json` |
| SEQC quantification final (C3) | 21.427 s (guard 24.0 s) | GPU 4.429 s | 93.1 | 58.0 | 1.9277 GB | warn 85 / resume 80 / kill 95; 5 pauses; `rise_abort_c=0` | `gene_counts_summary.json`; `gene_counts_thermal.json` |
| SEQC quantification C3b (C++ parser) | 3.584 s | GPU 2.122 s; parse 189.3 ms | 53.4 | — | — | output SHA matches C3 | `rust_port_comparison.json` |
| SEQC quantification C3c (Rust parser) | 3.509 s | GPU 2.091 s; parse 147.8 ms | 52.0 | — | — | output SHA matches C3 | `rust_port_comparison.json` |
| Rust loader benchmark (3 runs) | — | total 201.6 / 352.2 / 414.1 ms | 49.9 / 50.8 / 51.4 | — | — | fingerprints unchanged | `rust_cache_loader_comparison.json` |
| Synthetic 100k-pair aligner (Rust build) | 22.419 s | — | 52.9 | — | — | 0 pauses; SAM/junction SHA match | `rust_port_comparison.json` |
| Synthetic 100k-pair aligner (Rust FFI loader) | 21.88 s | — | 51.5 | — | — | 0 pauses; SAM/junction SHA match | `rust_cache_loader_comparison.json` |
| ENCODE alignment | 7,988.45 s (2 h 13 min) | GPU mean 11.03%, max 60.00% | 59.0 | 56.0 | 6.47 GB | warn 85 / resume 80 / kill 95; 0 internal pauses / kills; 11 pace waits | `accuracy_encode_results.json`; README; `align_hw.summary.txt` |
| ENCODE isoform c4d | 26.21 s | GPU 7.917 s | 57.5 | — | 4.93 GB (device; summary peak 12.3956 GB includes inflate) | 0 internal pauses / kills | `isoform_counts_c4d_summary.json`; README §1.4 |
| SEQC recall audit (CPU, 2 cores) | 222 s | duty cycle 1.2 s on / 3.0 s off | 93.0 | — | — | ≤90 allowed / ≥95 stop; 0 stop | README §7; `recall_audit_results.json` |
| SEQC recall audit direct attempts (2) | — | no duty cycle | 95.2 / 95.4 | — | — | stopped by 95 °C guard (rc 143); no output | README §7 |

---

## Appendix: Reconstructed search pseudocode

The Go/Weiqi-style search is a high-level conceptual description in this work. No formal published pseudocode exists in the records. The following pseudocode is reconstructed from `main.cpp` and the recorded configuration; it is a reading aid, not a verbatim specification:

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

1. **Numbers come only from run outputs and hashes.** Every numeric value in the main text and tables is tied to a log, JSON, TSV, or SHA-256 record in the source file key. Values that were not present in an output file were left blank or marked "not measured". The ENCODE gene log2 Pearson at counts ≥50 in both (n = 11,280; 0.973922342300, Spearman 0.975522949916; log2(count + 1), pseudocount +1) was recomputed on GPU on 2026-12-23 08:28 KST from the existing count TSVs and added in this version: run folder `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_encode_gene_corr_20261223/analysis/`, evidence `<REPO_ROOT>/40-evidence/RNA-SEQ-GPU-ENCODE-SEQC-20261223/encode_gene_corr/`, result JSON SHA-256 `68610233b52628e15d06b6c570e293dd6f46ddb1699a10bf698a81c1fad52d50` [source: K41].
2. **A general-purpose public agent was used.** Runs were executed and recorded through a general-purpose public AI agent (Freebuff Desktop, Buffy) operating on shell commands, scripts, and files. The agent did not run STAR, salmon, featureCounts, R, or Rscript for this work; the ENCODE STAR BAM was read only as an existing reference.
3. **Unknowns are left empty.** No value is inferred, interpolated, or copied from a similar run. Where a thermal monitor and a stage JSON disagree (for example, 59.0 °C hardware summary vs 56.9 °C stage stats for ENCODE alignment; 84.4 vs 84.5 °C for SEQC alignment; 93.5 °C monitor vs 88.9 °C hardware CSV for the aborted SEQC quantification attempt), both values are reported with their sources.
4. **Evidence copies and hashes.** The evidence folder `40-evidence/RNA-SEQ-GPU-ENCODE-SEQC-20261223/` holds the ENCODE comparison, SEQC site-support comparison, recall audit, int64 patch records, and SHA-256 manifests. Run summaries and TSVs remain in the run directories on `<DATA_ROOT>/AIOS_DATA/portfolio/runs/`.
5. **Reproducibility checks.** Output hashes were compared across C3b/C3c (count TSV), C++/Rust parser arrays, Rust loader cache fingerprints, and four c4e isoform runs (three consecutive + one pause/resume). Summary JSON timestamps and timing fields differ between runs; count TSVs were byte-identical where stated.
6. **No external tool reruns.** The ENCODE STAR BAM (`ENCFF796MMH.bam`) and the SEQC Bioconductor support tables were read-only inputs. No new STAR, salmon, featureCounts, R, or Rscript execution was completed; the single SEQC STAR attempt (2026-12-22 to 2026-12-23) failed before genome loading and produced no comparison (Limitations item 2).

---

## Source file key

All numeric claims in this preprint are tied to one of the following files or host checks:

- **K1** `<REPO_ROOT>/70-docs/RNA-SEQ-LAPTOP-GPU-KNOWHOW-20261222.md`
- **K2** `<REPO_ROOT>/70-docs/RESEARCH-ASSET-INVENTORY-20261222.md`
- **K3** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_real_seqc_srr897408_gpugzip_align_bam4_resume/run_stats.json`
- **K4** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_real_seqc_srr897408_gpugzip_align_bam4_resume/run.log`
- **K5** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_real_seqc_srr897408_gpugzip_align_bam4_resume/hw.summary.txt`
- **K6** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_real_seqc_srr897408_gpugzip_align_bam4_resume/bam_flagstat.txt`
- **K7** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_real_seqc_srr897408_gpugzip_align_bam4_resume/bam4_manifest.json`
- **K8** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_real_seqc_srr897408_gpugzip_align_bam4_resume/junction_classification_summary.json`
- **K9** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_real_seqc_srr897408_gpugzip_align_bam4_resume/junction_classification_hw.summary.txt`
- **K10** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_real_seqc_srr897408_gpugzip_align_bam4_resume/gene_counts_summary.json`
- **K11** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_real_seqc_srr897408_gpugzip_align_bam4_resume/gene_counts_thermal.json`
- **K12** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_real_seqc_srr897408_gpugzip_align_bam4_resume/gene_count_bam_inflate.json`
- **K13** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_real_seqc_srr897408_gpugzip_align_bam4_resume/gene_count_bam_inflate_hw.summary.txt`
- **K14** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_real_seqc_srr897408_gpugzip_align_bam4_resume/gene_count_bam_hw.summary.txt`
- **K15** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_real_seqc_srr897408_gpugzip_align_bam4_resume/rc.txt`
- **K16** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_real_seqc_srr897408_gpugzip_align_bam4_resume/stdout.log`
- **K17** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_real_seqc_srr897408_gpugzip_align_bam4_resume/samtools_version.txt`
- **K18** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_rust_port_20261222/rust_port_comparison.json`
- **K19** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_rust_port_20261222/rust_cache_loader_comparison.json`
- **K20** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_rust_port_20261222/SHA256SUMS.txt`
- **K21** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_seqc_accuracy_20261222/analysis/public_truth_comparison.json`
- **K22** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_seqc_accuracy_20261222/analysis/big_residuals_public_matrix.tsv`
- **K23** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_seqc_accuracy_20261222/standard_star/guard.log`
- **K24** `<REPO_ROOT>/70-docs/RNA-SEQ-GPU-GZIP-REAL-RUN-REPORT-20261222.md`
- **K25** `<REPO_ROOT>/70-docs/RNA-SEQ-GPU-ONLY-REDESIGN-20261222.md`
- **K26** `<DATA_ROOT>/AIOS_DATA/portfolio/scripts/rnaseq_full_gpu/README.md`
- **K27** `<DATA_ROOT>/AIOS_DATA/portfolio/scripts/rnaseq_full_gpu/full_gpu_config_real_seqc_srr897408_gpugzip_realrun.json`
- **K28** Host version check on 2026-12-22: `/opt/rocm/.info/version` = 10.2.0; `/opt/rocm/bin/hipcc --version` = HIP 7.17.0; `uname -r` = 7.3.9-2-cachyos; hostname `workstation`.
- **K29** `<REPO_ROOT>/qa_reports/QA_VCELL_POST_VCC2025_M0_20261104.md` (host model HP ZBook Ultra G1a 14" Mobile Workstation).
- **K30** `<REPO_ROOT>/40-evidence/RNA-SEQ-GPU-ENCODE-SEQC-20261223/README.md`
- **K31** `<REPO_ROOT>/40-evidence/RNA-SEQ-GPU-ENCODE-SEQC-20261223/encode/accuracy_encode_results.json`
- **K32** `<REPO_ROOT>/40-evidence/RNA-SEQ-GPU-ENCODE-SEQC-20261223/encode/sam_validation.json`
- **K33** `<REPO_ROOT>/40-evidence/RNA-SEQ-GPU-ENCODE-SEQC-20261223/encode/config_encode.json`
- **K34** `<REPO_ROOT>/40-evidence/RNA-SEQ-GPU-ENCODE-SEQC-20261223/seqc_site_support/seqc_site_support_results.json`
- **K35** `<REPO_ROOT>/40-evidence/RNA-SEQ-GPU-ENCODE-SEQC-20261223/seqc_recall_audit/recall_audit_results.json`
- **K36** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_encode_ENCSR000AFM_20261222/logs/align_hw.summary.txt`
- **K37** `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_isoform_c4d_gpu_20261222/det_c4e/DETERMINISM_SUMMARY.json`
- **K38** `<REPO_ROOT>/40-evidence/RNA-SEQ-GPU-ENCODE-SEQC-20261223/encode/isoform_counts_c4d_summary.json`
- **K39** `<REPO_ROOT>/40-evidence/RNA-SEQ-GPU-ENCODE-SEQC-20261223/int64_patch/build_and_test.txt`
- **K40** `<REPO_ROOT>/40-evidence/RNA-SEQ-GPU-ENCODE-SEQC-20261223/encode/run_outputs_sha256.txt`
- **K41** `<REPO_ROOT>/40-evidence/RNA-SEQ-GPU-ENCODE-SEQC-20261223/encode_gene_corr/gene_corr_results.json`
- **K42** `<REPO_ROOT>/40-evidence/RNA-SEQ-GPU-ENCODE-SEQC-20261223/encode/gene_counts_c3c_summary.json`
- **K43** `<REPO_ROOT>/40-evidence/RNA-SEQ-GPU-DEG-REPRO-20261223/README.md`
- **K44** `<REPO_ROOT>/40-evidence/RNA-SEQ-GPU-DEG-REPRO-20261223/report.json`
- **K45** `<REPO_ROOT>/40-evidence/RNA-SEQ-GPU-DEG-REPRO-20261223/t3fix_20261223/README.md`
- **K46** `<REPO_ROOT>/40-evidence/RNA-SEQ-GPU-DEG-REPRO-20261223/t3fix_20261223/report.json`
- **Figure 1** `<REPO_ROOT>/70-docs/preprint/figures/mapping-methods.png` (PNG, 1560 × 1210, SHA-256 `ca25634dfb077545e02c8a3bc59d5a3b08c9b5530904c18fedf55cc2c4823461`)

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
