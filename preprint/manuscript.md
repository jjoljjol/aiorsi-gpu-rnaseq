# From GPU completion to analysis kernels: restructuring a single-laptop RNA-seq pipeline around an alignment kernel

**Author:** Jongbong Park (ORCID: 0000-0002-3518-3711)
**Affiliation:** DaNAgreen, Seoul, Republic of Korea
**Corresponding author:** Jongbong Park (jbpark1121@danagreenbio.com)
**Status:** Preprint, not peer-reviewed.

---

## Abstract

**Background.** We use a laptop as a portable analysis machine: an HP ZBook Ultra G1a (AMD Ryzen AI Max+ Pro 395, 128 GB RAM, integrated Radeon 8060S) running CachyOS, a general-purpose Linux distribution (kernel 7.3.9-2-cachyos). Analysis tools built and run on it as they would be on a server drove the CPU into thermal runaway; a STAR genomeGenerate run took Tctl to 100.4 °C. To keep the machine usable we moved the whole analysis line to the integrated GPU. That removed the thermal wall and left a different bottleneck: checkpoints in the middle of the pipeline, data read again after it had already been brought in, and waits at batch boundaries. Rebuilding the CPU hot paths in Rust did not remove it either. The analysis ran, but it did not use the machine: mean GPU utilisation during alignment was about 11%, with concordance to public references on SEQC/MAQC-III UHRR SRR897408 and ENCODE ENCSR000AFM replicate 1 (§2). Large omics analyses on a machine like this need kernels built for the analysis, not tools ported onto it. **Contribution.** We therefore built a family of domain kernels and registered them into one thin base channel. The channel handles scheduling, streaming I/O, launch-duration and thermal guards, and provenance. This paper covers one member of the family, the alignment kernel (align-search), its optimisation, and its measured results. It was rebuilt to checkpoint at the back (synchronise once, where results are consumed), keep state resident instead of re-reading it (bring data in once, compute on it for longer), and bound batches by launch duration as well as memory. **Results.** On a synthetic control (100,000 pairs) the output did not change during optimisation: mapped 199,968 reads, spliced 199,260, hit-dump SHA-256 identical at every step. K3 fell from a median of 750.2 ms (build91) to 324.3–324.8 ms (range across n=3, build114). Operational wall time was 4.2283 s (median, duration-capped batches). The residual mapped-count gap of 12 against the baseline implementation is a classified disagreement of 28 reads, not a measured accuracy loss, and a mate-guided CPU rescue stage closed the mapped count to 200,000/200,000 reads on the synthetic control. On ENCODE (12,273,699 pairs), the kernel alone at grade 0 (build114, an experiment build; the registered variant remains build78, lib `a4c72d4d…`) completed the full dataset in 1,398.2 s (8,778 pairs/s; the earlier monolithic pipeline: 1,536 pairs/s with pacing included, a descriptive ratio of about 5.7× under changed conditions, not a controlled A/B), peaking at 75.5 °C with no fault (n=1). Its mapped rate was 65.37% of reads, against 84.02% for the earlier monolithic full pipeline on the same denominator. That is a decrease of 18.64 percentage points for the kernel alone at grade 0. With the optional grade-2 bidirectional rescue applied to the full dataset (n=1), mapped rose to 17,757,327 reads (72.34%, +6.97 percentage points over grade 0) in 1,633.4 s (7,514 pairs/s), peaking at 67.5 °C; the residual decrease against the monolithic pipeline is then 11.68 percentage points. We report both decreases next to the speed because neither run is yet rejoined to the full candidate pipeline, and mate-guided rescue has not been combined with either on ENCODE. **Limitations.** Mapped counts are not alignment accuracy; real-data accuracy of the kernel stage is not yet judged, gene/isoform concordance of the monolithic pipeline (§2) must not be assumed to carry over to the kernel stage, and throughput remains more than 15× below server aligners such as STAR. The claim is narrower. On the synthetic control the output was byte-identical, so the kernel reached the same alignment verdicts faster. On ENCODE both runs completed without a fault, but neither was the same analysis — kernel alone, mapped rate lower even with grade-2 rescue — so we make no same-analysis-faster claim for real data.

**Keywords:** RNA-seq; analysis kernel; GPU; iGPU; ROCm; kernel registry; behaviour-preserving optimisation; thermal control; SEQC/MAQC-III; ENCODE

---

## 1. Introduction: a portable analysis machine, and why it needed kernels

### 1.1 From a general-purpose laptop to an analysis machine

Benchtop short-read RNA-seq data are usually analysed on servers or clusters. That is a problem when data cannot leave the site, the network is poor, or local compute is small. We instead use a laptop as a portable analysis machine: an HP ZBook Ultra G1a (AMD Ryzen AI Max+ Pro 395, 32 threads, 128 GB RAM, integrated Radeon 8060S, native gfx1151, ROCm/HIP 7.17 [LOG]) running CachyOS, a general-purpose Linux distribution (kernel 7.3.9-2-cachyos). "Portable" meant, and still means, a single-laptop configuration with mains or USB-C PD power assumed; battery runtime and network isolation were not measured.

The first attempt was the obvious one: build the analysis tools on the machine and run them as on a server. The CPU overheated. A STAR 2.7.11b genomeGenerate run (hg19 + GENCODE v19, 8 threads, container) drove Tctl from 56.5 °C to 99.0 °C within about 5 s and peaked at 100.4 °C before being stopped above the 95 °C limit. Sustained CPU computation on this machine is thermally infeasible; later CPU-assisted stages still reached 92.4–93.1 °C (§2.2).

To minimise that, the whole analysis line was moved to the integrated GPU and paced in short bursts (§2). The thermal wall came down: the resulting GPU-first FASTQ-to-gene/isoform-count path completed on SEQC SRR897408 (alignment 3,644.133 s, 91.39% of 8,980,766 reads mapped, gene log2 Pearson 0.949 against GSE47774 and Spearman 0.796 against RT-PCR) and on ENCODE ENCSR000AFM replicate 1 (alignment 7,988.45 s including pacing, peak Tctl 59.0 °C, gene log2 Pearson 0.9520 and junction agreement F1 0.8800/0.9117 against the published STAR BAM at support ≥1/≥5). But a bottleneck remained, and it was not arithmetic: candidate generation, synchronisation and host-side waiting set the wall time.

Rebuilding the CPU hot paths in Rust — the BAM parser, the loader, and the CPU reference and rescue stages (`cpu-rust-align-ref` [LOG]) — cut their cost and kept outputs identical (§2.2), but it did not fix that bottleneck. The analysis was possible; the machine was not being used. Mean GPU utilisation during alignment was 11.20% on SEQC and 11.03% on ENCODE. Completing at 11% utilisation proves completion. It does not make an analysis system.

That is the point at which the need became clear. Large omics analyses on a portable machine cannot be carried by general-purpose tools moved onto a GPU, in any build language. They need kernels cut for the analysis itself — its compute pattern, its precision, its heat — with the shared machinery (scheduling, streaming, guards, provenance) held in one place. The rest of this paper follows that recognition: the kernel work (§1.2, §3), its optimisation (§3.2–3.3), the measurements (§3.4), the results (§4), and the tasks that remain (§5–§7).

The distinction matters, because both are called kernels. Table 1 contrasts the general-purpose OS kernel the machine shipped with against the analysis kernel layer built for this work. The OS kernel schedules processes fairly; by itself it does not express that a GPU launch is also starving the display, that a batch must end before a thermal guard trips, or that an alignment verdict must be reproducible bit for bit. Those are analysis contracts, and they are what the layer below enforces.

| Aspect | CachyOS kernel (general-purpose OS kernel) | Analysis kernel layer (this work) |
|---|---|---|
| Purpose | Run many unrelated programs fairly and responsively on one machine | Run one class of analysis to completion, reproducibly, inside a thermal envelope |
| Scheduling unit | Processes and threads; fairness and responsiveness first | Batches of analysis items (read pairs, trajectories, candidates); completion and verdict identity first |
| Thermal management | Generic CPU frequency/power policy; fan behaviour not visible to Linux on this machine | Explicit guard in the base channel (pause 85 °C / resume 80 °C / kill 95 °C); heat characteristics declared per kernel |
| Batch / launch control | None: launch size is the application's problem | Two caps — memory and launch duration (align-search default 15,000 pairs) — because the compute GPU is also the display GPU |
| Data movement | Page cache and copies, optimised for general I/O | Bring data in once, keep state resident, stream only what moves; checkpoint once, at the back |
| Precision contract | None: arithmetic is whatever the program does | Declared per kernel (pattern, precision, heat); same input, same result, apart from contract-declared tolerance; absolute offsets 64-bit end to end |
| Provenance | Process accounting at most | Registry with version gates, per-build hashes, measurement log, fail-closed guards |
| Failure handling | Kill the process; the system survives | Classify the failure, keep it in the record, fix the contract (duration guard, width audit) so the class cannot recur silently |

*Table 1. The general-purpose OS kernel (CachyOS, kernel 7.3.9-2-cachyos) against the analysis kernel layer built in this work. The OS kernel remains underneath; the analysis layer adds the contracts a general-purpose scheduler cannot express.*

### 1.2 The kernel work: a family of kernels; this paper is about one of them

We stopped tuning the monolith. The compute core was rebuilt as a family of domain kernels registered into one thin base channel. The channel owns what every analysis shares: batch scheduling, streaming I/O, launch-duration and thermal guards, a registry with version gates, and a provenance ledger. A domain kernel declares its contract (pattern, precision, heat characteristics) and does not bypass the channel. Kernels are cut by compute pattern, not by pipeline: sequential ODE integration (CiPA cardiac-safety simulation), ODE-network integration (virtual cell), batched scoring (peptide candidates), dense inference, and seed–chain–extend alignment search each became a registered kernel with its own measurements (Figure 1). Same pattern, same kernel; a new kernel only for a new pattern.

This paper is about one member of that family: **align-search**, the alignment kernel. The others appear as registry state with one representative measurement each (Figure 1b); they are not the subject here. The question is the one the monolithic pipeline left open. Take GPU work that already completes, restructure it around an analysis kernel, and measure speed, stability, thermal headroom and mapped rate on the same machine and the same ENCODE dataset. What changes?

### 1.3 Claim discipline

The numbers below follow three rules. Speed is a kernel effect under stated conditions; where conditions changed it is not presented as a controlled A/B, and it is not a contest with server aligners. Mapped counts are counts, not accuracy, and where accuracy has not been judged we say so. Decreases sit next to gains. The kernel-only mapped rate on ENCODE is below the earlier monolithic full pipeline, and that is part of the result. Monolithic-pipeline results are reported in §2; kernel numbers come from the measurement log `KERNEL-MEASUREMENTS-20261225.md` [LOG, with build], which keeps per-build hashes, medians and the reasons builds were rejected or left neutral. A number with no recorded basis does not appear.

![Figure 1](figures/fig1.svg)
*Figure 1. A family of domain kernels registered into one thin base channel. (a) The base channel owns scheduling, streaming I/O, launch-duration and thermal guards (85/80/95 °C; batch cap 15,000 pairs for align-search), and provenance; domain kernels declare their contract and never bypass the channel. (b) Registered kernels by compute pattern, one representative measurement each: ode-integrate 124.19 s → 61.03 s (2.04×) [LOG], ode-grn-integrate 8,174 trajectories/s (dim32, chunked) [LOG], score-batch 95.7M candidates/s with exact top-k agreement [LOG], dense-infer registered, and align-search (highlighted; registered library `a4c72d4d…`, builds 93–114 experiment builds) at 8,778 pairs/s on ENCODE with peak 75.5 °C [LOG build114]. This paper concerns align-search only; other rows are registry state, each measured once under its own recorded conditions [LOG], not under a common benchmark.*

---

## 2. The GPU analysis line before kernels: the monolithic pipeline baseline

This section reports the earlier monolithic pipeline — the first stage of this work — in full: its structure, its measured behaviour on SEQC and ENCODE, its concordance with public references, and its limits. It is the baseline against which the kernel restructuring in §3–§4 is measured.

### 2.1 Methods in outline

The monolithic path ran from paired FASTQ to gene and isoform counts without calling an external aligner at runtime. Its structure, stage by stage, was as follows. Compression integrity was checked on the GPU: BGZF inflate with CRC and SHA-256 verification, so that a corrupted input could not silently enter the analysis. Alignment seeded candidates on the GPU from the full read — adapters and linkers still attached, unaligned ends soft-clipped after mapping — combined candidate exon and junction placements, and extended candidates with a GPU pairwise-alignment core (GASAL2-HIP [4]) in a two-pass workflow in which junctions found in the first pass informed the second. Adapter handling was a design feature, not a validated mechanism: ENCODE ENCSR000AFM is a total-RNA library (RNA size >200 nt), adapter content was not independently measured, and no pre-trimming or spike-in comparison was run. Junctions were classified on the GPU against GENCODE v19 [3] into three classes — annotated (exact annotated-intron match), gene-span-contained unannotated, and unannotated. Gene-level counting assigned each primary mapped read to at most one gene under the library's strandedness, excluding ambiguous multi-gene reads; isoform-level counting distributed reads over annotated transcripts. CPU retained file I/O, BAM parsing, BAM sort/index (`samtools` 1.20 in Docker [7]), and orchestration. This paper reports the principles, structure and measured behaviour of that pipeline; the gate thresholds, scoring parameters and candidate-generation details that would make it reproducible are implementation know-how and are not given here.

Datasets: SEQC/MAQC-III UHRR sample A replicate 1, SRR897408 [1], paired-end 2×101 bp, 4,490,383 pairs (8,980,766 reads); ENCODE ENCSR000AFM replicate 1 [9], paired-end 2×101 bp, 12,273,699 pairs (24,547,398 reads), reverse-stranded library. Reference hg19 with GENCODE v19 for both. The published ENCODE STAR BAM (`ENCFF796MMH.bam`), an ENCODE data file [9] produced with STAR [5], was read only as a reference comparator; STAR was not newly run at any stage of this work. Hardware: HP ZBook Ultra G1a, AMD Ryzen AI Max+ PRO 395, integrated Radeon 8060S; the monolithic-pipeline runs used the gfx1150 target with `HSA_OVERRIDE_GFX_VERSION=11.5.0`, whereas the kernel builds in §3 target the native gfx1151 (gfx1150 kernel builds produce wrong numbers and must not be used [LOG]). Execution was paced in short bursts under thermal guards throughout; the pacing is part of every wall time reported for this pipeline, and the burst/rest counts are given with the results.

Accuracy was judged against public references, not against a truth set of our own. For SEQC, gene counts were compared with the public GSE47774 count matrix and the GSE56457 RT-PCR measurements, and junction calls with the SEQC site-level support tables, with a depth model to separate single-lane depth from method behaviour. For ENCODE, the same counting path was applied to our BAM and to the published STAR BAM, so that gene, isoform and junction agreement are comparisons of alignments under one counter. Determinism was checked by output hashes across repeated runs. Where a comparison mixes definitions or count units, the text says so at the number.

### 2.2 Results of the monolithic pipeline

#### SEQC end-to-end run

One full path completed with exit code 0: FASTQ QC → GPU BGZF inflate → alignment (`out.sam`, `junctions.tsv`) → SAM validation and BAM conversion (`out.sorted.bam`, `out.sorted.bam.bai`) → GPU junction 3-class classification → GPU gene-level quantification (`gene_counts.tsv`). Key settings are summarized in Table 7, accuracy metrics in Table 8, temperature/timing in Table 9, and all validation comparisons in Table 6.

#### Alignment (SEQC)

Of 8,980,766 reads (4,490,383 pairs), 8,207,853 reads (91.39%) mapped. At pair level, 4,200,556 pairs (93.55%) had at least one mapped mate, and 4,007,297 pairs had both mates mapped. `samtools flagstat` reported 7,069,904 properly paired reads (78.72% of all reads; 86.14% of mapped reads), 8,014,594 reads with both itself and mate mapped, 193,259 singletons (2.15%), and 838,778 reads (651,144 with MAPQ ≥5) with a mate on a different chromosome. There were 1,843,535 spliced reads (CIGAR `N`) and 109,224 reads with two or more junctions. The aligner produced 156,986 unique junctions, and the sum of per-junction support values (`total_support`) was 1,954,431. Alignment wall time was 3,644.133 s; the largest components were seed-candidate processing (1,715.792 s), candidate GPU work (1,074.664 s), SAM writing (135.614 s), and GPU extension (32.903 s). Peak RSS was 8,533 MiB.

#### Throughput and GPU utilization

Alignment throughput was **1,232 read pairs/s** on SEQC (4,490,383 pairs / 3,644.133 s) and **1,536 read pairs/s** on ENCODE (12,273,699 pairs / 7,988.446 s). Both rates include pacing and burst rests: SEQC wall time included 1,910 burst rests totaling 2,872.720 s (78.8% of the 3,644.133 s wall time) and 18 pace waits totaling 347.536 s; ENCODE wall time included 3,116 burst rests totaling 4,689.241 s (58.7% of the 7,988.446 s wall time) and 11 pace waits totaling 110.864 s. These are end-to-end alignment-stage rates for this in-house aligner on one laptop, not a head-to-head speed comparison with STAR. Mean GPU-use was **11.20% (max 86%)** on SEQC and **11.03% (max 60%)** on ENCODE (`rocm-smi` sampling, configured 0.25 s, effective row cadence about 0.58 s). The low mean GPU-use shows that the alignment stage was largely CPU/host-bound (candidate generation, I/O, and orchestration); it is not evidence of efficient GPU saturation. The recorded ENCODE alignment time components leave a residual of about 2,742 s that is not itemized in the records.

#### Junction classification (SEQC)

Of 156,986 SEQC junction rows, 141,834 (90.35%) matched an annotated GENCODE v19 intron, 8,659 (5.52%) were gene-span-contained unannotated by the gene-span rule, and 6,493 (4.14%) were unannotated (row basis). On a unique-coordinate basis (156,982 unique coordinates; four coordinates occur on both strands), 141,830 coordinates were annotated. The 4-row difference between 141,834 rows and 141,830 coordinates is due to those four duplicated coordinates, all of which are annotated on both strands. Most gene-span-contained unannotated (6,373/8,659; 73.60%) and unannotated (5,262/6,493; 81.04%) junctions had support of 1 read, whereas 47,642 annotated junctions (33.59% of annotated) had support ≥10. Annotated junctions accounted for 1,925,922 of the 1,954,431 total support sum (98.54%); gene-span-contained unannotated and unannotated contributed 14,138 (0.72%) and 14,371 (0.74%), respectively. The classification stage ran in 0.802 s GPU time (wall 4.362 s; guard wall 7.0 s), with 0.0378 GB peak VRAM and peak Tctl 80.8 °C.

#### Gene-level quantification (SEQC)

The BAM contained 8,980,766 records: 8,207,853 primary mapped reads (4,091,592 read 1; 4,116,261 read 2), 772,913 unmapped reads, and 0 secondary, supplementary, duplicate, or QC-fail records. Of the 8,207,853 primary mapped reads, 6,716,133 (81.83%) were assigned to exactly one gene, 424,306 (5.17%) overlapped more than one gene and were excluded as ambiguous, and 1,067,414 (13.00%) had no exon overlap. As a fraction of all 8,980,766 reads, 6,716,133 (74.78%) were assigned. Detected genes (count > 0) were 26,291 of 57,820; total assigned count was 6,716,133; median count among detected genes was 47 and maximum gene count was 109,776. Mitochondrial genes (37 genes) received 507,146 assigned reads (7.55% of assigned; 5.65% of total), and ribosomal genes (`RPL`/`RPS`; 929 genes, 431 detected) received 339,889 assigned reads (5.06% of assigned; 3.78% of total).

Strandedness inference gave same-strand fractions of 0.499082 for read 1 (1,671,274 of 3,348,695 assigned read 1 alignments) and 0.492048 for read 2 (1,656,941 of 3,367,438), consistent with an unstranded library; unstranded counting (`s=0` equivalent) was used.

GPU stage 2 ran in 4.429 s (wall 21.427 s; guard-recorded stage wall 24.0 s) with 1.9277 GB peak VRAM and peak Tctl 93.1 °C. The output `gene_counts.tsv` was 1,998,186 B with SHA-256 `942520b71a0f80fef85e9b4ac314f4d4af835f1cbea53c5c92e4190cedfef1bd`. A previous attempt was stopped by the rise-rate guard at a monitor-log peak of 93.5 °C (rc 143, no output).

The BAM stage output `out.sorted.bam` was 650,423,262 B (SHA-256 `47febe4fbabc1d94dc754012acd5758e3e30f8d096fe93b45335d72e4907ce12`) and `out.sorted.bam.bai` was 2,448,840 B (SHA-256 `0a4afdbaa75fdc868b9110162d874ad18a4a9d3190724f2f569701f2b802e56e`). `samtools view -c`, `flagstat`, and `idxstats` matched the SAM counts (8,980,766 total; 8,207,853 mapped; 93 contig rows). BAM records were an exact multiset match to the repaired SAM; 8,980,765 of 8,980,766 records were sort-only identical to the original SAM, and one record had the documented CIGAR repair.

#### Concordance with public SEQC references

After mapping to gene symbols, 20,718 symbols were shared between the GPU output and GSE47774. On log2 raw counts, Pearson correlation was 0.949 across all shared symbols (n = 20,718), 0.888 for genes with counts ≥10 in both (n = 13,260), and 0.850 for counts ≥50 in both (n = 10,508); Spearman correlations were 0.944, 0.886, and 0.841, respectively. On log2 CPM, Pearson correlations were 0.943, 0.888, and 0.850 for the same three sets. The comparisons mix count units: the GPU output is read-level (6,716,133 assigned reads), whereas the public GSE47774 matrix is transcript-level (9,723,200 total; 9,246,502 mapped to 23,090 gene symbols; 126,527 ERCC). Against GSE56457 RT-PCR, log2 CPM versus −Ct gave Pearson 0.593 and Spearman 0.796 across 14,966 matched positive genes (Spearman 0.800 for 14,823 genes with Ct ≤35).

Stratification by RefSeq isoform count showed higher agreement for single-isoform genes (n = 4,188 with counts ≥10; log2 CPM Pearson 0.952, Spearman 0.952) than for multi-isoform genes (n = 9,072; Pearson 0.876, Spearman 0.870). Large gene-level residuals included both directions, for example EDARADD (GPU 59 vs public 12,050; log2 CPM difference −6.99; 2 RefSeq isoforms), ATXN3 (116 vs 3,086; −4.12; 31 isoforms), RPL13AP5 (7,662 vs 364; +4.89; 1 isoform), RPS18 (4,439 vs 470; +3.75), and VEGFA (1,791 vs 23,886; −3.20; 20 isoforms). To classify the largest residuals, we inspected refFlat transcript multiplicity, duplicate refFlat accessions, and GENCODE v19 gene-span overlaps (Table 2). None of these observations establishes causality: per-gene counts of ambiguous-excluded reads were not retained, and the public matrix is transcript-level, so summing transcript rows multiplies reads shared by isoforms. For example, EDARADD public 12,050 equals 2 × 6,025 across two refFlat transcripts, and VEGFA public 23,886 is a sum over 18 transcript rows (about 1,327 each). Using the available evidence, residuals fall into four groups: reference/symbol mapping duplication (RPS18 NM_022551 appears on chr6 and alt haplotypes, all under the same symbol), overlapping-gene ambiguous-exclusion candidates, annotation/count-unit differences (multi-isoform public sums), and other/unresolved cases where no per-gene ambiguous count or matched read-level truth was available.

**Table 2. Classification of the largest SEQC GSE47774 residuals (GPU read-level counts vs public transcript-level matrix).**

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

#### ENCODE ENCSR000AFM rep1: GPU path versus published STAR BAM

**Mapping.** Of 24,547,398 reads, the GPU path mapped 20,623,674 primary reads (84.02%); the published STAR BAM contained 18,162,400 primary mapped reads (73.99%) and 19,514,298 mapped reads (75.35% of 25,899,296 total records) including 1,351,898 secondary records. Both percentages, 84.02% and 73.99%, use the same definition: primary mapped reads divided by 24,547,398 primary reads. The higher GPU mapped count does not demonstrate higher sensitivity; the read-category decomposition is shown below.

**Table 3. ENCODE read-category decomposition (unstranded counting; same counting path on both BAMs).**

| Category | GPU | STAR BAM | Difference |
|---|---:|---:|---:|
| Primary mapped | 20,623,674 | 18,162,400 | +2,461,274 |
| Assigned unique gene | 11,913,309 | 11,909,970 | +3,339 |
| Ambiguous multi-gene | 374,358 | 385,685 | −11,327 |
| No exon overlap | 8,336,007 | 5,866,745 | +2,469,262 |
| Primary unmapped | 3,923,724 | 6,384,998 | −2,461,274 |
| Secondary records | 0 | 1,351,898 | −1,351,898 |

**Table 3 footnote:** This decomposition uses unstranded counting, so the assigned, ambiguous multi-gene, and no-exon-overlap rows sum exactly to primary mapped reads for both BAMs (GPU: 11,913,309 + 374,358 + 8,336,007 = 20,623,674; STAR: 11,909,970 + 385,685 + 5,866,745 = 18,162,400). Under the canonical reverse-stranded counting, assigned unique-gene totals were 12,044,619 (GPU) versus 12,057,714 (STAR), a ratio of 0.99891 (13,095 fewer assigned reads in the GPU BAM); the reverse-stranded recount did not re-derive the ambiguous/no-exon-overlap split.

The primary-mapped totals are 20,623,674 (GPU) and 18,162,400 (STAR). The extra mapped reads were concentrated in no-exon-overlap reads (+2,469,262; unstranded decomposition), while ambiguous multi-gene reads decreased by 11,327. Under reverse-stranded counting, assigned totals were 12,044,619 vs 12,057,714 (ratio 0.99891), and uniquely assigned reads were 13,095 lower in the GPU BAM. STAR `unknown_chrom_primary_mapped=159,192` is recorded as a separate field; it is not an additional category in the sum check, but its detailed attribution is not recorded. Properly paired reads were 17,915,892 (72.98% of total; 86.87% of mapped) for the GPU path; STAR reported 18,162,400 properly paired primary reads. Both-mates-mapped reads were 20,285,634 for the GPU path versus 18,162,400 for STAR, with 338,040 GPU singletons and 1,418,271 GPU reads whose mate mapped to a different chromosome. The ENCODE alignment ran in 7,988.45 s (2 h 13 min) with peak Tctl 59.0 °C, peak edge 56.0 °C, peak VRAM 6.47 GB, mean GPU use 11.03% (max 60.00%), and zero internal guard pauses or kills (11 pacing waits). Library metadata describe ENCODE ENCSR000AFM as reverse-stranded, and the read-strand check gave read 1 same-strand 0.00585 and read 2 same-strand 0.99303 (STAR 0.00564 / 0.99413), which matches a reverse-stranded library. ENCODE gene and isoform counts use reverse-stranded counting (read 1 antisense / read 2 sense to the gene strand); the counting summary records the strand check as `inferred: stranded_or_other`. For SAM validation, 24,547,398 records were checked and 5 CIGAR query-length mismatches were repaired in the derived `out.repaired.sam`; errors were 0.

**Junctions.** Junction matching used exact `(chrom, 1-based intron_start, intron_end, strand)` agreement with no base-pair tolerance; the support threshold was applied to each call set's own support (GPU calls by GPU support, STAR calls by STAR support). At GPU support ≥1, the GPU path made 118,713 junction calls and STAR 112,473; true positives were 101,717, giving precision 0.8568, recall 0.9044, and F1 0.8800. At support ≥5, calls were 71,727 (GPU) and 74,254 (STAR), with 66,548 true positives, precision 0.9278, recall 0.8962, and F1 0.9117. F1 here is an **agreement metric against the STAR BAM**, not a truth-set F1. Support-weighted precision/recall were 0.9646/0.9799 at ≥1 and 0.9652/0.9623 at ≥5.

**Table 4. ENCODE junction agreement against STAR (exact coordinate + strand match).**

| Threshold | GPU calls | STAR calls | TP | FP (GPU-only) | FN (STAR-only) | Precision | Recall | F1 (agreement) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ≥1 | 118,713 | 112,473 | 101,717 | 16,996 | 10,756 | 0.8568 | 0.9044 | 0.8800 |
| ≥3 | 86,006 | 87,848 | 79,175 | 6,831 | 8,673 | 0.9206 | 0.9013 | 0.9108 |
| ≥5 | 71,727 | 74,254 | 66,548 | 5,179 | 7,706 | 0.9278 | 0.8962 | 0.9117 |
| ≥10 | 51,016 | 53,520 | 47,523 | 3,493 | 5,997 | 0.9315 | 0.8879 | 0.9092 |
| ≥20 | 30,247 | 32,377 | 28,197 | 2,050 | 4,180 | 0.9322 | 0.8709 | 0.9005 |

Coordinate-only comparison (strand ignored) at ≥1 gave TP 101,764, precision 0.8572, recall 0.9061, and F1 0.8810. **Minimum overhang is not recorded:** the published STAR BAM header/logs do not include STAR run arguments, and GPU junction counting has no separate minimum-overhang parameter; these cannot be equated to STAR minimum overhang. At support ≥1, the GPU three-class split was annotated 101,987 (85.91%), gene-span-contained unannotated 5,809 (4.9%), and unannotated 10,917 (9.2%); STAR was 106,203 / 4,978 / 1,292. For shared junctions, class agreement including strand was 100% and agreement at coordinate level was 99.88%. Of the 10,917 unannotated ENCODE junction calls, 5,843 (53.52%) had support of 1 read, 1,330 (12.18%) support of 2, 2,597 (23.79%) support ≥5, and 1,479 (13.55%) support ≥10; all 10,917 were canonical GT-AG, which reflects the caller's de novo search constraints rather than absence of non-canonical motifs genome-wide. Together they accounted for 136,783 of 4,810,387 total junction support (2.84%), so the excess over STAR is concentrated in call count rather than read mass, although the ≥10 subset (117,001 support) is not negligible and requires orthogonal validation.

**Gene and isoform counts.** ENCODE counts use reverse-stranded counting (read 1 antisense / read 2 sense to the gene strand; library metadata reverse-stranded). Total assigned reads were 12,044,619 for the GPU path and 12,057,714 for STAR, a ratio of 0.99891; detected genes (>0) were 20,893 versus 17,936 across 57,820 shared genes. Gene log2 raw Pearson correlation was 0.9520 across all shared genes (n = 57,820, including 36,776 double-zero genes; Spearman 0.9233); restricted to union-detected genes (n = 21,044, double-zero excluded), Pearson was 0.873 and Spearman 0.899, 0.9682 at counts ≥10 in both (n = 14,727; Spearman 0.9697), and 0.9740 at counts ≥50 in both (n = 11,233; Spearman 0.9757). Isoform counting covered 196,520 shared transcripts: 62,239 detected (>0) for the GPU path versus 58,723 for STAR; log2 Pearson was 0.9445 across all transcripts (Spearman 0.9081), 0.9597 at counts ≥10 (n = 27,892; Spearman 0.9552), and 0.9621 at counts ≥50 (n = 15,005; Spearman 0.9579). Peak Tctl was 70.2 °C (GPU gene), 77.4 °C (STAR gene), 76.8 °C (GPU isoform), and 77.0 °C (STAR isoform). The unstranded comparison is retained in the run records. Figure 2 summarises the ENCODE read-category decomposition, junction agreement, count concordance, and junction classes.

![Figure 2. ENCODE ENCSR000AFM rep1 agreement with the published STAR BAM.](figures/fig-mono-encode.png)

**Figure 2. ENCODE ENCSR000AFM rep1 agreement with the published STAR BAM.** (A) Read-category decomposition under unstranded counting, the only basis on which the three categories sum to primary mapped reads (GPU 20,623,674; STAR 18,162,400). Assigned unique-gene reads are nearly identical (11,913,309 vs 11,909,970), while the GPU path's additional mapped reads are concentrated in the no-exon-overlap category (+2,469,262). Under reverse-stranded counting, assigned reads were 12,044,619 (GPU) vs 12,057,714 (STAR), ratio 0.99891. (B) Junction precision, recall and F1 against STAR junction calls by support threshold; F1 is an agreement metric against the STAR BAM, not a truth-set F1. (C) Gene and isoform log2(count+1) Pearson correlation under reverse-stranded counting at count thresholds applied to both BAMs. (D) Junction three-class split at support ≥1; the GPU path calls more unannotated junctions than STAR (10,917, 9.2%, vs 1,292, 1.1%), which require orthogonal validation and are not evidence of novel isoforms.

#### SEQC site-level junction support and recall decomposition

The SEQC GPU output had 156,986 junction rows (156,982 unique coordinates; four coordinates appeared on both strands). Against the ILM MAY site sample A support table (566,100 junctions; 144,360 matched coordinates), comparison used coordinate keys `(chrom, 1-based intron_start, intron_end)` with exact match after converting `Location1+1` to `intron_start` (strand aggregated); this is a **support-table comparison, not experimental truth**. At support ≥1, 91.96% of GPU called coordinates were present in MAY_A, giving a precision proxy of 0.9196 (F1 0.3993).

**Table 5. SEQC ILM MAY_A coordinate-level support comparison.**

| GPU support threshold | GPU calls | Matched calls | Precision proxy | Recall |
|---|---:|---:|---:|---:|
| ≥1 | 156,982 | 144,360 | 0.9196 | 0.2550 |
| ≥5 | 78,273 | 76,696 | 0.9799 | 0.1355 |
| ≥10 | 47,829 | 46,999 | 0.9826 | 0.0830 |

The GPU support distribution over all 156,982 coordinates was ≥1: 156,982; ≥3: 100,974; ≥5: 78,273; ≥10: 47,829; ≥20: 23,091. Against all six SEQC sites (sample A), 89.56% of GPU calls (140,596 of 156,982) were supported by all six sites; the GPU recovered 47.08% (140,596 of 298,639) of junctions supported by all six sites. Recall against the site-pooled MAY_A table was 25.50% at support ≥1; because the GPU input is MAY site sample A **lane L01 only** (4,490,383 pairs) while the site table pools lanes, this recall is a single-lane lower bound, not a fair comparison with site-level depth.

The recall decomposition attributed the low MAY_A recall mainly to depth. Of 566,100 MAY_A junctions, 421,740 (74.50%) were unmatched; of those, 412,331 (97.77% of unmatched; 72.84% of the reference) had site support S < 125, a range where the single lane has an expected support below one junction read. The depth ratio was `f = gpu_total_support / mayA_total_support = 1,954,431 / 242,808,044 = 0.0080492844`; the effective support threshold was `ceil(1/f) = 125`. Random-lane expectation used the thinning model `1 − exp(−f·S)`, averaged over the MAY_A support distribution. At MAY_A S ≥ 125 (125,193 junctions), the GPU recovered 116,083, giving depth-matched recall 116,083 / 125,193 = **92.7232%** against a random-lane expectation of **94.7012%** (observed/expected 0.9791). **No confidence interval, bootstrap, or statistical test for this difference is recorded**; the 92.72% value is about 1.98 percentage points below the expectation and should not be described as a statistically tested difference. The methodology share was about 0.1% of the reference: 0 reference junctions had a non-canonical motif, 299 were non-genomic/ERCC (0.05%), 20 had a ±1–2 bp boundary shift, and 257 more were explained by ±3–10 bp shifts. On the GPU side, the GT-AG-only convention of the SEQC table excluded 1,634 GPU calls (1.04% of calls) that are non-GT-AG (GC-AG, AT-AC, other); filtering to GT-AG raised the precision proxy from 0.9196 to 0.9293 (+0.97 percentage points). Of the 125,193 depth-detectable junctions, 9,110 were not exactly recovered; 20 of these are explained by ±1–2 bp boundary shifts, leaving 9,090 unexplained high-support missing junctions (1.61% of MAY_A; 7.27% of the 125,193 depth-detectable reference set), with a random-lane expected excess of about 2,476; 8,483 of the 9,090 are present in all 24 site × sample tables and 9,084 in at least 12 tables. The root cause of these high-support misses (for example anchor length or repeats) was not diagnosed in this work. Figure 3A,B summarises the recall decomposition and the support-table precision proxy and recall.

#### CPU hot-path performance

In the quantification helper benchmark, the Rust BAM parser (`bam_parse_rs`) preserved the count TSV SHA-256 (`942520b7…f1bd`; 57,820 rows) with a stage wall time of 3.509 s, GPU 2.091 s, parse 147.8 ms, and peak Tctl 52.0 °C (C3c), compared with the C++ helper (`bam_parse_c3b`) at 3.584 s wall, 2.122 s GPU, 189.3 ms parse, and peak 53.4 °C (C3b). A warm parser benchmark measured 246.937 ms (C++) versus 189.515 ms (Rust), with identical parsed-array SHA-256 (`2e0f5063…f52`). The original guarded C3 run had reported 4.429 s GPU and 21.427 s wall at peak 93.1 °C; the C3b/C3c reruns had different thermal conditions and guard handling, so the wall-time difference is not attributed solely to the parser.

For the aligner loader, C++ total loading was 666.1–704.5 ms across two runs, with exon loading 421.1–426.6 ms and pinning 83.8–97.0 ms. After the Rust FFI loader, total loading was 201.6, 352.2, and 414.1 ms across three runs; exon loading was 78.5–87.3 ms and pinning 82.4–120.6 ms. All seven cache fingerprints were unchanged before and after the port. On a synthetic 100,000-pair human input, the Rust-build aligner produced the same SAM SHA-256 (`27813720c6cbc8149457fa1b79e91b5496daad4b02d0238bade3eab2fefdaabf`) and junction SHA-256 (`d9443e06931c0133b99f89ab72b5179f3efabb7d55605a94c63287090ef64e67`) as the reference, with 199,980 mapped reads (99.99%) in 22.419 s at peak 52.9 °C; after the loader change it ran in 21.88 s at peak 51.5 °C with identical SAM and junction hashes.

#### Thermal behaviour and stage timing (SEQC and ENCODE)

The final SEQC alignment ran for 3,644.133 s with `thermal_pause_count=0`, peak Tctl 84.4 °C in the hardware summary (84.5 °C in the corresponding run record), peak GPU edge 54.0 °C, peak GPU use 86%, mean GPU use 11.20%, peak GPU power 57.7 W, and peak VRAM 5.18 GB. Pacing logged 18 waits totaling 347.536 s and 1,910 burst rests totaling 2,872.720 s. All 6,946 hardware samples were flagged `ok`.

Other SEQC stages had higher transient Tctl: SAM validation reached 92.4 °C with 18 pauses (thermal guard); BAM sort ran in 80.17 s with peak 86.1 °C and 2 pauses; BAM equivalence verification reached 89.2 °C with 13 pauses; BAM SHA-256 reached 78.6 °C with 0 pauses. Gene quantification stage 2 reached 93.1 °C with 5 pause/resume events and 0 critical kills (the first attempt reached 93.5 °C and was aborted by the rise-rate guard), while BAM GPU inflate reached 59.5 °C with 0 pauses. Junction classification peaked at 80.8 °C with 0 pauses.

The ENCODE alignment stayed at 59.0 °C peak Tctl with mean GPU use 11.03% and no pauses or kills over 7,988.45 s; it included 3,116 burst rests totaling 4,689.241 s (58.7% of wall time) and 11 pace waits totaling 110.864 s. The SEQC recall audit (a CPU-side comparison with no GPU stage) peaked at 93.0 °C duty-cycled; two earlier direct runs without duty cycle were stopped at 95.2 °C and 95.4 °C by the 95 °C guard, with no output. Stage timings are listed in Table 9; Figure 3C,D shows peak Tctl by stage and the ENCODE alignment thermal trace.

![Figure 3. SEQC junction support, recall decomposition, and thermal behaviour.](figures/fig-mono-seqc.png)

**Figure 3. SEQC junction support, recall decomposition, and thermal behaviour.** (A) Of 566,100 MAY_A site-table junctions, 412,331 unmatched junctions lie below the single-lane detection depth (site support S<125); of the 125,193 depth-detectable junctions (S≥125), the single GPU lane recovered 116,083 (depth-matched recall 92.7%, vs 94.7% random-lane expectation, no confidence interval recorded). (B) Precision proxy and recall against the MAY_A site table by GPU support threshold; this is a support-table comparison, not experimental truth, and recall is a single-lane lower bound. (C) Peak Tctl by stage; alignment and junction classification stayed at or below the 85 °C target, while later CPU-assisted stages exceeded it (maximum 93.1 °C). (D) ENCODE alignment thermal trace (13,703 hardware samples, 7,988.45 s): Tctl (orange, peak 59.0 °C) and GPU use (blue, 121-sample rolling mean; overall mean 11.03%), showing the stage was largely CPU/host-bound and included burst rests and pacing waits.

#### Issues found and fixed during execution

Several defects appeared during the runs and were fixed with recorded evidence.

1. **CIGAR/query-length mismatch.** The SEQC SAM had one record (`SRR897408.3450177`) and the ENCODE SAM had five records whose CIGAR query length was one base shorter than SEQ; the repair added one leading soft-clip base in a derived `out.repaired.sam`, preserving the original SAM.
2. **int32 BAM offset overflow.** The plain BAMs exceeded 2 GiB (ENCODE plain BAM 5,864,835,033 B), so 32-bit record offsets failed. The scanner and offsets reader were patched to int64 and re-tested (24,547,398 records; offsets 8 × n_records).
3. **GPU quantification atomics nondeterminism.** Float32 `index_add_` and `torch.cumsum` changed results between calls on this ROCm GPU. The isoform path was changed to fixed integer counts and float64 `segment_reduce`; four runs (including a pause/resume run) then gave identical TSV and usage hashes.
4. **Thermal guard stops.** Two direct runs of the SEQC recall audit (CPU, 2 cores) hit 95.2 °C and 95.4 °C and were stopped by the 95 °C hard stop; the final run used a duty cycle and peaked at 93.0 °C. The first SEQC quantification attempt hit the rise-rate abort at 93.5 °C and was retried with `rise_abort_c=0` while keeping the 85/80/95 thresholds.
5. **Stale hash metadata.** The ENCODE gene-count and isoform summary JSONs carried a BAM SHA-256 from the SEQC BAM and a malformed BAI hash; they were corrected to the actual ENCODE BAM/BAI SHA-256 values (`5e7a73f0…ab906c`, `5876be8e…f109c2`, STAR BAM `903bf8da…52de1`). Counts and comparison results were unchanged; no pipeline rerun was needed.



**Table 6. Summary of all validations.**

| Metric | Our GPU pipeline | Reference / comparison | What the number means | What it says about our method |
| --- | --- | --- | --- | --- |
| ENCODE mapped reads | 20,623,674 / 24,547,398 (84.02%) primary mapped | STAR BAM 18,162,400 (73.99% primary); flagstat mapped 19,514,298 (75.35%) | Share of reads aligned to the reference. | The GPU aligner reported a higher primary mapped count than the published STAR BAM. This does not demonstrate higher sensitivity: +2,469,262 of the extra mapped reads had no exon overlap (unstranded decomposition), and under reverse-stranded counting assigned unique-gene reads were 13,095 lower in the GPU BAM (Table 3). No truth-set or spike-in sensitivity estimate was recorded. |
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
| ENCODE alignment runtime and heat | Wall 7,988.45 s (2 h 13 min); peak Tctl 59.0 °C; mean GPU use 11.03%; pauses/kills 0 | Thermal guard (Table 9) | Runtime and thermal load of the full ENCODE alignment. | The alignment stayed far below the thermal ceiling, so long GPU runs are possible with guard pacing. `pauses/kills 0` refers to the internal thermal counter; 11 pacing waits and 3,116 burst rests (4,689.241 s) occurred. Mean GPU use of 11.03% indicates the stage was largely CPU/host-bound. |
| Rust parser C3c performance | Wall 3.509 s; GPU 2.091 s; parse 147.8 ms; peak 52.0 °C; count TSV SHA matches C3 | C++ C3b: wall 3.584 s; parse 189.3 ms; peak 53.4 °C | Quantification stage with the Rust BAM parser versus the C++ helper. | The Rust parser kept the output identical while slightly reducing parse time, wall time, and peak temperature; thermal conditions differed between runs. |
| Determinism | Isoform c4e: 4 runs (3 consecutive + pause/resume) identical TSV SHA-256 `a78a7816…3772` and usage SHA-256 `28336247…e5f7`; 73,654 detected; C3b/C3c count TSV match | Repeated runs of the same input | Whether repeated runs give byte-identical outputs. | Outputs are deterministic on this GPU/ROCm/PyTorch stack after removing float atomics; timing fields still vary. |

ENCODE gene, isoform, and assigned-read rows in Table 6 use reverse-stranded counting (read 1 antisense / read 2 sense to the gene strand); unstranded values are retained in the run records for comparison.

---


### 2.3 What the monolithic pipeline established, and its limits


This work shows that a single laptop with an integrated Radeon 8060S GPU can execute a paired-end human short-read RNA-seq path from FASTQ to gene counts without calling an external aligner. On SEQC SRR897408 the run mapped 91.39% of 8,980,766 reads and assigned 74.78% of all reads to genes, and the resulting gene-level counts correlated with two independent SEQC reference resources (public GSE47774 matrix and GSE56457 RT-PCR). On ENCODE ENCSR000AFM rep1 the GPU path reported 84.02% vs 73.99% primary mapped reads; the additional mapped reads were mostly without exon overlap (+2,469,262; unstranded decomposition), so this difference is not evidence of higher sensitivity. The path reached junction agreement F1 0.8800 at support ≥1 and 0.9117 at support ≥5 against STAR, and under reverse-stranded counting agreed closely on total assigned reads (12,044,619 vs 12,057,714; ratio 0.99891), gene log2 Pearson 0.9520, and isoform log2 Pearson 0.9445. The GPU path detected 20,893 genes versus 17,936 for STAR, 2,957 more; this difference is not evidence of higher sensitivity (the count distribution of the additional detected genes was not tabulated). These numbers support feasibility and local concordance for gene- and isoform-level profiling on one laptop; they do not establish equivalence, interchangeability, or superiority over STAR or other standard tools.

For on-premise benchtop short-read analysis, the relevant result is not a speed ranking against STAR but that the FASTQ-to-gene/isoform-count path ran on one laptop from local files without an external aligner call, in a configuration relevant to data-export-restricted environments and resource-limited laboratories. Existing portable analyses have mostly focused on amplicon workflows and small devices or smartphone-class hardware [12,13]; moving real-time base calling to edge accelerators is a related precedent [15]. The ENCODE alignment completed in 7,988.45 s (2 h 13 min) at peak Tctl 59.0 °C and 6.47 GB peak VRAM; the final SEQC alignment peaked at 84.4/84.5 °C, while later SEQC CPU-assisted stages reached 92.4–93.1 °C (recall audit 93.0 °C), so the thermal envelope holds for alignment but is not uniform across the whole path. Portable here means single-laptop configuration; mains or USB-C PD power assumed, battery runtime not measured; network isolation not measured. Validation scope is also limited: one laptop, two datasets, no SEQC STAR truth comparison, no CI for the depth-matched recall difference, and no truth-set sensitivity estimate. The results support local on-laptop analysis for benchtop short-read data, not a claim of field readiness, battery operation, or equivalence to standard pipelines.

Three contributions stand out. First, the method: our mapper uses the full read, including adapters and linkers, from the seed/candidate stage and trims unaligned ends afterwards as soft clips, searches candidate exon/junction combinations in a Go/Weiqi manner with GPU DP, and classifies junctions into annotated, gene-span-contained unannotated, and unannotated classes . Second, the system: GPU kernels for compression checks, seeding, extension, junction classification, and gene/isoform counting ran on the laptop iGPU, while CPU was retained for file I/O, BAM parsing/text handling, BAM sort/index, and orchestration. Third, the engineering: after GPU offload, the remaining deterministic bottlenecks were cut by moving the CPU-side hot paths (BAM parsing, genome/index loading, and SAM line handling) from Python to small C++/Rust code, with Python kept as a thin orchestration layer.

Several design choices enabled completion. First, the heavy data-parallel steps (minimizer seeding, candidate evaluation, GASAL2-HIP extension, junction matching, exon-overlap counting, BGZF inflate, and SHA-256) ran on the GPU. Second, large genome and index files were `mmap`-mapped and transferred with pinned asynchronous copies rather than CPU byte loops; the SEQC alignment reported `load_genome` 0.000 s and `load_index` 0.065 s. Third, thermal control was treated as part of the pipeline: the final SEQC alignment stayed at 84.4 °C peak with zero 85 °C pauses by pacing execution in short bursts under thermal guards; the ENCODE alignment, which ran with the guard and short bursts, peaked at 59.0 °C with zero internal thermal pauses, 11 pacing waits, and 3,116 burst rests (4,689.241 s). Fourth, the full-read seed/candidate design uses end information during candidate search; whether this changes behaviour on adapter-rich data was not tested and is not claimed. Fifth, the Go/Weiqi candidate combination search followed by GPU DP gives a structured way to choose among exon/junction pairs before final alignment.

The accuracy comparisons must be read with method differences in mind. The SEQC GSE47774 comparison mixes count units: the GPU path counts reads (each mate separately), whereas the public matrix sums transcript-level counts; a fragment-level comparison was not computed. The direct STAR comparison on ENCODE avoids that unit mismatch because the same GPU gene-counting code, with reverse-stranded counting, was applied to both BAMs. Higher concordance for single-isoform genes than for multi-isoform genes (SEQC Pearson 0.952 vs 0.876 at counts ≥10) is consistent with an annotation/assignment-level difference, but we did not test this mechanism; Table 2 classifies the largest residuals without asserting causes where per-gene evidence is missing. The SEQC site-support comparison shows that the apparent 25.50% recall is dominated by single-lane depth: 97.77% of unmatched MAY_A junctions lie below the expected detection depth, and depth-matched recall is 92.72%, close to the 94.70% random-lane expectation. What remains is a high-support missing set of 9,090 junctions (1.61% of MAY_A), with about 2,476 more than the random-lane model predicts, and no root-cause diagnosis yet. A completed STAR comparison on the same SEQC input is still needed for junction truth scoring. In the SEQC validation run of 2026-12-22 to 2026-12-23, the STAR attempt failed before genome loading (exit 105, missing `genomeParameters.txt` (STAR index directory)).

Four further caveats limit interpretation. First, adapter handling is a design feature, not a validated mechanism in these data: STAR's default is local alignment with soft-clipping and adapter clipping is optional, so the earlier read-order contrast is not correct; our actual difference is full-read use from the seed stage. The ENCODE dataset is a total RNA library with RNA size >200 nt in the protocol metadata, and adapter content was not independently measured; no pre-trimming comparison or adapter spike-in was run, so adapter handling cannot be assigned as the cause of the mapped-read differences. Second, mate-on-different-chromosome records were 838,778 on SEQC (9.34% of all reads; 10.22% of mapped reads) and 1,418,271 on ENCODE (5.78% of all reads; 6.88% of primary mapped reads). These pairs can arise from chimeric or translocation-like fragments, repeat or low-quality mates, or pairing/rescue limits; they were not classified per read and are not evidence of biological translocation or of successful paired rescue. The difference in properly paired definitions between the GPU BAM and STAR flagstat also limits direct pairing comparisons. Third, the GPU BAM has 0 secondary alignments versus 1,351,898 secondary records in the published STAR BAM. The same counting path uses primary mapped reads only, so STAR secondary records do not enter STAR counts either; however, forcing one primary placement for multi-mapping reads can change unique-gene assignment, ambiguous exclusion, and junction support relative to STAR, and this effect was not quantified. Fourth, gene-span-contained unannotated calls are annotation-only candidates, and ENCODE unannotated calls were 10,917 vs STAR 1,292 (8.4-fold higher). This excess is a weakness: these calls are not evidence of novel isoforms, require orthogonal validation, and are likely enriched for low-support or alignment-artefact calls.

Thermal results also show where the current design is weakest. The SEQC alignment and junction classification stayed below the 85 °C target, but later CPU-assisted stages exceeded it: SAM validation (92.4 °C), BAM equivalence (89.2 °C), and quantification (93.1 °C). The quantification stage needed a retry after the first attempt was aborted at 93.5 °C. The SEQC recall audit also reached 93.0 °C even duty-cycled; two earlier runs were stopped at 95.2–95.4 °C. The pipeline is therefore not yet uniformly below 85 °C on this laptop. Also, the implementation is GPU-first rather than strictly GPU-only: `samtools` in Docker performed sorting and indexing on 4 CPU cores, and BAM parsing and FASTQ/SAM text handling remained on CPU. A GPU BAM sort/index path and batched thermal pacing of the remaining CPU/IO stages are needed before claiming a fully GPU-only implementation.

This case is not an argument that the GPU solves everything. The highest temperatures came from stages that still ran on the CPU, and the Python CPU path itself was a performance and heat bottleneck. After moving the main work to the GPU, we named the bottlenecks that remained and cut them with small system-language code: BAM parsing, genome/index loading, and SAM line handling moved to C++/Rust, and Python was left as a thin layer for orchestration and records. The lesson is to measure the whole path and fix the limit that remains, instead of assuming that GPU offload removes every limit.

#### Remaining validation items

Remaining validation items include resume after SIGKILL or thermal stop, which was not tested, and a completed STAR comparison on the same SEQC input. Only redistributable outputs are shared with this preprint (raw FASTQ and BAM files excluded). Further work will focus on the validation gaps identified here (adapter handling, multi-mapping, pairing, and independent truth sets), not on additional platform roadmaps.

---


1. **Few samples, no replicates.** Only SEQC SRR897408 and ENCODE ENCSR000AFM rep1 were processed. For these main SEQC and ENCODE alignment/counting results, no differential expression, residual analysis, or biological replicate comparison was run; no confidence intervals or hypothesis tests are reported. Separately, an exploratory multi-sample DEG reproducibility check on public counts is described in the run records; it is not an end-to-end DEG run on our GPU alignment/quantification counts.
2. **SEQC STAR comparison missing (SEQC run, 2026-12-22 to 2026-12-23).** In the SEQC validation run of 2026-12-22 to 2026-12-23, a SEQC STAR run failed before genome loading (missing `genomeParameters.txt` (STAR index directory), exit 105). SEQC junction precision/recall against STAR and SEQC alignment accuracy against STAR are not computed; the ENCODE comparison uses the existing published STAR BAM `ENCFF796MMH.bam` read-only (STAR was not newly run for ENCODE in that period).
3. **SEQC site recall is a single-lane lower bound.** The SEQC GPU input is MAY site sample A lane L01 only (4,490,383 pairs), while the Bioconductor site table pools the site. MAY site other-lane GPU results are not available; 6-site common recovery (47.08%) and MAY_A recall (25.50%) therefore cannot separate lane depth from method without the depth model used here.
4. **Different count units in the GSE47774 comparison.** SEQC GPU counts are read-level; the public GSE47774 matrix is transcript-level. A fragment-level comparison has not been made. Properly paired fragments in `flagstat` were 7,069,904/2 = 3,534,952, so fragment-level assigned counts are expected to be lower than read-level counts, but this was not measured directly.
5. **Annotation-only junction classes.** Gene-span-contained unannotated calls use same-strand gene-span containment, not transcript or promoter logic. The SEQC classification used no external junction catalogue; support values come from the aligner's `junctions.tsv` and were not re-evaluated from motifs or read evidence there.
6. **CPU stages remain.** SAM→BAM sorting/indexing used `samtools` on 4 CPU cores; BAM binary parsing, SAM writing, FASTQ recoding (deflate codec), and orchestration ran on CPU. Genome/index loading was changed to mmap + pinned async copy, but these other CPU steps are not eliminated.
7. **Thermal ceiling not uniform.** The final SEQC alignment and junction classification stayed ≤85 °C, but SAM validation, BAM equivalence, and quantification exceeded 85 °C (max 93.1–93.5 °C), and the SEQC recall audit reached 93.0 °C with duty cycling. The quantification retry adjusted the guard configuration.
8. **One-record SEQC SAM repair and five-record ENCODE repair.** SEQC `out.sam` contained one CIGAR/query-length mismatch (`SRR897408.3450177`, `5S2D95M` vs SEQ length 101); ENCODE had five such records. BAMs were built from derived repaired SAMs; original SAMs were preserved.
9. **Unresolved high-support missing junctions.** In the SEQC MAY_A audit, 9,090 high-support (S ≥ 125) junctions were unmatched (1.61% of MAY_A; excess over the random-lane model about 2,476). The cause (anchor length, repeats, coverage bias) was not diagnosed.
10. **Determinism scope.** Four-run identical hashes were verified for the SEQC isoform-counting stage c4e (including a forced pause/resume run) on this ROCm GPU and PyTorch 2.15.0. Other stages were checked by single-run hashes or C3b/C3c output-hash equality; a full four-run check of every stage was not run.
11. **Public matrix mapping and hardware sensor semantics.** GSE47774 was mapped to gene symbols through UCSC refFlat, and `public_gene_symbols` = 23,090; comparisons cover shared symbols only (20,718). Tctl is a control temperature, not a direct die measurement; only one machine was tested.
12. **Statistical and correlation gaps.** No confidence interval, bootstrap, or statistical test is recorded for the depth-matched recall difference (92.7232% vs 94.7012% random-lane expectation; observed/expected 0.9791). Slope, intercept, CCC, per-count-bin median log2 ratio, and a directly recorded within-2× fraction are not recorded. The reason for the SEQC correlation decrease from 0.949 to 0.888 to 0.850 at stricter count filters was not tested; count-unit mismatch and multi-isoform aggregation are documented candidates only.
13. **Junction agreement limits.** ENCODE junction F1 is agreement against the published STAR BAM, not a truth-set F1. Exact coordinate+strand matching with no ±bp tolerance was used; STAR run arguments and minimum overhang are not recorded, and GPU junction counting has no separate minimum-overhang parameter. A completed STAR comparison on the same SEQC input is still missing (prior attempt exit 105).
14. **Thermal and power-record limits.** Recorded ENCODE pre/post power-profile files all read `balanced`; actual in-run power-saver use, ambient temperature, and throttle counters are not recorded. `thermal_pause_count=0` means the internal pause threshold was not reached; pacing waits/rests and downstream pauses still occurred. A successful 95 °C stop-and-resume was not tested; successful runs peaked at 93.0–93.1 °C.
15. **Method-record gaps.** Soft-clip base fraction and length distribution, a pre-trimming versus post-mapping comparison, and the exact compiled GASAL2 kernel symbol are not recorded. GASAL2 license is Apache-2.0 (official repository and paper Availability statement; see `NOTICE-GASAL2.md`); the prebuilt gfx1150 library's exact version/commit is not recorded (`commit not recorded`). The Go/Weiqi description is a high-level conceptual description; no formal published search specification is given here; this paper reports principles, structure and measured numbers, not a reproducible specification of the candidate search.
16. **Isoform fallback.** Reads with no transcript candidate were allocated within their gene; the allocation rule is part of the implementation and is not specified here. Reverse-stranded fallback fractions were not recomputed.
17. **Alignment time breakdown residual.** Recorded ENCODE alignment components leave a residual of about 2,742 s that is not itemized in the records.
18. **Adapter, pairing, and multi-mapping limits.** Adapter handling was not validated on these data (ENCODE total RNA, RNA size >200 nt; no pre-trimming or spike-in comparison). Mate-on-different-chromosome pairs (SEQC 838,778; ENCODE 1,418,271) were not classified per read, and forcing a single primary placement for multi-mappers (GPU 0 secondary records vs STAR 1,351,898) was not tested for its effect on counts or junctions.

---

### 2.4 Run configuration, accuracy and thermal tables

##### Table 7. Run configuration (SEQC SRR897408 and ENCODE ENCSR000AFM rep1).

| Item | Value / setting |
| --- | --- |
| SEQC sample | SEQC/MAQC-III UHRR sample A rep1, SRR897408 (`SEQC_ILM_MAY_A_1_L01_ATCACG_BD0E99ACXX`) |
| SEQC layout / size | Paired-end 2×101 bp; 4,490,383 pairs; 8,980,766 reads |
| ENCODE sample | ENCODE ENCSR000AFM rep1 (ENCBS081RNA, ENCDO068AAA); 2×101 bp; 24,547,398 reads; reverse-stranded (library metadata) |
| Reference | hg19 (GRCh37), 93 contigs; GENCODE v19 (Ensembl 74), GTF SHA-256 `946d6e09…4985d` |
| Hardware | HP ZBook Ultra G1a 14"; AMD Ryzen AI Max+ PRO 395; Radeon 8060S (gfx1150); 85.899 GB reported total VRAM |
| Software | ROCm 10.2.0; HIP 7.17.0; PyTorch 2.15.0; `HSA_OVERRIDE_GFX_VERSION=11.5.0`; `samtools` 1.20 / `htslib` 1.24 (Docker `drylab-rnaseq:20261204`) |
| FASTQ handling | One-time gzip→BGZF recode; GPU inflate/CRC/SHA-256 at runtime; SEQC QC: 8,980,766 reads, 907,057,366 bases, Q30 0.828661, GC 0.490722 |
| BAM conversion | Docker `samtools` 1.20, 4/32 cores, `sort -@ 3 -m 2G`; SEQC 1-byte CIGAR repair and ENCODE 5-record CIGAR repair in derived `out.repaired.sam` |
| BAM offset patch | `bam_scan_boundaries.cpp` int32→int64 offsets; offsets reader auto-detects 8×n_records; test 24,547,398 records, 196,379,184 B offsets |
| Junction classes | Annotated (exact GENCODE v19 intron match); gene-span-contained unannotated (same-strand gene-span containment); unannotated (neither) |
| Quantification | Read-level; SEQC unstranded (`s=0` equivalent); ENCODE reverse-stranded (read 1 antisense / read 2 sense to gene strand); ENCODE library metadata reverse-stranded, summary `inferred: stranded_or_other`; unique-gene assignment; secondary/supplementary/duplicate excluded; MAPQ unfiltered; exon model = merged GENCODE v19 intervals; ENCODE isoform EM over 196,520 transcripts |

##### Table 8. Accuracy metrics against public, ENCODE STAR, and SEQC references.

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

ENCODE gene and isoform rows in Tables 8 and 10 use reverse-stranded counting (read 1 antisense / read 2 sense to the gene strand; library metadata reverse-stranded); unstranded values are retained in the run records for comparison.

##### Table 9. Temperature, guard events, and performance.

| Stage / run | Wall time | GPU / compute time | Peak Tctl (°C) | Peak edge (°C) | Peak VRAM | Guard / pauses |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| SEQC FASTQ QC (`gpugzip qc`) | 2.131 s | 1.690 s | 53.1 | — | 1.762 GB (process) | 0 pauses |
| SEQC alignment (final) | 3,644.133 s | GPU seed kernel 45.719 s; candidate kernel 117.112 s; GPU extension 32.903 s; 18,375,291 alignments | 84.4 (hw summary); 84.5 (stage timing record) | 54.0 | 5.18 GB | 0 thermal pauses; 18 pace waits (347.536 s); 1,910 burst rests (2,872.720 s) |
| SEQC SAM validation | 55.02 s | — | 92.4 | — | — | 18 pauses |
| SEQC SAM repair | 4.0 s | — | 88.8 | — | — | 1 pause |
| SEQC BAM sort + index | 80.17 s | samtools, 4 cores | 86.1 | — | — | 2 pauses |
| SEQC BAM tools verification | 9.1 s | — | 87.4 | — | — | 2 pauses |
| SEQC BAM equivalence check | 40.73 s | — | 89.2 | — | — | 13 pauses |
| SEQC BAM SHA-256 | 3.0 s | — | 78.6 | — | — | 0 pauses |
| SEQC junction classification | 4.362 s (guard 7.0 s) | GPU 0.802 s | 80.8 | 53.0 | 0.0378 GB | 0 pauses |
| SEQC BAM GPU inflate | 1.454 s (stage 3.0 s) | GPU 783.275 ms | 59.5 | 55.0 | 4.93 GB (device) | 0 pauses; 29,716 blocks, 0 fail |
| SEQC quantification attempt 1 (aborted) | 7.0 s | — | 93.5 (monitor; 88.9 hw CSV) | — | — | rise-rate abort; rc 143; no output |
| SEQC quantification final (C3) | 21.427 s (guard 24.0 s) | GPU 4.429 s | 93.1 | 58.0 | 1.9277 GB | 5 pauses |
| SEQC quantification C3b (C++ parser) | 3.584 s | GPU 2.122 s; parse 189.3 ms | 53.4 | — | — | output SHA matches C3 |
| SEQC quantification C3c (Rust parser) | 3.509 s | GPU 2.091 s; parse 147.8 ms | 52.0 | — | — | output SHA matches C3 |
| Rust loader benchmark (3 runs) | — | total 201.6 / 352.2 / 414.1 ms | 49.9 / 50.8 / 51.4 | — | — | fingerprints unchanged |
| Synthetic 100k-pair aligner (Rust build) | 22.419 s | — | 52.9 | — | — | 0 pauses; SAM/junction SHA match |
| Synthetic 100k-pair aligner (Rust FFI loader) | 21.88 s | — | 51.5 | — | — | 0 pauses; SAM/junction SHA match |
| ENCODE alignment | 7,988.45 s (2 h 13 min) | GPU mean 11.03%, max 60.00% | 59.0 | 56.0 | 6.47 GB | 0 internal pauses / kills; 11 pace waits; 3,116 burst rests (4,689.241 s) |
| ENCODE isoform c4d (unstranded comparison run) | 26.21 s | GPU 7.917 s | 57.5 | — | 4.93 GB (device; summary peak 12.3956 GB includes inflate) | 0 internal pauses / kills |
| SEQC recall audit (CPU, 2 cores) | 222 s | duty-cycled | 93.0 | — | — | 0 stop |
| SEQC recall audit direct attempts (2) | — | no duty cycle | 95.2 / 95.4 | — | — | stopped by 95 °C guard (rc 143); no output |

---

## 3. Kernel work and optimisation: the alignment kernel, design and methods

### 3.1 Design principles

Each design choice in align-search answers a non-compute cost measured in the monolithic pipeline (§2).

1. **Checkpoint at the back.** Checkpoints moved from the middle of the pipeline to where results are consumed. A thread finishes its own work into its own slot. Gathering, sorting and selection happen once, at the end. Duplicate reads follow from triggers that do not fire at once: work re-reads state because it cannot yet trust that the state is final. Making the re-read faster does not fix that. Moving the checkpoint does.
2. **Resident state instead of re-reads.** Data come in once and stay for the computation; only what moves is streamed. Removing the local resident copy of the DP target made K4a 3.06× slower (1,219 ms → 3,732.6 ms). Restoring one-time local preload recovered it [LOG build99/build100]. Cutting loads helped. Splitting transfers did not.
3. **Batch policy with two caps.** Batches are bounded by memory and by launch duration. A memory-only cap once produced a 155,161-pair batch on ENCODE. It starved desktop rendering on the same GPU, triggered a ring timeout and driver reset, and crashed the compositor [LOG build109]. When the analysis GPU is also the display GPU, launch duration is a safety constraint. The default cap is therefore 15,000 pairs, at some cost in synthetic wall time [LOG build113].

Gate thresholds were not lowered to close a gap. Residual disagreements were classified. Same input must give the same result across machines and variants, apart from precision tolerance declared in the contract.

### 3.2 Optimisation discipline

One structural change at a time. The coding agent built it; the operator measured it on the notebook. A change passed on the synthetic control (100,000 pairs, grade 0) only if mapped count, spliced count and the full hit-dump SHA-256 (`1f9d3476…`) were unchanged. Changes that moved diagnostic counters without improving wall clock were rejected or recorded as neutral (build97, build101, build105, build106, build112) [LOG]. The registered variant is still library `a4c72d4d…` (build78). Builds 93–114 are experiment builds. They have been measured, not promoted, and promotion is not claimed here.

### 3.3 Structural changes adopted

- **K3 parallelisation (build93–96).** `jtally`, `loci_build`, and `loci_select_emit` were parallelised with own-slot results and a single back-end checkpoint; `jcollect` was fused into one anchor pass (8.595B → 2.746B cycles). K3 median fell 750.2 → 467.0 → 395.4 → 356.7 → 323.4 ms across build91→93→94→95→96, output byte-identical at each step [LOG build91–96]. The largest single step, parallelising the previously serial chromosome tally `jtally`, alone took K3 from 750.2 ms to 467.0 ms (−37.7%) [LOG build93].
- **Packed sort keys (build102).** Anchors are packed once into 64-bit keys during scatter; the sort moves only keys (`pb` 5.509B → 3.216B cycles, −41.6%) [LOG build102].
- **Default large batch, then duration cap (build109, build113).** Removing batch-boundary synchronisation took the synthetic split stage from ~1,039 ms to ~578 ms; the duration cap (15,000 pairs) was then added after the ring-timeout failure [LOG build109; LOG build113].
- **Exon-init host-cost removal (build111).** `init_exon` median 430.297 ms → 116.289 ms (−73.0%) with CSR bytes identical [LOG build111].
- **Mate-guided CPU rescue as the final stage (build89/90).** GPU grade-0 alignment leaves 32 of 200,000 synthetic reads unmapped; all 32 have a mapped mate. An exhaustive CPU search restricted to the mate locus window (known junction/exon candidates, unchanged scoring and gates, baseline SAM not an input) rescued 32/32, reaching a mapped count of 200,000/200,000 reads, deterministically, with already-mapped rows unchanged [LOG build89/build90]. The post-rescue count exceeds the baseline mapped count (199,980) by 20 reads; the accuracy of those 20 additional mapped reads has not been verified. That reproduces a count. It does not establish accuracy: coordinate, strand, CIGAR and splice-junction agreement for the rescued reads, false-positive rate and MAPQ distribution were not recorded. Candidate sources are the known junction/exon set and the mate locus only, so the rescue is independent of the evaluation reference. The optional bidirectional GPU rescue grade (grade 2) remains selectable at about +33% wall cost and is not the default [LOG build78/build79]. The default path is GPU grade 0 plus CPU mate rescue; CPU reference/rescue measurements were made on a second laptop (Galaxy Book, Intel Core Ultra 7 255H), because sustained CPU computation on the main machine is thermally infeasible [LOG].
- **Offset width fix (build113/114).** Two ENCODE runs died at the same point, about 86.6% through the data, with a GPU memory fault in seed extraction. An absolute read offset was being truncated to 32 bits. The span is 2,479,287,198 bases; INT_MAX is 2,147,483,647. The first fix widened the kernel parameter and missed an `int` in the host pipeline lambda. The second widened the whole path to `uint64_t`, with a width audit and fail-closed guards [LOG build113/build114]. The synthetic control never triggered it; its span is too small. Width is now part of the kernel contract: narrow storage and transport, pack to lane width, promote for arithmetic, keep judgement wide, and carry absolute offsets in 64 bits end to end.

### 3.4 Measurement: datasets and conditions

- **Synthetic control:** synthetic 100,000 pairs (200,000 reads), hg19 hybrid index, grade 0. The synthetic pairs were generated from annotated hg19 transcripts with known splice junctions, so every read has a true placement by construction; the control tests verdict identity under optimisation, not accuracy on real reads. The generation tool, read length, error model, random seed, and a public download location for this control are not recorded in the measurement log, so they are not stated here. Baseline implementation (hybrid_align) mapped 199,980/200,000 reads. Headline wall times are medians of n=3 grade-0 runs plus one diagnostic run; cache state was warm from repeated runs on the same machine and was not separately controlled [LOG build114].
- **Real data:** ENCODE ENCSR000AFM replicate 1, the same dataset as the baseline (§2): 12,273,699 pairs, 101 bp reads, 2,479,287,198 bases, hg19 reference. Plain FASTQ SHA-256: R1 `2f062e40…`, R2 `c7720494…` [LOG].
- **Machine and guards:** HP ZBook Ultra G1a, Ryzen AI Max+ Pro 395, 128 GB RAM, Radeon 8060S (gfx1151 native for kernel builds), ROCm/HIP 7.17, VRAM carveout 32 GB + GTT 80 GB [LOG]. Thermal guard pause 85 °C / resume 80 °C / kill 95 °C was active during ENCODE runs [LOG build113/build114].

---

## 4. Results

### 4.1 Synthetic control: behaviour-preserving optimisation, and what "gap 12" means

| Quantity | Before | After | Basis |
|---|---:|---:|---|
| Wall time, operational default (duration-capped 15,000 pairs) | 4.9338 s (build91, batch 16,384) | 4.2283 s median (build114) | [LOG build91; LOG build114] |
| Wall time, uncapped large batch (not operational default) | — | 3.7070 s median (build112) | [LOG build112] |
| K3 stage | 750.2 ms median (build91) | 324.3–324.8 ms range across n=3 (build114) | [LOG build91; LOG build114] |
| Split stage | ~1,045 ms (build91) | ~584 ms (build112, uncapped batch) | [LOG build91; LOG build112] |
| Mapped, GPU grade 0 | 199,968 | 199,968 (unchanged) | [LOG build112] |
| Spliced | 199,260 | 199,260 (unchanged) | [LOG build112] |
| Hit-dump SHA-256 | `1f9d3476…` | `1f9d3476…` (identical every run) | [LOG build93–112] |
| Peak Tctl | 56.8 °C (build91) | 56.0 °C max (build112; build114 synthetic peak not separately recorded) | [LOG build91; LOG build112] |
| Mapped count after mate rescue (count, not accuracy) | — | 200,000/200,000 reads | [LOG build90] |

Rows in this table were not measured under one set of conditions. Before is build91 at batch 16,384. The operational after column is build114 at the 15,000-pair duration cap. Split-stage and peak-Tctl after values come from build112 with uncapped batches. The basis column gives the build for each row; do not read the table as a single controlled before/after pair. The headline wall time is the operating point: 4.2283 s, build114 median. Build112 reached 3.7070 s with an uncapped batch that later proved unsafe on real data (§4.3). It is an upper-bound reference, nothing more. Percentages from this table are not extrapolated to real data. Section 4.2 shows why.

An identical dump shows optimisation did not change behaviour. It says nothing about correctness against ground truth. For that, the synthetic control gives a classified gap. The gap of 12 is easily misread: it is not an accuracy difference of 12 reads.

The baseline maps 199,980 of 200,000 synthetic reads. GPU grade 0 maps 199,968. Net difference: 12 reads, 0.006% of the total. The net hides the disagreement. Twenty-eight reads are judged differently — 20 mapped by the baseline only (12 in a spliced category, 8 in an unspliced-partial category) and 8 mapped by GPU grade 0 only. The two directions partly cancel. "Gap 12" therefore does not mean the kernel is 12 reads less accurate. It means 28 reads remain where two implementations, under the same gate thresholds, reach different verdicts, and neither side has been shown correct on those reads. We classified the residual. We did not lower the gates to make it go away.

The final stage closes the count, not a threshold change. Mate-guided CPU rescue (§3.3) re-reads only the unmapped reads whose mate is mapped, and the count reaches 200,000/200,000 [LOG build90], 20 reads past the baseline, accuracy unverified (§3.3). Dump identity has a narrower job here. Every optimisation build reproduced the same hit dump (`1f9d3476…`), so the speed work changed how fast verdicts are reached, not which verdicts are reached. The residual was there before optimisation and is unchanged after it.

![Figure 4](figures/fig2.svg)
*Figure 4. Behaviour-preserving optimisation on the synthetic control (100,000 pairs, grade 0). (a) K3 stage median across builds (750.2 → 467.0 → 395.4 → 356.7 → 323.4 → 324.3–324.8 ms); each step is one structural change. (b) Wall time; the uncapped large-batch point (build112, 3.7070 s) later proved unsafe on real data and is not the operating point (build114, 4.2283 s). (c) Output identity held at every step (mapped 199,968, spliced 199,260, hit-dump SHA-256 `1f9d3476…`). Identity proves behaviour preservation, not correctness against ground truth.*

### 4.2 ENCODE: completion, speed, and the mapped-rate position

Completed runs: build114, default batch 15,000 pairs, GPU grade 0 only, **n=1** — a single completed run, no replicate; and the optional grade-2 bidirectional rescue on the full dataset, also **n=1** [LOG 2026-12-27]. **Mate-guided CPU rescue was not applied to either ENCODE run**; combining it remains unmeasured because the mate-rescue tool stops on a field inconsistency in real-data spliced rows (`mate spliced fields inconsistent`) that does not occur in the synthetic control [LOG 2026-12-27]. Denominators: mapped/spliced/multi are per-read counts over 24,547,398 reads; multi is the kernel's own multi-candidate counter (a subset of mapped), not a MAPQ-based uniqueness call and not defined equivalently to STAR multimapping, so it is reported as a kernel counter only; throughput is per pair; wall time includes init (766.7 ms).

| Quantity | Value |
|---|---:|
| Pairs | 12,273,699 |
| Wall time | 1,398.2263 s (23.30 min) |
| Throughput | 8,778 pairs/s |
| Monolithic-pipeline throughput (§2) | 1,536 pairs/s (ENCODE, pacing included; ratio ≈5.7× descriptive only — batch policy and candidate generation changed, no controlled A/B) |
| Mapped | 16,047,036 / 24,547,398 reads (65.37%) |
| Spliced | 4,647,452 |
| Multi | 10,734,227 |
| Candidate overflow (candidate list exceeded per-read cap and was truncated) | 0 |
| Init | 766.7 ms |
| Peak Tctl | 75.5 °C (guard pause 85 / resume 80 / kill 95 °C) |
| Errors | none (no memory fault, no ring timeout) |
| Grade-2 rescue, full dataset (n=1): wall / throughput | 1,633.4 s / 7,514 pairs/s |
| Grade-2 mapped | 17,757,327 / 24,547,398 reads (72.34%) |
| Grade-2 unmapped_low | 6,672,707 |
| Grade-2 rescue_new_mapped (kernel counter) | 6,886,823 |
| Grade-2 peak Tctl | 67.5 °C |
| Grade-2 spliced (dump-based, full dataset) | not recorded — the dump-accompanied attempt segfaulted; the completed run wrote no dump |

Stage shares move between synthetic and real data. Split takes 75.0% of stage time on ENCODE (1,047,075.4 ms) against 16.7% in the synthetic freeze record; K4b 12.1%, K4a 6.7%, K3 3.6% [LOG build114]. Candidate distribution differs, so synthetic timing does not transfer. The next target is the split stage on real data, not more synthetic tuning (Figure 5).

GPU busy hit 100% during an earlier failed batch-16,384 attempt. It was not measured for the completed build114 run. Do not quote it as that run's utilisation. We claim no arithmetic-utilisation figure here and make no comparison with the monolithic pipeline's ~11% mean.

**Mapped-rate decrease.** The monolithic full pipeline mapped 20,623,674 primary reads (84.02% of 24,547,398, §2); this run reports 16,047,036 (65.37%) on the same denominator and read unit, so the difference is a real decrease of 4,576,638 reads (−18.64 percentage points; 77.81% of the monolithic count and 88.35% of the STAR primary mapped count of 18,162,400, 73.99%), not a definition change. The category sum closes exactly (mapped 16,047,036 + unmapped_low 8,426,048 + unmapped_nocand 43,084 + unmapped_rejected 31,230 = 24,547,398); spliced 4,647,452, multi 10,734,227, and mapped_partial 2,987,591 are subsets of mapped. The decrease is dominated by unmapped_low (34.33% of reads). The reason is structural. The baseline was the full pipeline: GASAL2-HIP extension, Go/Weiqi candidate search, two passes. Build114 is the alignment kernel at grade 0 alone, no rescue, not yet rejoined to the candidate pipeline. Speed and mapped rate go together in Figure 6. Accuracy equivalence is not claimed. The optional grade-2 bidirectional rescue has since been run on the full dataset (n=1): mapped 17,757,327 reads (72.34%), +6.97 percentage points over grade 0 alone, wall 1,633.4 s (7,514 pairs/s, +16.8% wall against grade 0), peak Tctl 67.5 °C, unmapped_low 6,672,707 [LOG 2026-12-27]. The residual decrease against the monolithic pipeline is then −11.68 percentage points, so grade-2 rescue closes about 37% of the grade-0 gap (6.97 of 18.64 points) and no more. The kernel's rescue_new_mapped counter recorded 6,886,823; the net mapped increase over grade 0 is 1,710,291 reads, so that counter is not a net-new-mapped count and is reported as recorded only. Two holes remain in this run. A first full grade-2 attempt with hit dump segfaulted partway (150,000–165,000 pairs); the completed run wrote no dump, so a dump-based spliced count for the full dataset does not exist and the spliced position at grade 2 is unrecorded. And mate-guided CPU rescue still cannot be combined on ENCODE: the tool stops on spliced rows whose fields are inconsistent in real data, so the grade-2 + mate-rescue combination is unmeasured. A subset bench (first 1,000,000 pairs, file order, not a random sample) preceded the full run and showed the same direction (66.19% → 72.94%); subset rates are not extrapolated here now that the full-data number exists.

![Figure 5](figures/fig3.svg)
*Figure 5. Stage decomposition differs between the synthetic control and ENCODE. (a) Share of stage time; the split stage dominates real data (75.0%) but not the synthetic control (16.7%), so synthetic percentages do not transfer. (b) Absolute ENCODE stage times (build114, 12,273,699 pairs; split 1,047,075.4 ms). The next optimisation target is split-stage decomposition on real data.*

![Figure 6](figures/fig4.svg)
*Figure 6. ENCODE ENCSR000AFM replicate 1 (12,273,699 pairs). (a) Throughput with literature positioning (monolithic pipeline: 1,536 pairs/s pacing included; build114: 8,778 pairs/s; STAR literature ~150,000 pairs/s on a 12-core server [5]); conditions differ between the two, so the ≈5.7× ratio is descriptive, not a controlled A/B. (b) Read-category decomposition (denominator 24,547,398 reads; categories sum exactly). (c) Primary mapped rate on the same denominator: monolithic full pipeline 84.02%, STAR primary 73.99%, kernel grade 0 alone 65.37% (−18.64 pp against the monolithic pipeline). Grade-2 rescue on the full dataset (72.34%, −11.68 pp; §4.2) is not plotted. Speed and mapped rate are reported together; no accuracy-equivalence claim is made.*

### 4.3 Stability record, including failures

Three ENCODE attempts failed before one completed. All three stay in the record: (1) memory-capped default batch (155,161 pairs) — GPU ring timeout, driver reset, desktop compositor crash; (2) batch 16,384 — memory fault in seed extraction after 20 min 25 s; (3) build113 — the same fault at the same data point after about 20 min. The root cause of (2) and (3) was the 2^31 offset truncation (§3.3); build114 passed the former crash point (~10.63M pairs) and completed [LOG build113/build114]. Failure temperatures were 46–63 °C. These were not thermal events. Synthetic peak Tctl was 56.0 °C. The 23-minute ENCODE run peaked at 75.5 °C, under the 85 °C pause guard, with less margin (Figure 7).

![Figure 7](figures/fig5.svg)
*Figure 7. Stability record, including failures. (a) Four ENCODE attempts; the first starved desktop rendering (ring timeout), the next two faulted at the same data point. (b) Root cause: 32-bit truncation of an absolute offset beyond INT_MAX at 86.6% of the 2,479,287,198-base span; widening the whole path to `uint64_t` (build114) passed the former crash point. (c) Thermal envelope against the 85/95 °C guard (synthetic peak 56.0 °C, ENCODE peak 75.5 °C); failures occurred at 46–63 °C and were not thermal events.*

### 4.4 Monolith-to-kernel summary

| Item | Monolithic pipeline (§2) | Alignment kernel | Comparability |
|---|---|---|---|
| ENCODE throughput | 1,536 pairs/s (pacing included) | 8,778 pairs/s (build114) | Conditions differ (batch policy, candidate generation, rescue not applied); ≈5.7× is descriptive, not a controlled A/B |
| ENCODE mapped rate | 84.02% (20,623,674/24,547,398) | 65.37% grade 0 alone (16,047,036/24,547,398); 72.34% with grade-2 rescue (17,757,327/24,547,398) | Same denominator and definition; real decreases −18.64 pp (grade 0) and −11.68 pp (grade 2) vs full pipeline |
| ENCODE peak Tctl | 59.0 °C | 75.5 °C | Different pacing/batch regime; both below guard |
| GPU utilisation | ~11% mean | not measured for completed run | No comparison made |
| Synthetic control | 199,980 mapped (baseline implementation) | 199,968 grade 0; 200,000 after mate rescue (count) | Gap 12 = classified disagreement of 28 (§4.1) |
| Gene/isoform concordance | reported (§2) | not re-measured | Must not be assumed to carry over |
| Registered build | — | align-search lib `a4c72d4d…` (build78); build93–114 experiment | Promotion undecided |

---

## 5. Discussion: what the measurements mean, and the tasks that remain

The monolithic pipeline ran on the GPU and completed on one thermally constrained laptop (§2). The kernel work takes one component further. Restructured around an analysis kernel, the same alignment verdicts came faster on the synthetic control, output byte-identical, and ENCODE completed without a fault. Same-analysis-faster applies only to the synthetic control. ENCODE was the kernel alone at a lower mapped rate. The speed shows in three places: K3 fell from 750.2 ms to 324.3–324.8 ms under identical output; operational wall time fell from 4.9338 s to 4.2283 s with the safety cap on; ENCODE finished in 1,398.2 s against 7,988.45 s pacing-included for the monolithic pipeline, peaking at 75.5 °C. Same machine, same dataset.

Mapped rate at this stage is 65.37% for the kernel alone at grade 0 and 72.34% with grade-2 bidirectional rescue on the full dataset, both below the monolithic full pipeline's 84.02% (−18.64 and −11.68 percentage points). That is where the measurement stands: kernel before recombination with the candidate pipeline, mate rescue not yet combinable on real data. It is not an accuracy verdict in either direction. Grade-2 rescue recovers about 37% of the grade-0 gap at +16.8% wall; the rest is not recoverable by rescue alone, and the full-data spliced position at grade 2 is unrecorded because the dump-accompanied attempt segfaulted. Next, the kernel goes back into the full pipeline. Speed and mapped rate get re-measured together, and accuracy gets judged against reference counts, not mapped totals.

Two lessons carry past this kernel. When the compute GPU is also the display GPU, launch duration belongs in the safety contract next to temperature. The ring timeout was not thermal and not a memory error. It was scheduling starvation, invisible to a memory-only batch cap. And integer width belongs in the contract too. A 32-bit absolute offset passed every synthetic test and killed two real-data runs at the same point, because only real data crosses 2^31 bases. Both fixes now live in the base channel — duration guard, width audit, fail-closed checks — not in this kernel alone. That is why build a family rather than a faster monolith.

What is not shown: accuracy equivalence with the monolithic pipeline or STAR on real data; carry-over of monolithic gene/isoform concordance to the kernel stage; throughput anywhere near server aligners. STAR's paper reports ~550M pairs/hour, about 150,000 pairs/s, on a 12-core server with a resident ~30 GB index [5]. At 8,778 pairs/s we are more than 15× slower. The position is unchanged — completion and operation on one thermally constrained laptop — with a compute core that later analysis lines can inherit, guards and measurement discipline included.

## 6. Limitations

1. **Mapped count is not accuracy.** Real-data accuracy of the kernel stage is not yet judged; the mapped-rate decreases against the monolithic pipeline's 84.02% — 65.37% for the kernel alone at grade 0 (−18.64 pp) and 72.34% with grade-2 rescue (−11.68 pp) — are real decreases on the same definition (§4.2). Rescued-read coordinate/strand/CIGAR/junction agreement, false positives, and MAPQ are unrecorded, including for the 20 synthetic reads mapped beyond the baseline count.
2. **Single completed ENCODE runs (n=1 each).** Grade 0 and full-data grade 2 are each one completed run with no replicate and no second real dataset for the kernel stage; SEQC was not re-run through the kernel. The dump-accompanied full grade-2 attempt segfaulted, so no dump-based full-data spliced count exists at grade 2, and the mate-rescue combination on ENCODE is unmeasured (tool field inconsistency on real-data spliced rows). Synthetic wall times are medians of n=3 with warm cache uncontrolled.
3. **Not a speed competitor.** Throughput is more than 15× below STAR literature values on server hardware; the ≈5.7× ratio against the monolithic pipeline is descriptive under changed conditions, not a controlled A/B, and monolithic throughput includes pacing rests (58.7% of wall time).
4. **Gene/isoform concordance not re-measured.** The concordance numbers in §2 must not be assumed to carry over to the kernel stage, because candidate generation and rescue changed.
5. **Registered vs experiment builds.** The registered align-search variant remains lib `a4c72d4d…` (build78); builds 93–114 are experiment builds measured but not yet promoted.
6. **CPU/GPU crossover partly unmeasured.** Warm-cache CPU was faster only at N≤256 pairs and GPU faster at N≥1,024; 256–1,024 was not measured and the 256 threshold is policy, not measurement (Figure S1).
7. **Thermal headroom finite.** ENCODE completion peaked at 75.5 °C against an 85 °C pause guard; sustained CPU computation on this machine remains thermally infeasible, and other machines/cooling are unmeasured. Baseline limits inherited here include one laptop, adapter handling unvalidated, and CPU stages remaining in the full path (§2).
8. **Synthetic ≠ real.** Stage shares, throughput, and the offset bug all show the synthetic control under-represents real-data behaviour. ENCODE is one dataset from one vendor pipeline; other quality profiles may shift candidate counts and stage shares again.
9. **Open items.** Split-stage decomposition on real data (75.0% of stage time), mate-rescue combination on ENCODE after the tool field-inconsistency fix, a dump-accompanied full grade-2 run for the spliced position, resident-process operation (index resident on GPU, no per-sample init; recorded direction, not implemented), pinned-memory init overlap (not implemented), finer crossover measurement, direct arithmetic-utilisation measurement, and build92 documentation.

![Figure S1](figures/figS1.svg)
*Figure S1. (a) Warm-cache CPU/GPU crossover; the 256–1,024-pair interval was not measured and the 256 threshold is policy. (b) Rescue accounting on the synthetic control (grade 0 mapped 199,968, gap 12 from gross disagreement 20+8; grade 2 mapped 199,976 at ~+33% wall, optional; mate rescue 32/32 → 200,000/200,000, already-mapped rows unchanged). Mapped count is not alignment accuracy; rescued-read agreement metrics remain unrecorded.*

## 7. Conclusion and next tasks

Several domain kernels now run registered into one thin base channel. This paper reported on one. For align-search, checkpoint at the back, resident state and duration-bounded batches gave speed without losing stability: byte-identical synthetic output at lower stage times, ENCODE complete in 1,398.2 s, peak 75.5 °C, no fault. Kernel mapped rate — 65.37% alone at grade 0, 72.34% with grade-2 rescue on the full dataset, against 84.02% for the monolithic full pipeline — is what measuring before recombination costs. Rejoin kernel, rescue and candidate stages, re-measure speed and mapped rate together, and close that gap. That is the next step.

---

## Authorship, contributions, and competing interests

- **Corresponding author:** Jongbong Park, DaNAgreen, Seoul, Republic of Korea (jbpark1121@danagreenbio.com)
- **CRediT author contributions:** Jongbong Park: Conceptualization, Methodology, Software, Validation, Formal analysis, Investigation, Data curation, Writing – original draft, Writing – review & editing, Visualization, Supervision, Project administration, Funding acquisition.
- **Competing interests:** The author declares no competing interests. No support was received from AMD or HP; the hardware used was purchased independently.
- **Funding:** This work was supported by the Uiseong County Green Bio Industry Development Zone Activation Support Program (의성군 그린바이오산업육성지구 활성화 지원 사업), Republic of Korea.

## Data and code availability

- **Read data:** NCBI SRA SRR897408 (SEQC/MAQC-III UHRR A rep1); ENCODE ENCSR000AFM replicate 1 (`ENCFF001SBH`, `ENCFF001SBI`); published STAR alignment `ENCFF796MMH.bam` (read-only reference). SEQC comparison data: GEO GSE47774, GSE56457; Bioconductor `seqc` 1.48.0 support tables.
- **Reference:** hg19 genome, GENCODE v19 annotation.
- **Code and records:** Public repository `https://github.com/jjoljjol/aiorsi-gpu-rnaseq` (monolithic-pipeline evidence). Kernel measurements: `KERNEL-MEASUREMENTS-20261225.md` (per-build hashes, medians, rejection rationale). ENCODE completion build114: lib `de69413b…`, hit dump 2,471,991,295 B, 24,547,399 lines, SHA-256 `3c015b40…`; synthetic dump identity `1f9d3476…` throughout; frozen synthetic baseline (build112) lib `8f2c63a4…` [LOG]. The kernel source repository is private at the time of writing; registered variant lib `a4c72d4d…` (build78).
- **Ethics:** No new human or animal data were generated; only publicly available datasets (SEQC/MAQC-III, ENCODE) and a synthetic control were used.

## References

1. SEQC/MAQC-III Consortium. A comprehensive assessment of RNA-seq accuracy, reproducibility and information content by the Sequencing Quality Control Consortium. *Nature Biotechnology* **32**, 903–914 (2014). doi:10.1038/nbt.2957.
2. Trapnell, C. et al. Differential analysis of gene regulation at transcript resolution with RNA-seq. *Nature Biotechnology* **31**, 46–53 (2013). doi:10.1038/nbt.2450.
3. Harrow, J. et al. GENCODE: the reference human genome annotation for The ENCODE Project. *Genome Research* **22**, 1760–1774 (2012). doi:10.1101/gr.135350.111.
4. Ahmed, N. et al. GASAL2: a GPU accelerated sequence alignment library for high-throughput NGS data. *BMC Bioinformatics* **20**, 520 (2019). doi:10.1186/s12859-019-3086-9.
5. Dobin, A. et al. STAR: ultrafast universal RNA-seq aligner. *Bioinformatics* **29**, 15–21 (2013). doi:10.1093/bioinformatics/bts635.
6. Liao, Y., Smyth, G. K. & Shi, W. featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. *Bioinformatics* **30**, 923–930 (2014). doi:10.1093/bioinformatics/btt656.
7. Li, H. et al. The Sequence Alignment/Map format and SAMtools. *Bioinformatics* **25**, 2078–2079 (2009). doi:10.1093/bioinformatics/btp352.
8. AMD. ROCm documentation. https://rocm.docs.amd.com/ (accessed 2026-12-22).
9. ENCODE Project Consortium. An integrated encyclopedia of DNA elements in the human genome. *Nature* **489**, 57–74 (2012). doi:10.1038/nature11247. Dataset ENCSR000AFM and files `ENCFF001SBH`, `ENCFF001SBI`, `ENCFF796MMH.bam` are ENCODE data products cited separately from the STAR method [5].

10. Quick, J. et al. Real-time, portable genome sequencing for Ebola surveillance. *Nature* **530**, 228–232 (2016). doi:10.1038/nature16996.
11. Hoenen, T., Groseth, A., Rosenke, K. et al. Nanopore sequencing as a rapidly deployable Ebola outbreak tool. *Emerging Infectious Diseases* **22**(2), 331–334 (2016). doi:10.3201/eid2202.151796.
12. Samarakoon, H. et al. Genopo: a nanopore sequencing analysis toolkit for portable Android devices. *Communications Biology* **3**, 538 (2020). doi:10.1038/s42003-020-01270-z.
13. Zorz, J. et al. SituSeq: an offline protocol for rapid and remote Nanopore 16S rRNA amplicon sequence analysis. *ISME Communications* **3**, 33 (2023). doi:10.1038/s43705-023-00239-3.
14. Perešíni, P., Boža, V., Brejová, B. & Vinař, T. Nanopore base calling on the edge. *Bioinformatics* **37**(24), 4661–4667 (2021). doi:10.1038/bioinformatics/btab528.
15. Robinson, M. D., McCarthy, D. J. & Smyth, G. K. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics* **26**, 139–140 (2010). doi:10.1093/bioinformatics/btp616.

---

## 한국어 병기 요약

- **위치:** 여러 도메인 커널(ODE·가상세포·펩타이드·추론·정렬)을 하나의 얇은 기본 채널에 등록해 구축했고, 이 논문은 그 중 정렬 커널(align-search) 하나에 대한 글이다. 다른 커널은 등록 상태와 대표 실측 1개씩만 표시한다.
- **서사:** 노트북을 포터블 분석 머신으로 사용한다(HP ZBook Ultra G1a, Ryzen AI Max+ Pro 395, Radeon 8060S, 범용 리눅스 CachyOS 기반 (커널 7.3.9-2-cachyos)). 분석 툴을 빌드해 서버처럼 돌리자 CPU 열폭주(STAR genomeGenerate Tctl 100.4°C)가 발생했고, 이를 최소화하려고 전 분석라인을 GPU화했다. 병목은 남았고, 빌드 언어를 Rust로 바꿔도 사라지지 않았다. 분석은 가능했으나 활용률 약 11%로 머신 스펙을 제대로 쓰지 못함을 확인했고, 오믹스 대용량 분석용 커널의 필요성을 인식해 커널 작업 → 최적화 → 실측 → 결과 → 이후 과제로 이어진다.
- **모놀리식 파이프라인 상세(§2):** SEQC mapped 91.39%, 유전자 log2 Pearson 0.949(GSE47774)·Spearman 0.796(RT-PCR), 정션 156,986개 중 annotated 90.35%, 깊이 보정 recall 92.72%. ENCODE mapped 84.02%(STAR 73.99%), 정션 일치 F1 0.8800(≥1)/0.9117(≥5), 유전자 Pearson 0.9520, 이소폼 0.9445, assigned 비율 0.99891. 한계(단일 노트북·2개 데이터셋·SEQC STAR 대조 없음·CPU 단계 잔존·열 천장 비균일)까지 본문에 복원했다. 게이트 임계값·스코어링 파라미터·후보 생성 세부 등 재현 가능한 노하우는 넣지 않았다.
- **왜 커널인가:** 먼저 만든 모놀리식 파이프라인은 GPU로 구축해 완주는 했지만 활용률 약 11%, 병목은 연산이 아니라 대기·검문·중복 읽기였다. 분석에 맞지 않던 구조를 분석 전용 커널로 다시 세운 것이 이 논문의 동기다. 속도는 그 효과다.
- **합성 결과:** dump 동일성(`1f9d3476…`) 유지, K3 750.2ms→324.3–324.8ms, 운영 기본값(시간 상한 15,000쌍) wall 중앙값 4.2283초. 3.7070초는 무제한 배치 참고값으로 운영점이 아니다. 합성 비율을 실분석 단축으로 외삽하지 않는다.
- **gap 12의 의미:** 합성 200,000 reads에서 기준선 mapped 199,980, 우리 grade0 199,968로 순격차 12건(0.006%)이다. 실제 불일치는 28건(기준선만 mapped 20건 + 우리만 mapped 8건)이 상쇄된 결과로, 정확도 차이가 아니라 같은 게이트에서 두 구현이 다르게 판정한 잔여이며 어느 쪽이 옳은지 미판정이다. mate rescue 결합 시 mapped 200,000으로 닫히고, 기준선 초과 20건 정확도는 미검증이다.
- **ENCODE 결과:** build114(실험 빌드; 등록 빌드는 build78 유지) grade0 단독으로 12,273,699쌍 1,398.2초, 8,778쌍/초(모놀리식 파이프라인 ENCODE 1,536쌍/초 pacing 포함과의 약 5.7배는 조건이 달라 기술적 비교), peak 75.5°C, 에러 없음, n=1, mate rescue 미적용(grade0 단독). mapped 65.37%(grade0 단독)는 모놀리식 전체 파이프라인 84.02%보다 -18.64pp 낮다. 속도와 나란히 보고한다. grade2 양방향 rescue를 전체 12,273,699쌍에 적용하면(n=1) mapped 17,757,327 reads(72.34%, grade0 대비 +6.97pp), wall 1,633.4초(7,514쌍/초), peak 67.5°C로, 모놀리식까지 잔여 -11.68pp다. unmapped_low 6,672,707, rescue_new_mapped 카운터 6,886,823(순증 1,710,291과 달라 카운터 그대로만 보고). dump 동반 전체 grade2 1차는 segfault, dump 없는 2차 완주라 전체 spliced(dump 기준)는 구멍이고, mate rescue 결합은 도구 필드 불일치로 아직 구멍이다. "같은 분석을 더 빠르게"는 출력이 바이트 동일했던 합성 통제에 한정하고, ENCODE에는 그 주장을 하지 않는다.
- **안정성:** 실패 3회(링 타임아웃 1회, 2^31 오프셋 절단 2회)를 기록에 포함했다. 실패 온도는 46–63°C로 열 문제가 아니었다.
- **한계:** mapped 개수는 정확도가 아니고, 실데이터 정확도·유전자/이소폼 일치도는 재측정 전이다. ENCODE grade0·grade2 모두 n=1이다. 등록 빌드는 build78(lib `a4c72d4d…`), build93–114는 실험 빌드다. STAR 서버 대비 15배 이상 느리며 속도 경쟁이 아니다.

