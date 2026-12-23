# 외부 3인 리뷰(SIM·Muse·Paperjury) 통합 답안 — 2026-12-23

대상: `jjoljjol/aiorsi-gpu-rnaseq` `83f48c7` 및 v3 개정 근거(project-internal evidence identifiers, available on request).
성격: 읽기 전용 조사 답안(당시 v2 원문 수정·커밋 없음; 새 정렬/STAR 실행 없음). 이 문서는 v3 개정 근거로 공개 저장소에 함께 수록했으며, 경로 표기는 공개용 상대경로/명령명 또는 project-internal evidence identifiers로 정리했다.
값이 기존 기록에 없으면 "기록 없음"으로 표시했다.

## A. SIM 검증 목록

- **A1. ENCODE 게놈 빌드:** hg19 + GENCODE v19. STAR BAM `ENCFF796MMH.bam` 헤더에 `@CO REFID:male.hg19`, `@CO ANNID:gencodeV19-tRNAs-ERCC`; GPU 실행 설정은 `hg19.fa` + `gencode.v19.annotation.gtf`, GPU/STAR 헤더 chr1 길이 249250621 일치. 근거: `runs/rnaseq_full_gpu_encode_ENCSR000AFM_20261222/star_extract/star_bam_header.sam` SHA-256 `8a2a5469…d097cd35`; `config_encode.json` SHA-256 `eb7dab15…86033ad6`; `analysis/accuracy_encode_results.json` SHA-256 `e3e985f9…a0bb782b6`.
- **A2. gfx1150 vs gfx1151:** 실제 장치는 **gfx1150**. `rocminfo` 직접 출력에서 `Name: gfx1150`, `Marketing Name: AMD Radeon 8060S Graphics`, `Device Type: GPU`; CPU는 AMD Ryzen AI Max+ PRO 395, NPU는 `aie2p Strix Halo`. 기존 문서에 prebuilt `libgasal.a`는 gfx1150용, 데스크톱 세션의 `HSA_OVERRIDE_GFX_VERSION=11.5.1`에서 HIP `device kernel image is invalid (200)` 오류, 러너는 `11.5.0` 고정 기록. 근거: 이번 조사에서 실행한 `rocminfo` 출력(파일 미저장), `70-docs/RNA-SEQ-FULL-GPU-PIPELINE-DESIGN-20261222.md`. gfx1151이 아님.
- **A3. ENCODE accession 및 비교 파일:** FASTQ 쌍 `ENCFF001SBH.fastq.gz` + `ENCFF001SBI.fastq.gz`(2×101 bp, reverse-stranded), STAR BAM `ENCFF796MMH.bam`, gene 비교는 `quantify/gene_counts_c3c.tsv` vs `star_extract/star_gene_counts.tsv`, isoform 비교는 `isoform/transcript_counts_c4d.tsv` vs `star_extract/transcript_counts_star.tsv`. **isoform 비교 대상은 RSEM 계열이 아니다**: 동일한 GPU c4d counting path(transcript 모델·EM)를 STAR BAM에 적용한 결과다. 근거: `analysis/accuracy_encode_results.json`(위 SHA), `quantify/gene_counts_c3c_summary.json` SHA-256 `5f3005f8…b4fb8a3d`, `isoform/isoform_counts_c4d_summary.json` SHA-256 `34151ce8…ed193bed`.
- **A4. STAR BAM 필터 상태:** `ENCFF796MMH`은 unique-only가 아니다. `star_flagstat.txt`: total records 25,899,296; primary 24,547,398; secondary 1,351,898; supplementary 0; duplicates 0; mapped 19,514,298 (75.35% of total records); primary mapped 18,162,400 (73.99% of primary reads); properly paired 18,162,400. gene counting 규칙은 primary mapped만 사용, secondary/supplementary/duplicate/QC-fail 제외, **MAPQ 필터 없음(MAPQ≥0)**, read-level, unstranded. GPU는 primary mapped 20,623,674/24,547,398=84.02%, secondary/supplementary 0. 따라서 **84.02% vs 73.99%는 둘 다 primary mapped/primary reads(분모 24,547,398)로 같은 정의**이고, 75.35%만 분모가 전체 25,899,296 레코드(secondary 포함)다. 근거: `star_flagstat.txt` SHA-256 `a8035de2…8f1c6d40`; `star_gene_counts_summary.json` SHA-256 `7063196c…f10200e8a`; `align/align_stats.json` SHA-256 `56ac2727…c525da3`.
- **A5. GASAL2 사용·커널·라이선스:** 사용함. `logs/align.log`에 `GASAL2 GPU kernel preloaded at start`; `mmap_align/gasal_batch.hpp`가 `gasal_aln_async`를 호출하고 GASAL2 subst score(match 2, mismatch 4, gap open 6, gap extend 1)를 설정; prebuilt `libgasal.a`는 gfx1150용(기존 문서). 정확한 컴파일 커널 심볼명은 기록 없음. **라이선스 파일/고지 문구는 로컬 repo·evidence·GASAL2 헤더 디렉터리에서 확인되지 않음(기록 없음).** 근거: `logs/align.log` SHA-256 `cd38157f…cec2e22d`; `scripts/rnaseq_full_gpu/mmap_align/gasal_batch.hpp` SHA-256 `05297e06…03b56c2d`.
- **A6. SEQC 비교 매트릭스 출처·RT-PCR:** GSE47774는 `GSE47774_SEQC_ILM_MAY.txt.gz`의 정확한 column `SEQC_ILM_MAY_A_1_L01_ATCACG_BD0E99ACXX` 사용; site/lane pooling 없음(L01 단일 컬럼). 공개 Subread/featureCounts transcript-level matrix를 UCSC refFlat `acc2gene`로 transcript RefSeq→gene symbol 합산. GSE56457는 `GSE56457_SEQC_qPCR_GEOSub.txt.gz`의 `SEQC_RTPCR_A`(PrimePCR Ct, TaqMan 아님) 사용, expression proxy `-Ct`, matched positive genes 14,966, Ct≤35 14,823. 정규화는 GPU total assigned 6,716,133 기준 log2(CPM+1)이며 `-Ct`와 Spearman 0.7956(전체) / 0.7996(Ct≤35). 근거: `runs/rnaseq_full_gpu_seqc_accuracy_20261222/analysis/public_truth_comparison.json` SHA-256 `861ac342…a97b657f`.

## B. Paperjury author-required

### B1. mapped 차액 분해와 assigned 비율
동일 counting path(primary mapped, unique-gene, secondary/supplementary 제외, MAPQ 무필터, read-level, unstranded) 기준:

| category | GPU | STAR BAM | 차이 |
|---|---:|---:|---:|
| primary mapped | 20,623,674 | 18,162,400 | +2,461,274 |
| assigned unique gene | 11,913,309 | 11,909,970 | +3,339 |
| ambiguous multi-gene | 374,358 | 385,685 | −11,327 |
| no exon overlap | 8,336,007 | 5,866,745 | +2,469,262 |
| primary unmapped | 3,923,724 | 6,384,998 | −2,461,274 |
| secondary records | 0 | 1,351,898 | −1,351,898 |

- GPU primary mapped = 11,913,309 + 374,358 + 8,336,007 = 20,623,674; STAR primary mapped = 11,909,970 + 385,685 + 5,866,745 = 18,162,400.
- GPU가 더 mapped한 2,461,274 reads는 거의 전부 exon overlap이 없는 reads(+2,469,262)이고, ambiguous가 11,327 감소, assigned는 3,339 증가했다.
- assigned 총합 비율 = 11,913,309 / 11,909,970 = **1.000280**. mapped 차이(2.46M)가 assigned 차이로 이어지지 않은 이유는 위 분해대로 차액이 no-exon-overlap에 집중됐기 때문.
- GPU assigned/primary mapped = 57.77%, STAR = 65.57%; GPU assigned/total reads = 48.53%, STAR = 45.99%. STAR `unknown_chrom_primary_mapped=159,192`는 별도 필드로 기록되어 있으며, 합 검증상 assigned+ambiguous+no-overlap이 primary mapped와 같으므로 추가 카테고리가 아닌 부분집합으로 보이나 상세 귀속은 기록 없음.
- 근거: `quantify/gene_counts_c3c_summary.json`, `star_extract/star_gene_counts_summary.json`, `analysis/accuracy_encode_results.json`.

### B2. junction F1·precision·recall
ENCODE 우리 GPU vs 공개 STAR BAM, 일치 키는 `(chrom, 1-based intron_start, intron_end, strand)` **정확 일치**; ±bp tolerance 없음. support threshold는 **양쪽 각자의 support에 동일 threshold 적용**(GPU calls는 GPU support≥t, STAR calls는 STAR support≥t).

| threshold | GPU calls | STAR calls | TP | FP(GPU-only) | FN(STAR-only) | precision | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ≥1 | 118,713 | 112,473 | 101,717 | 16,996 | 10,756 | 0.8568 | 0.9044 | 0.8800 |
| ≥3 | 86,006 | 87,848 | 79,175 | 6,831 | 8,673 | 0.9206 | 0.9013 | 0.9108 |
| ≥5 | 71,727 | 74,254 | 66,548 | 5,179 | 7,706 | 0.9278 | 0.8962 | 0.9117 |
| ≥10 | 51,016 | 53,520 | 47,523 | 3,493 | 5,997 | 0.9315 | 0.8879 | 0.9092 |
| ≥20 | 30,247 | 32,377 | 28,197 | 2,050 | 4,180 | 0.9322 | 0.8709 | 0.9005 |

- F1은 truth-set F1이 아니라 **STAR BAM 대비 agreement 지표**로 표기해야 한다. support-weighted precision/recall은 ≥1에서 0.9646/0.9799, ≥5에서 (기록은 표 참조).
- 좌표만 비교(strand 무시)한 경우 ≥1 TP 101,764, precision 0.8572, recall 0.9061, F1 0.8810(ILI 0.000… 수준 차이).
- SEQC site-level 비교는 Bioconductor `seqc` 1.48.0 ILM_junction_<SITE>_<SAMPLE>.rda(24개 site×sample)와 MAY_A Subread table 사용. 좌표 규약: `Location1`(0-based intron start)+1 = GPU `intron_start`, `Location2`(1-based intron end) = GPU `intron_end`; shift scan 결과 dstart=+1,dend=0에서 144,360 matched로 최적. 비교 키는 **chrom+start+end(좌표 단위, strand 무시)**, 정확 일치. MAY_A t=1: GPU calls 156,982, matched 144,360, precision proxy 0.9196, recall 0.2550; t=5: calls 78,273, matched 76,696, precision proxy 0.9799, recall 0.1355; t=10: calls 47,829, matched 46,999, precision proxy 0.9826, recall 0.0830. support ≥1/≥3/≥5/≥10/≥20 분포는 GPU 전체 기준 156,982 / 100,974 / 78,273 / 47,829 / 23,091.
- **최소 overhang은 기록 없음.** 공개 STAR BAM 헤더/로그에 STAR 실행 인자(min overhang 포함)가 없다. GPU junction calling은 별도 최소 overhang 파라미터가 없고, alignment 단계 필터(`aligned_q ≥ max(15, L/2)`, score 제한, chain/spliced block 제약; clip split plan 생성 시 clip_len≥8)만 존재한다. 이를 STAR의 최소 overhang과 동일시할 수 없다.
- 근거: `analysis/compare_encode_star.py`, `analysis/accuracy_encode_results.json`; `seqc_site_support/seqc_site_support_results.json` SHA-256 `bf316545…9bdcc2e7`; `seqc_recall_audit/recall_audit_results.json` SHA-256 `d93548f7…8398750d`; `scripts/rnaseq_full_gpu/mmap_align/main.cpp` SHA-256 `48a9a76f…f082967`.

### B3. depth-matched recall 절차와 통계 의미
- 기준: SEQC single-lane GPU junction support vs MAY_A Subread table. 원 recall = 144,360 / 566,100 = 25.5008%.
- depth ratio `f = gpu_total_support / mayA_total_support = 1,954,431 / 242,808,044 = 0.00804928439685466`. f로부터 effective support threshold = ceil(1/f) = **125**.
- MAY_A support ≥125인 reference junction n=125,193에 대해 GPU support≥1 matched 116,083, **depth-matched recall = 116,083 / 125,193 = 0.927232 (92.72%)**.
- 랜덤레인 기대치는 binomial thinning 근사 `1 − exp(−f·S)`를 reference junction의 MAY_A support 분포에 대해 평균한 값 = **0.947012 (94.70%)**; observed/expected = 0.97911. 즉 92.72%는 랜덤레인 기대보다 약 1.98%p 낮다.
- 92.72% vs 94.70%의 **신뢰구간·bootstrap·통계 검정은 기록 없음**. 따라서 "1.98%p 차이가 통계적으로 유의하다"고 말할 수 없고, 방향성(랜덤 기대보다 약간 낮음)과 고지지 미매칭 초과분(관측 9,110, 기대 6,633.7, 초과 2,476.3)만 기록되어 있다.
- 미매칭 421,740의 분해(support≥125): M1 non-genomic/ERCC 299; M2 non-canonical 0; S_low(depth 미달) 412,331; M3 boundary shift 1–2 bp 20; R_high_support_no_shift 9,090. 그중 depth-detectable unmatched 9,110, shift within 10 bp any 277(outside 2 bp 257). 즉 25.50%의 대부분은 single-lane depth 한계다.
- 근거: `seqc_recall_audit/recall_audit_results.json`(위 SHA), `seqc_site_support/seqc_site_support_results.json`(위 SHA).

### B4. 상관·보정·strata·isoform
- pseudocount/정의: gene-count 상관은 `log2(count+1)`, 양쪽 raw count≥t 유전자만; SEQC CPM은 GPU total assigned **6,716,133** 기준 log2(CPM+1). ENCODE gene 상관은 CPM 미사용 raw `log2(count+1)`.
- universe/strata n:
  - SEQC GSE47774: GPU 57,820 genes/55,765 symbols, public 43,919 rows/23,090 symbols, **shared symbols 20,718**; both≥10 n=13,260; both≥50 n=10,508.
  - ENCODE: shared gene IDs **57,820**; both≥10 n=15,355; both≥50 n=11,280; isoform shared transcripts 196,520, both≥10 n=28,657.
  - SEQC isoform strata: single RefSeq isoform 9,109 symbols(both≥10 n=4,188), multi 11,609 symbols(both≥10 n=9,072).
- 주요 상관:
  - ENCODE gene raw log2(Pearson/Spearman): all 0.95279/0.92611; ≥10 0.96840/0.96940; ≥50 0.97392/0.97552.
  - SEQC GSE47774 raw log2: all 0.94900/0.94367; ≥10 0.88829/0.88581; ≥50 0.84987/0.84105. CPM log2: all 0.94306/0.94367; ≥10 0.88833/0.88581; ≥50 0.85019/0.84105.
  - SEQC isoform-stratified CPM ≥10: single Pearson 0.95153/Spearman 0.95195; multi 0.87589/0.86985.
  - GSE56457: n=14,966 Pearson 0.59337/Spearman 0.79562; Ct≤35 n=14,823 Pearson 0.60765/Spearman 0.79961.
  - ENCODE isoform log2: all 0.9452/0.9094(n=196,520); ≥10 0.9587/0.9533(n=28,657); |FC|>1 5.18%.
- **slope/intercept/CCC/구간별 median log2 ratio는 기록 없음.** 존재하는 편차 요약: SEQC CPM log2FC both≥10 median 0.36197, frac|FC|>1=0.1604; both≥50 median 0.39546, frac|FC|>1=0.1477. ENCODE CPM log2FC ≥10 mean +0.0167, MAD 0.0170, |FC|>1=2.94%; ≥50 mean −0.0130, MAD 0.0184, |FC|>1=1.92%. 2배 이내 비율 자체는 직접 기록 없음(보조 계산: SEQC 83.96%/85.23%, ENCODE 97.06%/98.08%).
- **SEQC r 0.949→0.888→0.850 하락 원인은 직접 검증 기록 없음.** 기존 문서는 count-unit 차이(GPU read-level vs 공개 matrix transcript-level), isoform 합산(annotation/assignment) 가능성을 설명하지만 기계적으로 검증하지 않았음; single vs multi strata의 차이(0.9515 vs 0.8759)와 median log2FC(+0.560 vs −0.086)가 단서.
- **isoform Pearson 방법:** 동일 GPU path를 양쪽 BAM에 적용. spliced read는 exact intron-chain + flanking exon bounds, unspliced read는 16kb bin→unique exon containment→exon→transcript, gene-consistent candidates만; ambiguous reads는 sparse EM 100회, integer count는 gene 합을 보존하는 largest-remainder. multi-mapper는 EM expected allocation.
- **fallback 2.44% / 97.56%는 기록 없음.** 기록된 실제 값: GPU fallback `367,432 / 11,913,309 = 3.0842%`; STAR `224,005 / 11,909,970 = 1.8808%`. fallback은 transcript candidate가 없는 gene-assigned read를 gene 안에서 compatible transcript counts 비례(없으면 GENCODE transcript length 비례)로 배분하는 것. 분모는 assigned reads.
- 근거: `public_truth_comparison.json`(위 SHA), `star_gene_counts_summary.json`/`gene_counts_c3c_summary.json`, `isoform/isoform_counts_c4d_summary.json` 및 `star_extract/isoform_counts_star_summary.json`; `encode/accuracy_encode_results.json`.

### B5. DEG 12/12 검사 정의·허용오차·기준·재실행
- 12개 검사는 `t3fix` report(2026-12-23) 기준: repeat 1, sample_perm_seed1–5(5), row_perm_seed1–3(3), chunk_256 1, chunk_1024 1, checkpoint_resume 1 = 합 12. `chunk_all`은 별도 PASS 검사(2 데이터셋)로 12개에 포함되지 않음.
- 기준값은 **자체 이전 구현(baseline)**이며 edgeR 등 독립 통계 대조가 아니다. 허용오차는 사실상 0: repeat/perm/chunk/checkpoint에서 TSV SHA 동일, log2FC/padj maxdiff 0, r=1, Jaccard=1; `chunk_all`도 SHA 일치·전 항목 maxdiff 0. (형식 반올림/기록상 tolerance는 엄격 일치).
- betacf 수정 후 **12개 전부 재실행**되어 12/12 PASS(09:29 KST LOG); 루트 `report.json`의 10/12 FAIL overall은 수정 전 역사 기록으로 남아 있음.
- T4는 in-process stop/resume과 별도 CLI stop/resume(RC=75→resume RC=0, SHA 동일)까지 검증했으나 **실제 SIGKILL 및 95°C stop-and-resume은 미검증**.
- 근거: `40-evidence/RNA-SEQ-GPU-DEG-REPRO-20261223/t3fix_20261223/report.json` SHA-256 `e9a835f0…dff603e5`; 같은 폴더 `logs/`; `t3fix_20261223/README.md`; 루트 `report.json`(pre-fix 역사).

### B6. GPU 사용률·단계별 시간·메모리·인덱스
- GPU 사용률 측정: `scripts/hw-monitor.sh`가 `rocm-smi --showuse --showmeminfo vram --showclocks --showtemp --showpower --json`로 `GPU use (%)`를 읽어 `gpu_use_pct`로 기록; Tctl/edge는 `sensors`의 `Tctl:`/`edge:`; 모니터 간격 설정 0.25 s, 실제 행 간격은 약 0.58 s(ENCODE 13,703행/7,988.45 s), SEQC 약 0.52 s(6,946행/3,644 s).
- ENCODE alignment: wall 7,988.446 s(stage record 7,989.79 s), `gpu_use_pct` mean **11.03%**, max 60.00%, min 0; peak VRAM **6.47 GB**; peak Tctl 59.0 °C(hw summary; stage JSON 56.9 °C); host max RSS **8,560 MiB**; host mem used max 17.75 GB. 동일 실행의 GPU kernel/stage 기록: seed kernel 142.275 s, candidate kernel 462.684 s, seed host stage 3,296.900 s, candidate GPU stage 1,501.663 s, GPU extension 119.657 s, load index 53.414 s, load reads 48.607 s, write 220.765 s. 이 항목들의 합은 total wall과 약 2,742 s 차이가 나며, 그 잔여 시간의 항목별 분해는 기록 없음.
- SEQC alignment: wall 3,644.133 s, `gpu_use_pct` mean **11.20%**, max 86.00%; peak VRAM 5.18 GB; peak Tctl 84.4/84.5 °C; max RSS 8,533 MiB; GPU seed kernel 45.719 s, candidate kernel 117.112 s, extension 32.903 s.
- 주요 단계 표(기존 기록):

| stage | wall | GPU/compute | peak Tctl | peak VRAM/비고 |
|---|---:|---:|---:|---:|
| SEQC QC | 2.131 s | 1.690 s | 53.1 | 1.762 GB(process) |
| SEQC alignment | 3,644.133 s | seed 45.719 + cand 117.112 + ext 32.903 s | 84.4/84.5 | 5.18 GB |
| SEQC junction classification | 4.362 s(guard 7.0) | 0.802 s | 80.8 | 0.0378 GB |
| SEQC BAM GPU inflate | 1.454 s(stage 3.0) | 783.275 ms | 59.5 | 4.93 GB |
| SEQC gene quant final C3 | 21.427 s(guard 24.0) | 4.429 s | 93.1 | 1.9277 GB |
| SEQC C3b C++ parser | 3.584 s | 2.122 s(parse 189.3 ms) | 53.4 | 출력 SHA 동일 |
| SEQC C3c Rust parser | 3.509 s | 2.091 s(parse 147.8 ms) | 52.0 | 출력 SHA 동일 |
| ENCODE alignment | 7,988.446 s | mean 11.03%, max 60% | 59.0/56.9 | 6.47 GB |
| ENCODE isoform c4d | 26.21 s | 7.917 s | 57.5 | device 4.93 GB; summary peak 12.3956 GB(inflate 포함) |

- 인덱스 크기: `hybrid_k15_w10.idx` **4.6 GB**(612,850,803 entries, k=15,w=10), `exons.bin` 13 MB, `junctions.bin` 5.3 MB, `gene_model.bin` 6.9 MB.
- 근거: `logs/align_hw.summary.txt` SHA-256 `99f9c79d…f394b6d0`, `logs/align_hw.csv`, `logs/align_hw.csv.monitor.log`, `align/align_stats.json`, SEQC `hw.summary.txt`, `run_stats.json`, `gene_counts_thermal.json`, `rust_port_comparison.json`.

### B7. thermal guard·센서·전원·실패 이력
- **센서 정의:** `sensors` 출력의 `Tctl`(AMD control temperature)과 `edge`; `Tctl`은 GPU 다이 접합온도 직접 측정이 아니라 제어용 온도 센서다. 모니터 설정 0.25 s, 실제 유효 샘플 약 0.58 s. ambient 온도는 **기록 없음**. 전원 프로파일은 ENCODE 폴더의 `power_profile_*.txt`가 pre/post 모두 `balanced`로 기록되어 있음(증거 README의 "실행 중 power-saver" 문구와 **불일치**; 실제 power-saver 실행 여부는 기록 불명). throttling 별도 카운터/클럭 제한 이력은 **기록 없음**; hw CSV flags는 모두 `ok`(ENCODE 13,703/13,703, SEQC 6,946/6,946).
- **pause 0의 의미:** alignment 내부 `thermal_pause_count=0`은 내부 임계(예: 85/95)에 닿지 않아 pause가 없었다는 뜻이지, 열 pacing이 없었다는 뜻이 아니다. ENCODE alignment는 pace waits 11회(110.864 s), SEQC alignment는 pace waits 18회(347.536 s) + burst rests 1,910회(2,872.720 s)가 있었고, downstream 단계는 별도 80/75/92 guard로 실제 pause가 있었다. "held"는 모니터링 하에서 임계 이하로 유지됐다는 의미로 쓰되, 아래 단계별 실패·고온 기록을 함께 제시해야 한다.
- **95°C stop-and-resume은 미검증:** 직접 시도 2회는 95.2/95.4°C에서 중단(RC=143, 산출물 없음)되었고, 성공한 실행의 최고는 93.0/93.1°C였다. 95°C 도달 후 resume/완주한 사례는 없다. DEG T4의 95°C/SIGKILL도 미검증(CLI checkpoint stop RC=75는 열 기준 아님).
- **실행별 임계값:** SEQC align warn 90/abort 95, pace 66/62, burst 0.8 s on/1.5 s off; SEQC downstream SAM/sort/equivalence등 pause 80/resume 75/abort 92; SEQC junction/quant warn 85/resume 80/kill 95(quant retry는 rise_abort_c=0); ENCODE align warn 85/resume 80/kill 95, pace 72/68; recall audit duty 1.2 s on/3.0 s off, ≤90 감속/≥95 stop; site support cap 90.
- **기록된 실패·고온 시도 전체(기존 로그에 남은 것):**

| 시도/단계 | 결과 | wall | peak Tctl | guard/비고 |
|---|---|---:|---:|---|
| SEQC quant attempt 1 | rc 143, 산출물 없음 | 7.0 s | 93.5(monitor; hw CSV 88.9) | warn85/resume80에서 pause·resume 후 rise_abort 15.3°C/10 s ≥15°C로 SIGTERM |
| SEQC quant final C3 | rc 0 | 24.0 s guard(21.427) | 93.1 | warn85/resume80/crit95, 5 pauses, rise_abort=0 |
| SEQC SAM validation | rc 0 | 55.02 s | 92.4 | 80/75/92, 18 pauses |
| SEQC SAM repair | rc 0 | 4.0 s | 88.8 | 1 pause |
| SEQC BAM sort/index | rc 0 | 80.17 s | 86.1 | 2 pauses |
| SEQC BAM verify tools | rc 0 | 9.1 s | 87.4 | 2 pauses |
| SEQC BAM equivalence | rc 0 | 40.73 s | 89.2 | 13 pauses |
| SEQC recall audit direct attempt 1 | rc 143, 산출물 없음 | — | 95.2 | 95°C guard 중단 |
| SEQC recall audit direct attempt 2 | rc 143, 산출물 없음 | — | 95.4 | 95°C guard 중단 |
| SEQC recall audit code-error attempt | 실패, 산출물 없음 | 19 s | 93.6 | 코드 오류 |
| SEQC recall audit final | rc 0 | 222 s | 93.0 | duty 1.2 on/3.0 off, stop 0회 |
| SEQC STAR 시도 | exit 105, genome load 전 실패 | — | — | `genomeParameters.txt` 없음(STAR index 경로, 열 문제 아님) |
| SEQC site support 직전 실행 | rc 0 | — | 83.6 | cap 90; 최종 실행 82.9 |
| ENCODE alignment/isoform | rc 0 | 7,988.446 / 26.21 s | 59.0 / 57.5 | pause/kill 0; ENCODE는 pace waits 11 |

- 근거: `align_hw.summary.txt`, `gene_counts_thermal.json`, `bam4_manifest.json`, `seqc_recall_audit/recall_audit_results.json`, README §7, `power_profile_*.txt`.

### B8. 방법 명세 표·pseudocode·adapter
| 항목 | 기록값 | 근거 |
|---|---|---|
| index | minimizer k=15, w=10, 612,850,803 entries, max_occ=200, 93 chrom; hg19+GENCODE v19 | `align_stats.json`, `main.cpp`, `reference/hg19/hybrid_index/` |
| seed/candidate | GPU minimizer seed(both strands); `go_capture`: unique anchors가 locus를 bracket, `min_qgap=30`, `max_span=200000`; `max_cands=6`, `max_chain_cands=10`, `splice_window=5`, `max_split_plans=4`, `passes=2` | `align_stats.json`, `main.cpp`, `run_stats.json` |
| DP scoring | GASAL2 score: match=2, mismatch=4, gap_open=6, gap_extend=1 (`gasal_aln_async`); 수용 필터: aligned query ≥ max(15, L/2), score ≥ L | `gasal_batch.hpp`, `main.cpp` |
| MAPQ | `best/second` score 비율: second≤0→60; second<75% best→60; <90%→30; <best→10; 같으면 0; unmapped 0. **counting에서 MAPQ 무필터** | `main.cpp` `mapq_from_scores`; summary `mapq_filter: none` |
| rescue/pass2 | 별도 rescue 알고리즘 기록 없음. pass2는 pass1에서 발견한 novel junction을 재사용해 unresolved reads 재시도(ENCODE retried 5,626,641, improved 193,141) | `align_stats.json`, `main.cpp` |
| strand | aligner는 read strand 보존; gene/isoform counting은 **unstranded(s=0, both strands)**. ENCODE library metadata는 reverse-stranded, R1 same fraction 0.00585/STAR 0.00564 | summaries, `accuracy_encode_results.json` |
| adapter | full read(adapter 포함)로 seed/DP 후 비정렬 말단을 CIGAR `S` soft clip으로 출력; pre-trimming 없음. **soft-clip 비율·clip 길이 분포·trimming 선행 비교는 기록 없음** | `main.cpp` (push_op `'S'`), scripts에 trim 도구 없음 |

**Go/Weiqi-style 탐색 규칙(기록으로부터 재구성한 pseudocode; 원논문에 정식 pseudocode는 기록 없음):**
```
for each read pair:
  seed both strands with GPU minimizers -> unique anchors & loci
  if go_capture: keep anchors inside interval bracketed by unique anchors
     (query gap >= 30, genomic span <= 200000); drop conflicting/outside anchors
  build candidate loci from unique anchors + GTF exon/junction cache (max_cands)
  for each unanswered read:
     tasks = unspliced + known splice + novel + exon-chain (max_chain_cands)
     GPU DP extend each candidate (GASAL2, score match2/mismatch4/gap6/1)
     accept if aligned_q >= max(15,L/2) and score >= L; choose best score
     if split/chain enabled: try split plans (max 4) at exon boundaries
  pass2: add novel junctions supported in pass1; retry partial/unmapped reads
  output SAM CIGAR (soft clips at ends) + junction support
  update MAPQ from best/second score (60/30/10/0)
```
- 이는 `main.cpp`의 flag/flow와 `align_stats.json`에서 정리한 것이며, 논문 expression "Go/Weiqi-style"에 대응하는 formal pseudocode/탐색 순서 정본은 별도 기록 없음.

### B9. C++/Rust 교체 before/after
| 구현 | wall | GPU/compute | peak Tctl | 출력 일치 |
|---|---:|---:|---:|---|
| C3 Python CPU parser (교체 전) | 21.427 s (guard 24.0) | GPU 4.429 s | 93.1 °C | 기준 |
| C3b C++ parser (`bam_parse_c3b`) | 3.584 s | GPU 2.122 s; parse 189.3 ms | 53.4 °C | TSV SHA `942520b7…ef1bd` 일치 |
| C3c Rust parser (`bam_parse_rs`) | 3.509 s | GPU 2.091 s; parse 147.8 ms | 52.0 °C | TSV SHA `942520b7…ef1bd` 일치 |

- 21.4→3.58 s와 93.1→53.4°C는 C3→C3b(C++ parser) 변화; C3b→C3c(Rust)는 3.584→3.509 s, 53.4→52.0°C. parsed-array SHA 동일; loader fingerprint/index/genome/junction/exon hash 동일. Synthetic 100k-pair Rust aligner는 SAM/junction SHA 동일(22.419 s vs FFI 21.88 s).
- 근거: `rust_port_comparison.json` SHA-256 `4efa1364…57d02e`, `rust_cache_loader_comparison.json`, `SHA256SUMS.txt`.

### B10. 그림 원자료 경로
- 공개 preprint에 있는 그림은 **Figure 1 `preprint/figures/mapping-methods.png` 하나**이며, scatter/MA pair, junction histogram, 열·util 시계열 그림 파일과 plotting script는 공개 repo·evidence에서 확인되지 않음(기록 없음).
- 사용 가능한 원자료:
  - gene scatter/MA: ENCODE `quantify/gene_counts_c3c.tsv` + `star_extract/star_gene_counts.tsv`; SEQC `gene_counts` TSV + `GSE47774_SEQC_ILM_MAY.txt.gz`; 잔차 상위표 `analysis/gene_residuals_top100.tsv`/`isoform_residuals_top100.tsv`(전체 plot-ready paired table은 기록 없음).
  - junction histogram: `align/junctions.tsv`(또는 classified `junction/junctions_classified.tsv`), `seqc_site_support/site_support_concordance.tsv`, `recall_audit_results.json`의 support bins.
  - 열/util 시계열: ENCODE `logs/align_hw.csv`(13,703행), `logs/align_hw.summary.txt`; SEQC `hw.csv`(6,946행), `hw.summary.txt`, `gene_count_bam_hw.csv`, `gpu_events.csv`; 각 downstream `*_hw.csv`.
- plot-ready source file/그림 생성 스크립트는 기록 없음.

## C. Muse·Paperjury valid-fixable 문구 수정안(적용 전 제안)

- **C1. 제목/초록 기여 (b):**
  - 제목(현행 "GPU-only RNA-seq on a single laptop iGPU: …") → **"GPU-first RNA-seq on a single laptop iGPU: alignment, junction classification, quantification, and thermal control"**.
  - 초록 (b) "replacement of the whole analysis path with GPU kernels" → **"offloading the main compute stages — compression checks, seeding, extension, junction classification, and gene/isoform counting — to the laptop iGPU, while retaining CPU file I/O, one-time annotation preparation, BAM parsing/text handling, and CPU samtools BAM sort/index"**.
  - 본문 line 212의 "the whole analysis path — … — was moved onto the laptop iGPU"도 같은 수준으로 수정 권장.
- **C2. 처리량·GPU 사용률 문단 초안:**
  > Alignment throughput was **1,232 read pairs/s** on SEQC (4,490,383 pairs / 3,644.133 s) and **1,536 read pairs/s** on ENCODE (12,273,699 pairs / 7,988.446 s). These are end-to-end alignment-stage rates for this in-house aligner on one laptop, not a head-to-head speed comparison with STAR. Mean GPU-use was **11.20% (max 86%)** on SEQC and **11.03% (max 60%)** on ENCODE (`rocm-smi` sampling, configured 0.25 s, effective row cadence about 0.58 s). The low mean GPU-use shows that the alignment stage was largely CPU/host-bound (candidate generation, I/O, and orchestration); it is not evidence of efficient GPU saturation.
- **C3. mapped 우위를 sensitivity 개선으로 단정하지 않는 문단 초안:**
  > On ENCODE, the GPU aligner reported 20,623,674 primary mapped reads (84.02%) versus 18,162,400 (73.99%) for the published STAR BAM. However, the extra mapped reads were accompanied by +2,469,262 more reads with no exon overlap, −11,327 fewer ambiguous multi-gene reads, and only +3,339 more uniquely assigned reads; applying the same counting path to both BAMs gave nearly identical assigned totals (11,913,309 vs 11,909,970; ratio 1.00028). The higher mapped rate therefore **does not demonstrate higher sensitivity**; no truth-set or spike-in sensitivity estimate was recorded.

## 기록 없음 목록
1. A2 `rocminfo` 출력 파일 자체(이번 조사에서 stdout으로만 확인, 저장 안 함).
2. A5 GASAL2 라이선스 파일/고지 문구, 정확한 컴파일 커널 심볼명.
3. B2 SEQC 같은 입력에 대한 완료된 STAR truth junction(기존 STAR 시도는 exit 105 실패); STAR 최소 overhang/실행 인자; GPU 최소 overhang 별도 기준.
4. B3 depth-matched recall 차이(92.72% vs 94.70%)의 CI·bootstrap·통계 검정.
5. B4 slope/intercept/CCC/구간별 median log2 ratio/2배 이내 비율의 직접 기록; SEQC r 하락 원인의 기계적 검증; isoform fallback "2.44%/97.56%" 및 그 분모(기록된 값은 3.0842% GPU, 1.8808% STAR).
6. B5 edgeR 등 독립 통계 대조; 실제 SIGKILL 및 95°C stop-and-resume.
7. B6 ENCODE alignment wall 잔여 약 2,742 s의 항목별 분해.
8. B7 ambient 온도, throttling 카운터, 실제 실행 중 power-saver 증빙(파일은 전부 balanced), 95°C 도달 후 resume 완주 사례.
9. B8 soft-clip 비율·clip 길이 분포, trimming 선행 비교, "Go/Weiqi-style" 정식 pseudocode.
10. B10 scatter/MA pair·junction histogram·열/util 시계열의 plot-ready source table/그림 파일/plotting script.

## 새 런이 필요하다고 판단되는 항목(실행 없이 이유만)
- **B2:** SEQC 동일 입력의 STAR 정렬 완료(기존은 genomeParameters.txt 누락 exit 105) — SEQC junction truth P/R/F1 및 최소 overhang 비교에는 새 STAR 실행이 필요.
- **B3·B4·B10:** 새 정렬은 불필요하나 기존 테이블로 CI/통계 검정, slope/intercept/CCC/구간별 요약, plot-ready source 생성 스크립트 실행이 필요.
- **B5(선택):** edgeR 등 독립 대조를 요구하면 외부 R 도구 실행 필요.
- **B7:** 95°C stop-and-resume의 실제 검증 및 ambient/throttle 기록은 새 열 스트레스 실행과 센서 로깅이 필요(고온 위험; 실행 전 승인 필요).
- **B8:** adapter soft-clip 분포·trimming 선행 비교는 기존 SAM 재파싱 또는 새 정렬/전처리 실행 필요; STAR 인자 확인은 STAR 재실행/메타데이터 확인 필요.
- **B6:** alignment 잔여 시간의 정확한 GPU/CPU 분해는 계측 추가 재실행 필요.
