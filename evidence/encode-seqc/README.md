# RNA-seq GPU 검증 기록: ENCODE ENCSR000AFM rep1 대조 · SEQC site-level support 대조 · int64 BAM offset 패치

- 작성: 2026-12-23 KST (Buffy / Freebuff Desktop)
- 상태: 완료 (외부 도구 신규 실행 없음); 07:09 KST 후속 지시(plain BAM 삭제·bam_sha256 수정·git 커밋) 반영은 §6, 07:16 KST SEQC recall 원인 분해 감사는 §7, 07:39 KST 남은 해시 오기 수정·커밋은 §8 참조
- 머신: HP ZBook Ultra G1a (Ryzen AI Max+ PRO 395 / Radeon 8060S, gfx1150, ROCm/HIP), hg19 + GENCODE v19
- 증거 폴더: `40-evidence/RNA-SEQ-GPU-ENCODE-SEQC-20261223/`
- 기계가독 요약: `report.json` (schema `ai-drylab.rnaseq_gpu_encode_seqc_validation.v1`)
- 실행 폴더(외장 데이터 디스크):
  - ENCODE: `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_encode_ENCSR000AFM_20261222/`
  - SEQC site support(신규 분석): `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_seqc_site_support_20261223/`
  - SEQC GPU 기존 정렬 결과: `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_real_seqc_srr897408_gpugzip_align_bam4_resume/`

## 0. 이번 턴 수행 내용 (2026-12-23 06:45→07:05 KST)

1. SEQC site-level junction support 대조 완료. ZBook 기존 GPU 정렬 산출물(`junctions.tsv`)을 그대로 사용하고, Bioconductor `seqc` 1.48.0 공개 junction support 테이블(ILM 6개 site × sample A–D, 24개 `.rda`)과 Nature Biotechnology 2014 Supplementary Data 3(MOESM15)을 Python 표준 라이브러리 R-XDR 리더로 읽어 비교했다. R/Rscript는 설치되어 있지 않으며, 새 패키지 설치·STAR·salmon·featureCounts 실행은 하지 않았다.
2. int64 BAM offset 패치를 `scripts/rnaseq_full_gpu/` 원본 스크립트에 반영·재빌드·검증했다.
3. ENCODE 대조 결과와 SEQC 대조 결과를 이 폴더에 정식 기록했다(수치·입력/출력 해시·실행 명령 포함).

---

## 1. ENCODE ENCSR000AFM rep1: 우리 GPU vs 기존 STAR BAM `ENCFF796MMH.bam`

- 입력: `ENCFF001SBH.fastq.gz` + `ENCFF001SBI.fastq.gz` (2×101 bp, reverse stranded, 24,547,398 reads)
- 참조: hg19 + GENCODE v19
- STAR는 신규 실행하지 않았고, ENCODE 공개 정렬 BAM을 읽기 전용 대조로만 사용했다.
- 상세 파일: `encode/accuracy_encode_results.json` (SHA-256 `e3e985f9542e362b163b0b5680fdbfbdb080d681dc6dc3c45179e18a0bb782b6`)

### 1.1 매핑·정렬

| 항목 | 우리 GPU | 기존 STAR BAM |
|---|---:|---:|
| primary mapped reads | 20,623,674 (84.02 %) | 18,162,400 (73.99 %) |
| flagstat mapped(보조 정렬 포함) | 20,623,674 | 19,514,298 (75.35 %) |
| properly paired | 17,915,892 (72.98 % of total; 86.87 % of mapped) | 18,162,400 |
| both mapped / singleton / diff chr | 20,285,634 / 338,040 / 1,418,271 | 18,162,400 / 0 / 0 |
| SAM 레코드 검증 | 24,547,398 레코드, CIGAR qlen 불일치 5건만 수정(`out.repaired.sam`), 오류 0 | - |

- 정렬 wall 7,988.45 s, 피크 Tctl 59.0 °C (edge 56.0 °C), VRAM 피크 6.47 GB, pause/kill 0회.
- 염색체별 청크 경계 이어 붙이기(BAM 변환·정렬·인덱스) 유지, Docker samtools로 BAM/BAI 생성.
- reverse stranded 확인: R1 same 0.00585 / R2 same 0.99303 (STAR 0.00564 / 0.99413).

### 1.2 Splice junction 3분류 및 STAR 대비 P/R/F1

| GPU support ≥ | GPU calls | STAR calls | TP | Precision | Recall | F1 | support-weighted P | support-weighted R |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 118,713 | 112,473 | 101,717 | 0.8568 | 0.9044 | **0.8800** | 0.9646 | 0.9799 |
| 3 | 86,006 | 87,848 | 79,175 | 0.9206 | 0.9013 | **0.9108** | 0.9654 | 0.9681 |
| 5 | 71,727 | 74,254 | 66,548 | 0.9278 | 0.8962 | **0.9117** | 0.9652 | 0.9623 |
| 10 | 51,016 | 53,520 | 47,523 | 0.9315 | 0.8879 | **0.9092** | 0.9647 | 0.9509 |
| 20 | 30,247 | 32,377 | 28,197 | 0.9322 | 0.8709 | **0.9005** | 0.9645 | 0.9423 |

- 3분류(support ≥1): 우리 annotated 101,987 (85.91 %) / known-unannotated 5,809 / unannotated 10,917; STAR 106,203 / 4,978 / 1,292.
- 공통 junction의 strand 포함 class 일치 100 %, 좌표 기준 99.88 %.

### 1.3 Gene count (c3c, read-level) vs STAR

- 총 할당 리드: 11,913,309 vs 11,909,970 (비율 **1.00028**); detected >0: 22,695 vs 19,784 (공유 gene 57,820).
- log2 raw 전수(Pearson/Spearman): **0.9528 / 0.9261**; 양쪽 ≥10 (n=15,355): **0.9684 / 0.9694**; CPM log2 ≥10: 0.9695 / 0.9694.
- log2FC(CPM, ≥10): mean +0.0167, MAD 0.0170, |FC|>1 2.94 %; ≥50: mean −0.0130, MAD 0.0184, |FC|>1 1.92 %.
- 잔차 상위: `encode/gene_residuals_top100.tsv` (pseudogene/7SK 계열이 우리 쪽 높고, RPL9/RPS28/HSPA1B/RNU1-1/RPL7 등이 STAR 쪽 높음).

### 1.4 Isoform count (c4d)

- 공유 transcript 196,520, detected >0: 65,249 vs 61,550; log2 전체 **0.9452 / 0.9094**; 양쪽 ≥10 (n=28,657) **0.9587 / 0.9533**; |FC|>1 5.18 %.
- 잔차 상위: `encode/isoform_residuals_top100.tsv`.
- 피크 Tctl 57.5 °C(c4d), VRAM 4.93 GB(pipeline 통계 피크 12.6 GB는 GPU inflate 단계 포함), pause/kill 0회.

### 1.5 실행 명령·해시·전원 프로파일

- 정렬/전처리: `bash runs/rnaseq_full_gpu_encode_ENCSR000AFM_20261222/run_recode_qc_align.sh`
  - 내부: `gpugzip recode` → `python3 scripts/rnaseq_full_gpu/run_full_gpu.py --config <run>/config_encode.json --stages qc,align` (2 core taskset, guard warn 85/resume 80/crit 95)
- 후속 단계: `bash runs/rnaseq_full_gpu_encode_ENCSR000AFM_20261222/run_downstream.sh`, 실패 3단계는 `bash runs/rnaseq_full_gpu_encode_ENCSR000AFM_20261222/analysis/run_missing_stages.sh`로 재실행(SAM 검증→BAM/BAI/flagstat→GPU inflate→junction c2→c3c→c4d→compare; STAR 추출은 기존 STAR BAM 읽기 전용).
- 전원 프로파일: 실행 중 `power-saver`, 종료 후 `balanced` 원복 확인 (`encode/power_profiles.txt`).
- 주요 출력 SHA-256 (`encode/run_outputs_sha256.txt` 전체):
  - `align/out.sam` `bd0d6a14c5b0430a04a7ddbc9dd5a613348c5d6feed165ffd41b91ce14e2ea6a`
  - `align/out.repaired.sam` `1292772a11752290ebf48e4bc5dc8c19d1493fa00cbda5d56844af3bfa88c156`
  - `align/junctions.tsv` `cf3e58bfbea307b5e544e3d2fde0bc1cef2fbc1a2b63a9a4a2d0aa117d58a8ca`
  - `bam/out.sorted.bam` `5e7a73f0cc8254c430cb41c723244ea19632f0d67d88eef9d803e1c713ab906c`
  - `bam/out.sorted.bam.bai` `5876be8e288de8b08bacc2d161da4996f2e2360c5b22c03dd550d59f67f109c2`
  - `junction/junctions_classified.tsv` `3126aa8c3b8fe83d07dc946f8a40ff42e4f690f11bafb704c65d3cc02d78bac2`
  - `quantify/gene_counts_c3c.tsv` `b8c0ec41e31ba08b21b437bc354fca2004f2b08cfe7d3f4ff597f6d083331274`
  - `isoform/transcript_counts_c4d.tsv` `55dff3b355efcd16564a10e61aff6356c0a7aca248c9080e664a64c84980416d`
  - `analysis/accuracy_encode_results.json` `e3e985f9542e362b163b0b5680fdbfbdb080d681dc6dc3c45179e18a0bb782b6`

---

## 2. SEQC site-level junction support 대조 (2순위)

### 2.1 방법과 참조 데이터 (읽기 전용)

- 대상 GPU 결과: SEQC SRR897408 (ILM MAY site sample A lane L01, 4,490,383 pairs) 기존 ZBook GPU 정렬의 `junctions.tsv` (156,986행, 좌표 기준 156,982개; 같은 좌표 양 strand 4쌍). 입력 SHA-256 `5246c8f80c25bb98af250adac00a330a6f45bfb6f251387e080445d0b52404f0`.
- 참조 1: Bioconductor `seqc_1.48.0.tar.gz` (`64f2681f58086e0c4fd12ff7d9f586d2ab4e0d351a5d99be253e983b99809e00`) 내 `ILM_junction_<SITE>_<SAMPLE>.rda` 24개(AGR/BGI/CNL/COH/MAY/NVS × A/B/C/D). 각 파일 컬럼 `Chromosome, Location1, Location2, nSupportingReads` (Subread/Subjunc junction read support). 24개 `.rda` SHA-256은 `seqc_site_support/rda_sha256.txt`.
- 참조 2(보조): `41587_2014_BFnbt2957_MOESM15_ESM.zip` (`4f76770f8d228bae55f646254ec834b6a5d2218591b1985cea6013662889242a`) 내 `SupplementaryData3.tab` (칼럼 Subread, r-make, Magic, AceView 0/1 플래그).
- R/Rscript가 없어 `.rda`(XZ+R XDR v2 직렬화)는 순수 Python 표준 라이브러리 리더(`seqc_site_support/read_rda.py`)로 읽었다. pandas groupby·외부 도구·신규 패키지 없음.
- 좌표계 검증(shift scan, MAY_A vs GPU):
  - `(Location1+1, Location2)` 일치 **144,360**; `(Location1, Location2)` 그대로는 2; 그 외 ±2 shift는 195 이하. 즉 참조 `(Location1, Location2)`는 0-based intron start / 1-based intron end이고, GPU `intron_start = Location1 + 1`, `intron_end = Location2`.
  - MOESM15는 GPU와 **좌표 그대로** 일치 149,729 (`start+1`은 70) → `chr.start.end` = GPU `(intron_start, intron_end)`.

### 2.2 같은 site·같은 샘플(MAY site sample A) 대조

GPU 156,982개 좌표 중 **144,360개(91.96 %)** 가 SEQ C MAY_A 테이블에 존재; MAY_A 566,100개 중 25.50 %를 GPU 단일 lane이 포착.

| GPU support ≥ | GPU calls | MAY_A에 존재 | precision proxy | recall vs MAY_A | F1 |
|---|---:|---:|---:|---:|---:|
| 1 | 156,982 | 144,360 | 0.9196 | 0.2550 | 0.3993 |
| 3 | 100,974 | 98,438 | 0.9749 | 0.1739 | 0.2951 |
| 5 | 78,273 | 76,696 | 0.9799 | 0.1355 | 0.2380 |
| 10 | 47,829 | 46,999 | 0.9826 | 0.0830 | 0.1531 |
| 20 | 23,091 | 22,743 | 0.9849 | 0.0402 | 0.0772 |

- `precision proxy` = GPU 호출 중 참조 junction 테이블에 있는 비율(실험적 truth 기준 precision이 아님), `recall` = 참조 junction 중 GPU가 support ≥ t로 호출한 비율.
- 공통 144,360개의 support 일치(MAY_A): log2 support Pearson **0.8191**, Spearman **0.8829**; 양쪽 ≥10(n=46,945): Pearson 0.8365, Spearman 0.8378; GPU/MAY_A 중앙값 비 0.00934 (단일 lane vs site 전체 깊이 차이; support 구성비 정규화 log2 Pearson 0.8210).

### 2.3 다른 SEQC 사이트 대조 (sample A, 6개 site)

| site | ref junction 수 | GPU 공통 | precision proxy (t=1) | recall (t=1) | precision proxy (t=5) | recall (t=5) | log2 support Spearman (공통) |
|---|---:|---:|---:|---:|---:|---:|---:|
| AGR | 630,537 | 143,319 | 0.9130 | 0.2273 | 0.9791 | 0.1215 | 0.8798 |
| BGI | 540,654 | 142,800 | 0.9097 | 0.2641 | 0.9788 | 0.1417 | 0.8791 |
| CNL | 522,487 | 142,635 | 0.9086 | 0.2730 | 0.9793 | 0.1467 | 0.8506 |
| COH | 535,458 | 142,739 | 0.9093 | 0.2666 | 0.9793 | 0.1431 | 0.8785 |
| MAY | 566,100 | 144,360 | 0.9196 | 0.2550 | 0.9799 | 0.1355 | 0.8829 |
| NVS | 593,306 | 143,199 | 0.9122 | 0.2414 | 0.9796 | 0.1292 | 0.8777 |

- 24개 site×sample 테이블 합집합(2,080,058 junction; MOESM15 Subread 플래그 합과 동일 규모) 대비 GPU 공통 146,132 (93.09 %), t=10 precision proxy 0.985, recall 0.0227.
- site별 A–D 합집합(any sample) 기준 결과와 전체 6 site × 4 sample 세부는 `seqc_site_support/site_precision_recall.tsv`, `site_support_concordance.tsv`, `seqc_site_support_results.json`에 있음.

### 2.4 site 검출 개수(몇 개 site가 지지하는가) — sample A

| 지지 site 수 k | SEQC junction 수 | GPU 검출 수 | GPU 회복률 | GPU support ≥10 회복률 |
|---:|---:|---:|---:|---:|
| 1 | 475,155 | 1,023 | 0.0022 | 0.0001 |
| 2 | 149,139 | 809 | 0.0054 | 0.0003 |
| 3 | 86,380 | 783 | 0.0091 | 0.0004 |
| 4 | 64,490 | 874 | 0.0136 | 0.0009 |
| 5 | 61,235 | 1,398 | 0.0228 | 0.0010 |
| 6 | 298,639 | 140,596 | **0.4708** | 0.1568 |

- GPU가 호출한 156,982개 좌표의 site 지지 분포: 6개 site 모두 140,596 (89.56 %), 5개 1,398, 4개 874, 3개 783, 2개 809, 1개 1,023, 어느 sample A 테이블에도 없음 11,499 (7.33 %).
- A–D any 포함 6개 site 지지 기준도 유사: k=6 회복률 0.2825 (143,238/507,022), 전체 표는 `seqc_site_support/site_detection_count_anyAD.tsv`.

### 2.5 GPU 3분류 class별 site 지지

| GPU class | GPU junction | MAY_A 존재 | 비율 | 평균 지지 site 수(sample A) | ≥2 site 비율 |
|---|---:|---:|---:|---:|---:|
| annotated | 141,830 | 138,041 | 0.9733 | 5.83 | 0.9760 |
| known_but_unannotated | 8,659 | 5,077 | 0.5863 | 3.06 | 0.5652 |
| unannotated | 6,493 | 1,242 | 0.1913 | 0.93 | 0.1750 |

- MAY_A 미존재(GPU-only) 12,622개: median support 1, support ≥10 830개, 평균 지지 site 0.19, annotated 비율 0.30. MAY_A 공통 그룹: median support 5, 평균 지지 site 5.93, ≥2 site 비율 0.9962.

### 2.6 MOESM15 보조 대조 (도구 consensus)

- GPU contig에 해당하는 3,565,421행 파싱; 도구별 플래그 수(파싱 범위 내): Subread 2,078,896 / r-make 3,374,269 / Magic 2,138,847 / AceView 343,037.
- GPU 호출(t≥1)의 precision proxy: Subread 0.9309, r-make 0.9490, Magic 0.9158, AceView 0.9042; ≥2 도구 consensus 0.9482, ≥3 도구 0.9375.
- GPU 호출(t≥10) precision proxy: Subread 0.9855, r-make 0.9950, Magic 0.9646, AceView 0.9943; ≥2 도구 0.9965.
- recall은 참조가 200만~340만 junction으로 크므로 낮음(AceView 0.414 at t1; ≥2 tools 0.065). 상세 `seqc_site_support/seqc_site_support_results.json`의 `moesm15_tool_consensus_aux`.

### 2.7 실행 명령·자원·한계

- 명령:
  ```
  tar -xzf .../seqc_1.48.0.tar.gz --wildcards 'seqc/data/ILM_junction_*.rda' --strip-components=2
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 taskset -c 0,1 \
    python3 -u analysis/seqc_site_support_compare.py
  ```
- wall 48.2 s (rc=0), 2 코어 제한, Tctl 52.5→82.9 °C(최종 실행), 최대 83.6 °C(직전 실행)로 허용 상한 90 °C 이내. 로그 `seqc_site_support/logs/`.
- 한계:
  1. GPU 입력은 MAY site sample A의 **lane L01 단독**(4.49M pairs)이고 Bioconductor site 테이블은 site 전체 데이터 합산으로 보이므로, 위 recall은 단일 lane 기준 하한이다.
  2. SEQC 테이블에는 strand 컬럼이 없어 chrom/start/end로만 매칭했다(GPU 양 strand 동일 좌표 4쌍은 support 합산).
  3. GPU junction에는 SEQC hg19 테이블에 없는 alt/hap contig가 포함되고, 참조에는 GPU gene model에 없는 ERCC junction이 포함된다(서로 미매칭으로 집계).
  4. precision proxy는 참조 호출 테이블 포함 비율이며 실험적 truth 기준 precision이 아니다.

---

## 3. int64 BAM offset 패치를 `scripts/rnaseq_full_gpu/`에 반영

- 배경: `bam_scan_boundaries`가 record offset을 int32로 저장해 2 GiB 초과 plain BAM에서 실패하던 문제. ENCODE 후속 단계에서 로컬 패치(int64 offset, reader가 offsets 파일 크기 8×n_records로 int64 감지)로 검증했고, 이번에 원본 스크립트에 반영했다.
- 변경 파일(백업: `scripts/rnaseq_full_gpu/backup_20261223_before_int64_offsets/`):
  - `bam_scan_boundaries.cpp`: int32 offset → int64 offset, 2 GiB 제한 제거, meta의 BAM 크기 `%lld`, stdout JSON `bam_size`도 `%lld`.
    - old `41756e488f3b804920f3e2cf99f52fd7db6737919903bdfc919135d625c9abfb` → new `fc6411d035a1bf53b474b1273a1bdf69a0286163b3182d6c6af25bf432f43af4`
  - `bam_parse_tx_gpu.py`: offsets 파일 크기 == 8×n_records이면 `<i8`로 읽고 아니면 `<i4`로 읽는 스냅샷 패치 반영.
    - old `f88cbb84172185e79449e503af00a5de2feeb487194ac183a49a44653e21d983` → new `5d3a2e66caf3d20ecb1f9c762d072018beace1c8435f7b83ea56222a3244ac53`
  - 재빌드 바이너리 `bam_scan_boundaries`: `6151f060c7e8d5c2ccd33da006bdf6a3b5309f4cfc4a1fef2768ea5bbeaae2b9` (old `c99c48990a02b438348eb8cc86433dce096cbeef291c61a06bba639de2e74499`)
- 빌드: `g++ -O3 -std=c++17 -o scripts/rnaseq_full_gpu/bam_scan_boundaries scripts/rnaseq_full_gpu/bam_scan_boundaries.cpp`
- 검증(5,864,835,033 B > 2 GiB plain BAM, 2코어): `n_records = 24,547,398` (SAM 검증 레코드 수와 일치), offsets 196,379,184 B = 8×n_records (int64), 마지막 offset 5,864,834,806 < BAM 크기, stdout `bam_size` 5,864,835,033 (양수). scan_ms 1401.6. 원문 `int64_patch/build_and_test.txt`, diff `int64_patch/int64_offsets.diff`.
- 주의: `gene_count_bam_gpu_c3c.py`는 이 헬퍼(offsets 파일)가 아니라 별도 배열 헬퍼를 쓰므로 영향 없음. `transcript_count_bam_gpu_c4d/c4e.py`는 `bam_parse_tx_gpu.py`를 import하므로 패치가 함께 적용된다.

---

## 4. 이 폴더의 파일

- `report.json` — 전체 수치·해시·한계·미결 사항 기계가독 요약
- `encode/` — ENCODE 비교 원본 JSON, 잔차 TSV, SAM 검증 JSON, 설정, 실행 스크립트 3종, 보조 패치 cpp/스크립트, `run_outputs_sha256.txt`, `power_profiles.txt`, 해시 수정 기록 `bam_sha256_fix.txt`·`hash_sha256_fix_20261223.txt`, 수정한 summary JSON 사본 3종(`star_gene_counts_summary.json`, `isoform_counts_star_summary.json`, `gene_counts_c3c_summary.json`)
- `seqc_site_support/` — 결과 JSON/TSV 6종, 비교·RDA 리더 스크립트, RDA 24개 SHA 목록(`rda_sha256.txt`), 참조 SHA(`reference_sha256.txt`), GPU 입력(`junctions.tsv`, `run_stats.json`, `junction_classification*.json/.tsv`), 로그 3종
- `int64_patch/` — old/new 소스·바이너리 해시, diff, 빌드·검증 명령/출력
- `seqc_recall_audit/` — SEQC recall 원인 분해 감사 결과(§7): 결과 JSON, 모티프·문턱 그리드 TSV, 도구별 TSV, 지지 구간·깊이 대조 TSV, 분해 TSV, 미회복 상위 200, 스크립트, 실행/열 로그, `commands.txt`, `run_outputs_sha256.txt`
- `SHA256SUMS.txt` — 이 폴더 파일 전체 SHA-256 (MANIFEST 등록은 `90-dev-tools/verify_evidence_integrity.py` 실행으로 수행)

## 5. 남은 일 / 필요한 결정

1. **plain BAM 삭제 완료 (2026-12-23 07:13 KST)**: 활용처·의존성 점검 후 `bam/out.sorted.plain.bam` (5,864,835,033 B)와 `star_extract/star.plain.bam` (6,686,271,926 B), 합계 12,551,106,959 B (11.69 GiB)를 삭제했다. 상세 `encode/plain_bam_cleanup.txt`.
2. **bam_sha256 오기 수정 완료 (2026-12-23 07:15 KST)**: `quantify/gene_counts_c3c_summary.json`과 `isoform/isoform_counts_c4d_summary.json`의 `inputs.bam_sha256`을 실제 BAM 해시 `5e7a73f0cc8254c430cb41c723244ea19632f0d67d88eef9d803e1c713ab906c`로 고쳤다. 수정본과 전후 값은 `encode/bam_sha256_fix.txt`, `encode/gene_counts_c3c_summary.json`, `encode/isoform_counts_c4d_summary.json` 참조.
3. **남은 해시 메타데이터 불일치 수정 완료 (2026-12-23 07:39 지시, §8)**: `gene_counts_c3c_summary.json`의 `inputs.bai_sha256`을 실제 `5876be8e…f109c2`로, STAR summary 2개의 `inputs.bam_sha256`을 실제 `ENCFF796MMH.bam` 해시 `903bf8da…52de1`로 고쳤다. 계산 영향 없음. 상세 `encode/hash_sha256_fix_20261223.txt`.
4. **git 커밋**: 07:09 지시에 따라 이번 변경분을 커밋(§6). `scripts/rnaseq_full_gpu/`와 실행 폴더 요약 JSON은 git 저장소 밖(`<DATA_ROOT>/.../portfolio`)에 있어, git 커밋에는 증거 폴더 안의 old/new 사본·수정본 사본·기록 파일이 포함된다.
5. SEQC recall은 단일 lane(L01) 기준치이며, site 전체 깊이와 공정 비교하려면 MAY site 다른 lane GPU 결과가 필요(현재 미보유). 07:16 지시 원인 분해 감사 결과는 §7: 단일 lane 깊이 차이(S<125)가 미매칭의 97.77%를 설명하고, 실제 누락은 고지지 9,090개(참조의 1.61%, 랜덤 lane 기대 초과 약 2,476개)로 남는다.
6. §7 recall 감사 산출물은 실행 폴더와 이 증거 폴더에 기록했지만 **git 커밋은 하지 않았다**(07:16 지시에 커밋 요청 없음). 증거 무결성 재앵커링(`verify_evidence_integrity.py --reanchor`)은 수행했다.

## 6. 07:09 KST 후속 작업 기록

- plain BAM 의존성 점검: `40-evidence/MANIFEST.json`에서 `plain.bam` 항목 0건, 증거 SHA 목록(`SHA256SUMS.txt`, `encode/run_outputs_sha256.txt`)에 plain BAM 해시 없음. 남은 참조는 재실행용 스크립트, `int64_patch/build_and_test.txt`(검증 명령), README/report 문구뿐. 최종 산출물은 이미 생성 완료. 재생성 원본 `bam/out.sorted.bam`(5e7a73f0…), `bam/out.sorted.bam.bai`(5876be8e…), `ENCFF796MMH.bam`(903bf8da…)은 보존.
- 삭제 후 `bam/`에는 `out.sorted.bam`과 `out.sorted.bam.bai`만 남음. `star_extract/`에서 `star.plain.bam` 제거됨(다른 산출물 유지). 디스크 여유: 삭제 전 사용 425,300,819,968 B → 삭제 후 412,724,871,168 B (`<DATA_ROOT>/AIOS_DATA`, 12,575,948,800 B 감소).
- `bam_sha256` 수정 전후:
  - `quantify/gene_counts_c3c_summary.json`: `47febe4fbabc1d94dc754012acd5758e3e30f8d096fe93b45335d72e4907ce12` → `5e7a73f0…ab906c`; 파일 SHA `032e5c57…` → `9782681349d62a0e5f9aa9d1af050a1b1e3f9f27aa95d2f379bee4b27d32d906`
  - `isoform/isoform_counts_c4d_summary.json`: `47febe4fbabc1d94dc754012ac5758e3e30f8d096fe93b45335d72e4907ce12`(63자, 형식 오류) → `5e7a73f0…ab906c`; 파일 SHA `7687451c…` → `34151ce8d55f643871bf2a483c6e7e161849c587a03dc797b17c20bced193bed`
- 증거 갱신: 수정본 사본 2개 및 `encode/plain_bam_cleanup.txt`, `encode/bam_sha256_fix.txt` 추가, `report.json`·`README.md` 갱신, `SHA256SUMS.txt` 재생성, `verify_evidence_integrity.py --reanchor` 통과.

---

## 7. SEQC recall 원인 분해 감사 (2026-12-23 07:16 지시, 07:36 KST 기록)

목적: SEQC MAY_A 대조 recall 25.50%가 방법론·문턱 차이인지 실제 누락인지 분리. 입력은 기존 GPU `junctions.tsv`(156,986행/156,982좌표, 총 support 1,954,431)와 기존 공개 참조 3종(SEQC rda 24개, MOESM15, hg19.fa)만 사용했다. STAR·salmon·featureCounts·R/Rscript 미실행, 신규 패키지 미설치.

- 모티프 검증: hg19.fa(93 contig, mmap)에서 경계 2-mer를 뽑아 GPU `donor_acceptor`(strand 반영)와 전수 대조 → **156,986/156,986 일치, 불일치 0**. SEQC 좌표는 `(Location1+1, Location2)` 관례 그대로 사용.
- 결과 파일: `seqc_recall_audit/recall_audit_results.json` (SHA-256 `d93548f767f2491970285ba6dc863cae5dfe34b94ed407b4d32970148398750d`), 그리드 TSV `e6d0802a790da417aad82a64e1f21b5558f82394e68cd6451f8e566d399a7ee5`, 도구 TSV `53f72ca3c454b94fc89f97c1c4755cf2dc40317ab1e60eca57c8bb0800001699`, 스크립트 `ffcab3f437835c0666f2f504ea6fef697abe9bdb97cb842f1327c0dd9299991f`.

### 7.1 같은 문턱·모티프 필터 재채점 (MAY_A; precision proxy / recall)

SEQC rda Subread 테이블은 genomic 구간 **565,801개 전부 GT-AG**였다(non-canonical 0, ERCC/non-genomic 299). GPU는 canonical 99.85%(GT-AG 98.96%)이므로 모티프 필터만으로는 recall이 거의 오르지 않고 precision proxy만 오른다.

| 적용 규칙 (참조 / GPU) | GPU calls | ref 수 | matched | precision proxy | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|
| 기준: 전체 / 전체, t≥1 | 156,982 | 566,100 | 144,360 | 0.9196 | 0.2550 | 0.3993 |
| canonical / canonical, t≥1 | 156,748 | 565,801 | 144,360 | 0.9210 | 0.2551 | 0.3996 |
| GT-AG / GT-AG, t≥1 | 155,348 | 565,801 | 144,360 | **0.9293** | 0.2551 | 0.4004 |
| canonical 동일 문턱 t≥3 | 100,874 | 350,461 | 98,349 | 0.9750 | 0.2806 | 0.4358 |
| canonical 동일 문턱 t≥5 | 78,205 | 285,422 | 76,617 | 0.9797 | **0.2684** | 0.4214 |
| GT-AG 동일 문턱 t≥5 | 77,536 | 285,422 | 76,617 | **0.9881** | 0.2684 | 0.4222 |
| canonical 동일 문턱 t≥10 | 47,793 | 225,218 | 46,945 | 0.9823 | 0.2084 | 0.3439 |
| canonical 동일 문턱 t≥20 | 23,075 | 185,822 | 22,717 | 0.9845 | 0.1223 | 0.2175 |

- 참조만 canonical로 거르고 GPU 전체를 유지해도 t≥5에서 recall 0.1355→0.1356 수준(분모 변화만)이라, 낮은 recall의 주원인은 모티프가 아니다.
- 다른 5개 site(sample A)도 동일 문턱 t≥5에서 recall 0.2439–0.2994, precision proxy 0.9787–0.9796으로 같은 패턴.
- MOESM15 도구별(GPU canonical, t≥1 / t≥5, precision·recall): Subread 0.9323·0.0703 / 0.9845·0.0370; r-make 0.9502·0.0441 / 0.9943·0.0230; Magic 0.9160·0.0674 / 0.9642·0.0354; AceView 0.9053·0.4137 / 0.9924·0.2262. MOESM15에는 support 값이 없어 문턱은 GPU 쪽에만 적용했다.

### 7.2 깊이 보정 하한 비교 (MAY_A)

GPU 단일 lane 총 junction support 1,954,431 / MAY_A 총 support 242,808,044 → f = **0.008049**(약 124배). 참조 support S에서 L01 기대 검출 확률 = 1−exp(−f·S).

| MAY_A support 구간 | ref 수 | GPU matched | 관측 회복률 | 랜덤 lane 기대 | 관측/기대 |
|---|---:|---:|---:|---:|---:|
| 1 | 133,372 | 714 | 0.0054 | 0.0080 | 0.67 |
| 2–4 | 147,007 | 2,249 | 0.0153 | 0.0210 | 0.73 |
| 5–9 | 60,204 | 2,639 | 0.0438 | 0.0513 | 0.85 |
| 10–19 | 39,396 | 3,763 | 0.0955 | 0.1034 | 0.92 |
| 20–49 | 34,175 | 7,029 | 0.2057 | 0.2207 | 0.93 |
| 50–99 | 20,278 | 8,451 | 0.4168 | 0.4319 | 0.96 |
| 100–124 | 6,176 | 3,432 | 0.5557 | 0.5915 | 0.94 |
| 125–249 | 20,392 | 14,485 | 0.7103 | 0.7570 | 0.94 |
| 250–499 | 24,408 | 21,904 | 0.8974 | 0.9373 | 0.96 |
| 500–999 | 28,292 | 27,741 | 0.9805 | 0.9948 | 0.99 |
| 1000–1999 | 25,239 | 25,136 | 0.9959 | 1.000 | 1.00 |
| 2000–4999 | 18,540 | 18,499 | 0.9978 | 1.000 | 1.00 |
| ≥5000 | 8,322 | 8,318 | 0.9995 | 1.000 | 1.00 |

- 깊이 대응 하한(문턱 t=1 ↔ MAY_A support ≥125): ref 125,193 중 116,083 회복, **recall 0.9272** (랜덤 lane 기대 0.9470, 관측/기대 0.979).
- 문턱별 깊이 대응(양쪽 canonical): t=3 ↔ S≥373: GPU t≥3 recall 0.9125 (n=91,184); t=5 ↔ S≥622: recall 0.8967 (n=71,644); t=10 ↔ S≥1243: recall 0.8772 (n=43,400).
- 반대로 S<125(n=440,608)는 관측 회복률 0.0642 vs 랜덤 기대 0.0710.

### 7.3 GPU 정션 모티프·지지 분포와 정션-like 필터 탈락률

- 모티프(좌표 156,982): GT-AG 155,348 (98.96 %), GC-AG 1,253 (0.80 %), AT-AC 147 (0.09 %), 기타 234 (0.15 %); canonical 합 156,748 (99.85 %), non-canonical 234 (0.15 %).
- GPU-only(MAY_A 미존재) 12,622개(8.04 %) 중 1,634개가 non-GT-AG(GC-AG/AT-AC/기타 전량; GT-AG의 MAY_A 존재율 144,360/155,348=92.93 %). 즉 이 1,634개는 서열 오류가 아니라 SEQC 표가 GT-AG만 담는 관례 때문에 미매칭으로 잡힌 것이다.
- support 분포: median 4; 25/75/90/99 백분위 2/12/27/116; <3 56,008 (35.68 %), <5 78,709 (50.14 %), <10 109,153 (69.53 %), ≥10 47,829 (30.47 %).
- 필터 탈락률: GT-AG만 → 1,634개(1.04 %); canonical만 → 234개(0.15 %); canonical & support≥3 → 56,108개(35.74 %); canonical & support≥5 → 78,777개(50.18 %); GT-AG & support≥5 → 79,446개(50.61 %).

### 7.4 결론 3분할 (MAY_A 566,100개 기준; 미매칭 421,740개 = 74.50 %)

| 원인 칸 | 수치 | 근거 |
|---|---:|---|
| 방법론 차이 | 참조 모티프 불일치 **0**; ERCC/non-genomic **299** (참조의 0.05 %); 경계 ±1–2 bp shift **20**, ±3–10 bp 추가 **257**; GPU 쪽 GT-AG-only 관례 탈락 **1,634 calls** (GPU 호출의 1.04 %, GPU-only 12,622개의 12.94 %; precision proxy 0.9196→0.9293, +0.97 pp) | SEQC 표가 GT-AG-only라 참조 non-canonical 0; GPU non-GT-AG 1,634개 전량 MAY_A에 없음 |
| 지지 문턱·깊이 | 미매칭 중 **412,331** (참조의 **72.84 %**, 미매칭의 97.77 %)이 깊이 대응 하한 S<125; 이 구간 관측 회복 6.42 % vs 랜덤 lane 기대 7.10 %; L01은 MAY_A의 약 0.805 % support(124분의 1) | support 1 구간 회복 0.54 %·기대 0.80 %, support≥1000 구간 99.7 %; 깊이 대응 S≥125 t≥1 recall 92.72 % vs 기대 94.70 % |
| 실제 누락 | 고지지(S≥125) 미매칭·±2 bp shift 없음 **9,090** (참조의 **1.61 %**, 깊이 검출가능 125,193개의 7.27 %); ±10 bp 넓힌 shift에도 277개만 shift로 설명되어 **8,833** 남음; 랜덤 lane 기대 초과분 **2,476** (고지지, MAY_A의 0.44 %), 전체 초과분 5,476 (0.97 %) | 9,090개 중 8,483개가 24개 site×sample 표 전부에 존재, 9,084개가 ≥12개 표에 존재; median support 203, support≥1000 146개; 상위 chr1 895, chr2 625, chr12 488 |

- 요약: recall 25.50 %의 낮은 값은 대부분 **단일 lane 깊이 차이(약 98 %의 미매칭이 S<125)** 로 설명된다. 방법론(모티프·ERCC·경계 shift) 몫은 참조 기준 0.1 % 수준이고, 대신 GPU 호출 precision proxy에는 GT-AG-only 관례로 1,634개(1.04 %)가 영향한다. 실제 누락은 고지지에서도 랜덤 lane 기대를 약간 웃도는 수준(고지지 미매칭 9,090개, 초과분 2,476개)으로 남는다.
- 한계/확인 못 한 것: (1) MAY_A 총 read 수가 rda에 없어 f는 junction support 합 비율(근사)이다. (2) site 테이블의 lane 구성이 파일에 없어 L01 기여도를 비례 가정했다. (3) 고지지 미매칭 9,090개의 원인(mapping anchor 길이·repeat·커버리지 편향)은 이번에 진단하지 않았다. (4) 참조에 strand가 없어 좌표 기준 매칭이며 GPU 동일좌표 양 strand 4쌍은 support 합산했다. (5) MOESM15에는 support가 없어 도구별 문턱 비교는 GPU 쪽에만 적용했다.

### 7.5 실행 조건

- 최종 성공 실행: `AUDIT_SLEEP=4 bash analysis/run_duty_thermal.sh analysis/recall_audit_run.log python3 -u analysis/seqc_recall_audit.py` (내부 `taskset -c 0,1`, OMP/OPENBLAS/MKL 스레드 2, 1.2 s on/3.0 s off 듀티사이클+단계별 4 s 쿨다운). RC=0, wall 222 s, **최대 Tctl 93.0 °C**(95 °C 중단선 이하). 듀티사이클 없는 직전 시도 2회는 Tctl 95.2/95.4 °C에서 가드가 중단(RC=143, 산출물 없음), 코드 오류 1회는 19 s 만에 실패(Tctl 93.6 °C). 로그 `seqc_recall_audit/recall_audit_run.log.thermal.tsv`.

---

## 8. 남은 해시 오기 수정 (2차) 및 커밋 (2026-12-23 07:39 지시)

- 대상(실행 폴더): `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_encode_ENCSR000AFM_20261222/`
- 실제 해시 재계산:
  - `bam/out.sorted.bam.bai` SHA-256 `5876be8e288de8b08bacc2d161da4996f2e2360c5b22c03dd550d59f67f109c2`
  - `datasets/accuracy_public_20261222/encode_hg19/ENCFF796MMH.bam` SHA-256 `903bf8daaae4263d946a9d911322199144312a4d78c52ccfd9f860a635052de1`
- 수정 내역:

| 파일 | 필드 | 수정 전 | 수정 후 | 파일 SHA 전 → 후 |
|---|---|---|---|---|
| `quantify/gene_counts_c3c_summary.json` | `inputs.bai_sha256` | `0a4afdba…2e56e` | `5876be8e…f109c2` | `97826813…32d906` → `5f3005f8ea0553ff86c94563ae60a40cd61740fdf2ac077ac4fea53ab4fb8a3d` |
| `star_extract/star_gene_counts_summary.json` | `inputs.bam_sha256` | `47febe4f…7ce12` | `903bf8da…52de1` | `a85d005d…4564b22` → `7063196c94bc0cf99c4f7bc304852d4ed66daddb0e155d2e75e30e2f10200e8a` |
| `star_extract/isoform_counts_star_summary.json` | `inputs.bam_sha256` | `47febe4f…7ce12`(63자, 형식 오류) | `903bf8da…52de1` | `9848f7ef…eb8bba` → `5b3b4d2d3c8fb4f4932c73ed772b8e2f5493d3bde9d1ed82f9c48d30830ba778` |

- `*_sha256_source` 필드도 실제 재계산 값과 이전 값(오기)을 남기도록 함께 수정했다. 전체 전후 값·파일 SHA는 `encode/hash_sha256_fix_20261223.txt`에 있고, 수정본 3개는 `encode/`에 사본으로 보관한다.
- **계산 영향 없음**: 3개 summary JSON의 `inputs.*_sha256` 메타데이터와 source 문구만 바뀌었다. count TSV, 비교 결과, 보고 수치 불변; 파이프라인 재실행 없음.
- 증거 갱신: `report.json`에 `hash_sha256_fix_2` 섹션 추가·`open_items` 갱신, `SHA256SUMS.txt` 재생성, `verify_evidence_integrity.py --reanchor` PASS.
- 커밋: 이번 SEQC recall 원인 분해 증거(`seqc_recall_audit/`, README §7, report.json, SHA256SUMS)와 위 해시 수정분을 함께 커밋한다. 무관 파일 `60-shared-services/rapipe/configs/gse301119_residual_only.json`은 건드리지 않았고 push는 하지 않았다.
- 열 규칙 업데이트: 이번 recall 감사에서 가드 중단 2회(95.2/95.4 °C)와 듀티사이클 최대 93.0 °C가 있었다. 앞으로 장시간 CPU 보조 작업은 처음부터 듀티사이클(1.2 s on/3.0 s off, 단계별 4 s 쿨다운)로 하고 90 °C를 넘으면 즉시 페이스를 낮춘다.

---

## 9. ENCODE gene count ≥50 상관 재확인 (2026-12-23 08:21 지시)

- 대상: ENCODE ENCSR000AFM rep1의 기존 GPU gene count와 STAR gene count. 새 정렬·정량 없음. GPU(ROCm torch, float64)에서 필터·log2·Pearson·순위·Spearman 계산.
- 입력 파일과 정의:
  - GPU `runs/rnaseq_full_gpu_encode_ENCSR000AFM_20261222/quantify/gene_counts_c3c.tsv` (SHA-256 `b8c0ec41e31ba08b21b437bc354fca2004f2b08cfe7d3f4ff597f6d083331274`)
  - STAR `runs/rnaseq_full_gpu_encode_ENCSR000AFM_20261222/star_extract/star_gene_counts.tsv` (SHA-256 `9edf2d527f771e93810ff82318c4f486953ef23f6ea05bc49b4bb7ce452c9203`)
  - gene_id 교집합 57,820; **양쪽 raw count**가 모두 ≥t인 유전자만 선택 (t=10, 50); log2 변환 `log2(count + 1)`; CPM 미사용; Spearman은 `log2(count+1)`의 1-based 평균순위 Pearson.

| 필터 | n | log2 Pearson | log2 Spearman | 이전 기록 대조 |
|---|---:|---:|---:|---|
| 전체 공유 gene | 57,820 | 0.952790781440 | 0.926110286161 | 기존 0.952790781438526 / 0.9261102861606846 (ΔPearson +1.55e-12, ΔSpearman 0) |
| 양쪽 ≥10 | 15,355 | 0.968395435617 | 0.969402048806 | 기존 0.9683954356169394 / 0.9694020488063458 (ΔPearson −1.34e-14, ΔSpearman +2.22e-16) |
| **양쪽 ≥50** | **11,280** | **0.973922342300** | **0.975522949916** | 이전 기록 파일 없음; 4자리 반올림 = **0.9739** |

- 이전 기록값과의 차이는 GPU float64 합산 순서에 따른 1e-12 수준이며 1e-9 허용오차 대조 통과.
- 실행: `bash analysis/run_gpu_duty_thermal.sh analysis/gene_corr_run.log python3 -u analysis/gene_corr_gpu.py ...` (실행 폴더 `runs/rnaseq_full_gpu_encode_gene_corr_20261223/`). RC=0, max Tctl 61.8 °C, wrapper wall 9 s, GPU wall 3.879 s, peak VRAM 5,836,288 B. 시작 전 44.9 °C(<65 °C), 듀티사이클 1.2 s on/3.0 s off, >90 °C 감속·≥95 °C 중단.
- 0.9739 출처: 이전 ENCODE 실행 폴더·대조 JSON/로그·`report.json`·`README.md`·프리프린트 v1·70-docs·twin 70-docs에는 `0.9739` 상관 기록이 없었다(ENCODE isoform TSV의 긴 소수 부분 문자열·무관 파일만 검출). 이전 프리프린트 v2 319행은 이 ≥50 값을 지시 제공·source 미확인으로 적었으나, 이번 GPU 재계산으로 기록이 생겨 v2 본문·표·보충주석(현재 321행)과 K41 source key에 반영했다. 재계산값 `0.973922`의 4자리 반올림이 0.9739와 일치한다.
- 증거: `encode_gene_corr/` (스크립트·실행기·결과 JSON/TSV·로그·열 로그·`SHA256SUMS.txt`).
