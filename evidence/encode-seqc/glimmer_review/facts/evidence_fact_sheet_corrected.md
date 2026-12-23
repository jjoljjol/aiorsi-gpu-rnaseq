# Evidence fact sheet (deterministic)

- generated_utc: 2026-12-22T23:49:28+00:00
- evidence_dir: `<REPO_ROOT>/40-evidence/RNA-SEQ-GPU-ENCODE-SEQC-20261223`
- rule: all values below are copied verbatim from evidence files. No calculation.

## Source files (SHA-256)

| file | size_bytes | sha256 |
|---|---:|---|
| `README.md` | 33885 | `08fead9afba8110d32c277ba6716764ed7b9987f315dd9ac9a2796169e4b75d0` |
| `report.json` | 107271 | `5f7fb2349f9b5a0497a9247a1f14da7200cd7824eb9f08870690505e768201b1` |
| `encode/accuracy_encode_results.json` | 33915 | `e3e985f9542e362b163b0b5680fdbfbdb080d681dc6dc3c45179e18a0bb782b6` |
| `encode/isoform_counts_c4d_summary.json` | 9312 | `34151ce8d55f643871bf2a483c6e7e161849c587a03dc797b17c20bced193bed` |
| `encode/isoform_counts_star_summary.json` | 9309 | `5b3b4d2d3c8fb4f4932c73ed772b8e2f5493d3bde9d1ed82f9c48d30830ba778` |
| `encode/gene_counts_c3c_summary.json` | 11108 | `5f3005f8ea0553ff86c94563ae60a40cd61740fdf2ac077ac4fea53ab4fb8a3d` |
| `encode/star_gene_counts_summary.json` | 10844 | `7063196c94bc0cf99c4f7bc304852d4ed66daddb0e155d2e75e30e2f10200e8a` |
| `encode/sam_validation.json` | 2140 | `c9c18d5bc1a9e944fdd93d9968eb0e34985cc7b6b9be15cfc9f06b3264ec0246` |
| `seqc_site_support/seqc_site_support_results.json` | 58476 | `bf3165453697dd7879cbb4ad19473966bff614d5719a283fc1544fe09bdcc2e7` |
| `seqc_recall_audit/recall_audit_results.json` | 22546 | `d93548f767f2491970285ba6dc863cae5dfe34b94ed407b4d32970148398750d` |
| `seqc_site_support/junction_classification_summary.json` | 10548 | `64aad616c5421fe4a9609ff4001844f29cd0bc24a1ad54b8e2cacf5c18aadfff` |
| `encode_gene_corr/gene_corr_results.json` | 2709 | `68610233b52628e15d06b6c570e293dd6f46ddb1699a10bf698a81c1fad52d50` |

## Evidence README.md (sections 1,2,7,8,9 verbatim)

<<<README_SECTIONS_BEGIN>>>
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
<<<README_SECTIONS_END>>>

## encode/accuracy_encode_results.json (selected exact values)

{
"
i
n
p
u
t
s
_
s
h
a
2
5
6
"
:
 
{
"
g
p
u
_
s
a
m
_
s
h
a
2
5
6
"
:
 
"
b
d
0
d
6
a
1
4
c
5
b
0
4
3
0
a
0
4
a
7
d
d
b
c
9
d
d
5
a
6
1
3
3
4
8
c
5
d
6
f
e
e
d
1
6
5
f
f
d
4
1
b
9
1
c
e
1
4
e
2
e
a
6
a
"
,
 
"
g
p
u
_
j
u
n
c
t
i
o
n
s
_
c
l
a
s
s
i
f
i
e
d
_
s
h
a
2
5
6
"
:
 
"
3
1
2
6
a
a
8
c
3
b
8
f
e
8
3
d
0
7
d
c
9
4
6
f
8
a
4
0
f
f
4
2
e
4
f
6
9
0
f
1
1
b
a
f
b
7
0
4
c
6
5
d
3
c
c
0
2
d
7
8
b
a
c
2
"
,
 
"
g
p
u
_
g
e
n
e
_
c
o
u
n
t
s
_
s
h
a
2
5
6
"
:
 
"
b
8
c
0
e
c
4
1
e
3
1
b
a
0
8
b
2
1
b
4
3
7
b
c
3
5
4
f
c
a
2
0
0
4
f
2
b
0
8
c
f
e
7
d
3
f
4
f
f
5
9
7
f
6
d
0
8
3
3
3
1
2
7
4
"
,
 
"
g
p
u
_
g
e
n
e
_
s
u
m
m
a
r
y
_
s
h
a
2
5
6
"
:
 
"
0
3
2
e
5
c
5
7
a
e
3
8
e
5
e
7
5
2
f
9
b
9
8
0
d
2
3
4
6
5
4
c
3
a
3
a
f
8
2
0
2
1
4
5
3
e
7
8
6
f
3
4
c
1
d
4
2
c
1
9
5
6
b
9
"
,
 
"
g
p
u
_
j
u
n
c
t
i
o
n
_
s
u
m
m
a
r
y
_
s
h
a
2
5
6
"
:
 
"
f
b
2
0
9
d
c
5
8
8
a
4
8
c
7
1
c
3
b
5
8
b
c
1
6
1
8
8
5
4
7
4
d
d
6
8
b
b
2
1
a
1
a
b
a
7
8
9
e
1
8
3
0
e
9
e
5
e
f
3
d
4
e
8
"
,
 
"
s
t
a
r
_
j
u
n
c
t
i
o
n
s
_
c
l
a
s
s
i
f
i
e
d
_
s
h
a
2
5
6
"
:
 
"
c
2
b
4
c
1
0
b
2
e
f
c
b
e
a
3
2
2
0
9
0
8
7
8
8
6
2
8
b
6
d
9
1
8
c
6
c
f
d
3
1
4
3
4
4
a
3
5
8
b
c
a
6
e
0
1
d
1
2
8
a
7
f
3
"
,
 
"
s
t
a
r
_
g
e
n
e
_
c
o
u
n
t
s
_
s
h
a
2
5
6
"
:
 
"
9
e
d
f
2
d
5
2
7
f
7
7
1
e
9
3
8
1
0
f
f
8
2
3
1
8
c
4
f
4
8
6
9
5
3
e
f
2
3
f
6
e
a
0
5
b
c
4
9
b
4
b
b
7
c
e
4
5
2
c
9
2
0
3
"
,
 
"
s
t
a
r
_
g
e
n
e
_
s
u
m
m
a
r
y
_
s
h
a
2
5
6
"
:
 
"
a
8
5
d
0
0
5
d
1
2
2
e
f
d
8
a
b
7
c
4
4
b
d
3
1
5
e
1
5
e
a
0
8
9
1
c
d
c
e
7
5
b
4
9
e
1
f
8
7
5
1
e
7
5
2
6
2
4
5
6
4
b
2
2
"
}
,
 
"
m
a
p
p
e
d
_
p
r
o
p
e
r
"
:
 
{
"
g
p
u
_
f
l
a
g
s
t
a
t
"
:
 
{
"
t
o
t
a
l
"
:
 
2
4
5
4
7
3
9
8
,
 
"
p
r
i
m
a
r
y
"
:
 
2
0
6
2
3
6
7
4
,
 
"
m
a
p
p
e
d
"
:
 
2
0
6
2
3
6
7
4
,
 
"
m
a
p
p
e
d
_
p
c
t
"
:
 
8
4
.
0
2
,
 
"
p
a
i
r
e
d
_
i
n
_
s
e
q
u
e
n
c
i
n
g
"
:
 
2
4
5
4
7
3
9
8
,
 
"
r
e
a
d
1
"
:
 
1
2
2
7
3
6
9
9
,
 
"
r
e
a
d
2
"
:
 
1
2
2
7
3
6
9
9
,
 
"
p
r
o
p
e
r
l
y
_
p
a
i
r
e
d
"
:
 
1
7
9
1
5
8
9
2
,
 
"
p
r
o
p
e
r
l
y
_
p
a
i
r
e
d
_
p
c
t
"
:
 
7
2
.
9
8
,
 
"
b
o
t
h
_
m
a
p
p
e
d
"
:
 
2
0
2
8
5
6
3
4
,
 
"
s
i
n
g
l
e
t
o
n
s
"
:
 
3
3
8
0
4
0
,
 
"
d
i
f
f
_
c
h
r
"
:
 
1
4
1
8
2
7
1
}
,
 
"
s
t
a
r
_
f
l
a
g
s
t
a
t
"
:
 
{
"
t
o
t
a
l
"
:
 
2
5
8
9
9
2
9
6
,
 
"
p
r
i
m
a
r
y
"
:
 
1
8
1
6
2
4
0
0
,
 
"
m
a
p
p
e
d
"
:
 
1
9
5
1
4
2
9
8
,
 
"
m
a
p
p
e
d
_
p
c
t
"
:
 
7
5
.
3
5
,
 
"
p
a
i
r
e
d
_
i
n
_
s
e
q
u
e
n
c
i
n
g
"
:
 
2
4
5
4
7
3
9
8
,
 
"
r
e
a
d
1
"
:
 
1
2
2
7
3
6
9
9
,
 
"
r
e
a
d
2
"
:
 
1
2
2
7
3
6
9
9
,
 
"
p
r
o
p
e
r
l
y
_
p
a
i
r
e
d
"
:
 
1
8
1
6
2
4
0
0
,
 
"
p
r
o
p
e
r
l
y
_
p
a
i
r
e
d
_
p
c
t
"
:
 
7
3
.
9
9
,
 
"
b
o
t
h
_
m
a
p
p
e
d
"
:
 
1
8
1
6
2
4
0
0
,
 
"
s
i
n
g
l
e
t
o
n
s
"
:
 
0
,
 
"
d
i
f
f
_
c
h
r
"
:
 
0
}
,
 
"
g
p
u
_
m
a
p
p
e
d
_
r
a
t
e
_
p
c
t
"
:
 
n
u
l
l
,
 
"
s
t
a
r
_
m
a
p
p
e
d
_
r
a
t
e
_
p
c
t
"
:
 
n
u
l
l
,
 
"
g
p
u
_
p
r
o
p
e
r
_
p
a
i
r
_
r
a
t
e
_
o
f
_
p
r
i
m
a
r
y
_
p
c
t
"
:
 
8
6
.
8
7
0
5
1
5
8
9
3
5
3
0
9
,
 
"
s
t
a
r
_
p
r
o
p
e
r
_
p
a
i
r
_
r
a
t
e
_
o
f
_
p
r
i
m
a
r
y
_
p
c
t
"
:
 
1
0
0
.
0
,
 
"
g
p
u
_
p
r
o
p
e
r
_
p
a
i
r
_
r
a
t
e
_
o
f
_
m
a
p
p
e
d
_
p
c
t
"
:
 
n
u
l
l
,
 
"
s
t
a
r
_
p
r
o
p
e
r
_
p
a
i
r
_
r
a
t
e
_
o
f
_
m
a
p
p
e
d
_
p
c
t
"
:
 
n
u
l
l
}
,
 
"
s
t
r
a
n
d
e
d
n
e
s
s
_
f
r
a
c
t
i
o
n
s
"
:
 
{
"
g
p
u
"
:
 
{
"
r
e
a
d
1
_
s
a
m
e
_
f
r
a
c
t
i
o
n
"
:
 
0
.
0
0
5
8
5
4
,
 
"
r
e
a
d
2
_
s
a
m
e
_
f
r
a
c
t
i
o
n
"
:
 
0
.
9
9
3
0
3
4
,
 
"
i
n
f
e
r
r
e
d
"
:
 
"
r
e
v
e
r
s
e
"
}
,
 
"
s
t
a
r
_
b
a
m
_
v
i
a
_
c
3
c
"
:
 
{
"
r
e
a
d
1
_
s
a
m
e
_
f
r
a
c
t
i
o
n
"
:
 
0
.
0
0
5
6
3
7
,
 
"
r
e
a
d
2
_
s
a
m
e
_
f
r
a
c
t
i
o
n
"
:
 
0
.
9
9
4
1
2
7
,
 
"
i
n
f
e
r
r
e
d
"
:
 
"
r
e
v
e
r
s
e
"
}
}
,
 
"
j
u
n
c
t
i
o
n
_
c
l
a
s
s
_
c
o
u
n
t
s
_
a
l
l
"
:
 
{
"
g
p
u
"
:
 
{
"
c
o
u
n
t
s
"
:
 
{
"
a
n
n
o
t
a
t
e
d
"
:
 
1
0
1
9
8
7
,
 
"
k
n
o
w
n
_
b
u
t
_
u
n
a
n
n
o
t
a
t
e
d
"
:
 
5
8
0
9
,
 
"
u
n
a
n
n
o
t
a
t
e
d
"
:
 
1
0
9
1
7
}
,
 
"
f
r
a
c
t
i
o
n
s
"
:
 
{
"
a
n
n
o
t
a
t
e
d
"
:
 
0
.
8
5
9
1
0
5
5
7
3
9
4
7
2
5
1
,
 
"
k
n
o
w
n
_
b
u
t
_
u
n
a
n
n
o
t
a
t
e
d
"
:
 
0
.
0
4
8
9
3
3
1
4
1
2
7
3
4
9
1
5
3
,
 
"
u
n
a
n
n
o
t
a
t
e
d
"
:
 
0
.
0
9
1
9
6
1
2
8
4
7
7
9
2
5
7
5
4
}
,
 
"
s
u
p
p
o
r
t
_
s
u
m
"
:
 
{
"
a
n
n
o
t
a
t
e
d
"
:
 
4
6
3
9
9
0
4
,
 
"
k
n
o
w
n
_
b
u
t
_
u
n
a
n
n
o
t
a
t
e
d
"
:
 
3
3
7
0
0
,
 
"
u
n
a
n
n
o
t
a
t
e
d
"
:
 
1
3
6
7
8
3
}
,
 
"
s
u
p
p
o
r
t
_
f
r
a
c
t
i
o
n
s
"
:
 
{
"
a
n
n
o
t
a
t
e
d
"
:
 
0
.
9
6
4
5
5
9
4
0
0
3
1
4
3
6
1
4
,
 
"
k
n
o
w
n
_
b
u
t
_
u
n
a
n
n
o
t
a
t
e
d
"
:
 
0
.
0
0
7
0
0
5
6
7
3
3
4
8
1
1
1
0
7
7
,
 
"
u
n
a
n
n
o
t
a
t
e
d
"
:
 
0
.
0
2
8
4
3
4
9
2
6
3
3
7
5
2
7
5
2
3
}
}
,
 
"
s
t
a
r
"
:
 
{
"
c
o
u
n
t
s
"
:
 
{
"
a
n
n
o
t
a
t
e
d
"
:
 
1
0
6
2
0
3
,
 
"
k
n
o
w
n
_
b
u
t
_
u
n
a
n
n
o
t
a
t
e
d
"
:
 
4
9
7
8
,
 
"
u
n
a
n
n
o
t
a
t
e
d
"
:
 
1
2
9
2
}
,
 
"
f
r
a
c
t
i
o
n
s
"
:
 
{
"
a
n
n
o
t
a
t
e
d
"
:
 
0
.
9
4
4
2
5
3
2
8
7
4
5
5
6
5
6
1
,
 
"
k
n
o
w
n
_
b
u
t
_
u
n
a
n
n
o
t
a
t
e
d
"
:
 
0
.
0
4
4
2
5
9
5
1
1
1
7
1
5
7
0
0
6
5
,
 
"
u
n
a
n
n
o
t
a
t
e
d
"
:
 
0
.
0
1
1
4
8
7
2
0
1
3
7
2
7
7
3
9
1
}
,
 
"
s
u
p
p
o
r
t
_
s
u
m
"
:
 
{
"
a
n
n
o
t
a
t
e
d
"
:
 
5
1
7
2
4
0
9
,
 
"
k
n
o
w
n
_
b
u
t
_
u
n
a
n
n
o
t
a
t
e
d
"
:
 
2
8
9
8
9
,
 
"
u
n
a
n
n
o
t
a
t
e
d
"
:
 
9
3
0
3
}
,
 
"
s
u
p
p
o
r
t
_
f
r
a
c
t
i
o
n
s
"
:
 
{
"
a
n
n
o
t
a
t
e
d
"
:
 
0
.
9
9
2
6
5
1
2
7
6
6
7
0
8
3
5
6
,
 
"
k
n
o
w
n
_
b
u
t
_
u
n
a
n
n
o
t
a
t
e
d
"
:
 
0
.
0
0
5
5
6
3
3
5
8
9
4
1
5
3
2
0
5
1
,
 
"
u
n
a
n
n
o
t
a
t
e
d
"
:
 
0
.
0
0
1
7
8
5
3
6
4
3
8
7
6
3
2
2
9
7
4
}
}
}
,
 
"
j
u
n
c
t
i
o
n
_
t
h
r
e
s
h
o
l
d
s
"
:
 
{
"
s
u
p
p
o
r
t
_
g
e
1
"
:
 
{
"
s
u
p
p
o
r
t
_
t
h
r
e
s
h
o
l
d
"
:
 
1
,
 
"
g
p
u
_
n
"
:
 
1
1
8
7
1
3
,
 
"
s
t
a
r
_
n
"
:
 
1
1
2
4
7
3
,
 
"
t
p
"
:
 
1
0
1
7
1
7
,
 
"
p
r
e
c
i
s
i
o
n
"
:
 
0
.
8
5
6
8
3
1
1
8
1
0
8
3
7
9
0
3
,
 
"
r
e
c
a
l
l
"
:
 
0
.
9
0
4
3
6
8
1
5
9
4
6
9
3
8
3
8
,
 
"
f
1
"
:
 
0
.
8
7
9
9
5
8
1
2
8
9
5
2
4
4
5
3
}
,
 
"
s
u
p
p
o
r
t
_
g
e
3
"
:
 
{
"
s
u
p
p
o
r
t
_
t
h
r
e
s
h
o
l
d
"
:
 
3
,
 
"
g
p
u
_
n
"
:
 
8
6
0
0
6
,
 
"
s
t
a
r
_
n
"
:
 
8
7
8
4
8
,
 
"
t
p
"
:
 
7
9
1
7
5
,
 
"
p
r
e
c
i
s
i
o
n
"
:
 
0
.
9
2
0
5
7
5
3
0
8
6
9
9
3
9
3
1
,
 
"
r
e
c
a
l
l
"
:
 
0
.
9
0
1
2
7
2
6
5
2
7
6
3
8
6
4
8
,
 
"
f
1
"
:
 
0
.
9
1
0
8
2
1
7
2
3
9
7
5
2
8
9
5
}
,
 
"
s
u
p
p
o
r
t
_
g
e
5
"
:
 
{
"
s
u
p
p
o
r
t
_
t
h
r
e
s
h
o
l
d
"
:
 
5
,
 
"
g
p
u
_
n
"
:
 
7
1
7
2
7
,
 
"
s
t
a
r
_
n
"
:
 
7
4
2
5
4
,
 
"
t
p
"
:
 
6
6
5
4
8
,
 
"
p
r
e
c
i
s
i
o
n
"
:
 
0
.
9
2
7
7
9
5
6
6
9
6
9
2
0
2
6
8
,
 
"
r
e
c
a
l
l
"
:
 
0
.
8
9
6
2
2
1
0
7
8
9
9
9
1
1
1
2
,
 
"
f
1
"
:
 
0
.
9
1
1
7
3
5
0
8
8
8
1
2
9
2
7
8
}
,
 
"
s
u
p
p
o
r
t
_
g
e
1
0
"
:
 
{
"
s
u
p
p
o
r
t
_
t
h
r
e
s
h
o
l
d
"
:
 
1
0
,
 
"
g
p
u
_
n
"
:
 
5
1
0
1
6
,
 
"
s
t
a
r
_
n
"
:
 
5
3
5
2
0
,
 
"
t
p
"
:
 
4
7
5
2
3
,
 
"
p
r
e
c
i
s
i
o
n
"
:
 
0
.
9
3
1
5
3
1
2
8
4
3
0
2
9
6
3
7
,
 
"
r
e
c
a
l
l
"
:
 
0
.
8
8
7
9
4
8
4
3
0
4
9
3
2
7
3
5
,
 
"
f
1
"
:
 
0
.
9
0
9
2
1
7
8
7
7
0
9
4
9
7
2
}
,
 
"
s
u
p
p
o
r
t
_
g
e
2
0
"
:
 
{
"
s
u
p
p
o
r
t
_
t
h
r
e
s
h
o
l
d
"
:
 
2
0
,
 
"
g
p
u
_
n
"
:
 
3
0
2
4
7
,
 
"
s
t
a
r
_
n
"
:
 
3
2
3
7
7
,
 
"
t
p
"
:
 
2
8
1
9
7
,
 
"
p
r
e
c
i
s
i
o
n
"
:
 
0
.
9
3
2
2
2
4
6
8
3
4
3
9
6
8
,
 
"
r
e
c
a
l
l
"
:
 
0
.
8
7
0
8
9
6
0
0
6
4
2
4
3
1
3
5
,
 
"
f
1
"
:
 
0
.
9
0
0
5
1
7
3
7
3
5
3
0
9
1
4
7
}
}
,
 
"
j
u
n
c
t
i
o
n
_
s
u
p
p
o
r
t
_
w
e
i
g
h
t
e
d
_
g
e
1
_
g
e
5
"
:
 
{
"
s
u
p
p
o
r
t
_
g
e
1
"
:
 
{
"
g
p
u
_
s
u
p
p
o
r
t
_
t
o
t
a
l
"
:
 
4
8
1
0
3
8
7
,
 
"
s
t
a
r
_
s
u
p
p
o
r
t
_
t
o
t
a
l
"
:
 
5
2
1
0
7
0
1
,
 
"
t
p
_
g
p
u
_
s
u
p
p
o
r
t
"
:
 
4
6
3
9
9
7
8
,
 
"
t
p
_
s
t
a
r
_
s
u
p
p
o
r
t
"
:
 
5
1
0
6
0
4
1
,
 
"
g
p
u
_
s
u
p
p
o
r
t
_
p
r
e
c
i
s
i
o
n
"
:
 
0
.
9
6
4
5
7
4
7
8
3
6
9
2
0
3
9
7
,
 
"
s
t
a
r
_
s
u
p
p
o
r
t
_
r
e
c
a
l
l
"
:
 
0
.
9
7
9
9
1
4
4
1
0
7
4
8
1
8
9
2
}
,
 
"
s
u
p
p
o
r
t
_
g
e
5
"
:
 
{
"
g
p
u
_
s
u
p
p
o
r
t
_
t
o
t
a
l
"
:
 
4
7
1
7
6
2
4
,
 
"
s
t
a
r
_
s
u
p
p
o
r
t
_
t
o
t
a
l
"
:
 
5
1
2
9
5
1
9
,
 
"
t
p
_
g
p
u
_
s
u
p
p
o
r
t
"
:
 
4
5
5
3
3
8
7
,
 
"
t
p
_
s
t
a
r
_
s
u
p
p
o
r
t
"
:
 
4
9
3
6
2
6
0
,
 
"
g
p
u
_
s
u
p
p
o
r
t
_
p
r
e
c
i
s
i
o
n
"
:
 
0
.
9
6
5
1
8
6
5
0
0
6
6
2
1
9
7
8
,
 
"
s
t
a
r
_
s
u
p
p
o
r
t
_
r
e
c
a
l
l
"
:
 
0
.
9
6
2
3
2
4
1
4
7
7
4
1
7
2
7
8
}
}
,
 
"
g
e
n
e
_
q
u
a
n
t
"
:
 
{
"
g
p
u
_
t
o
t
a
l
_
a
s
s
i
g
n
e
d
_
r
e
a
d
s
"
:
 
1
1
9
1
3
3
0
9
,
 
"
s
t
a
r
_
t
o
t
a
l
_
a
s
s
i
g
n
e
d
_
r
e
a
d
s
"
:
 
1
1
9
0
9
9
7
0
,
 
"
t
o
t
a
l
_
r
a
t
i
o
_
g
p
u
_
o
v
e
r
_
s
t
a
r
"
:
 
1
.
0
0
0
2
8
0
3
5
3
3
5
1
0
1
6
,
 
"
g
p
u
_
d
e
t
e
c
t
e
d
_
g
e
n
e
s
_
g
t
0
"
:
 
2
2
6
9
5
,
 
"
s
t
a
r
_
d
e
t
e
c
t
e
d
_
g
e
n
e
s
_
g
t
0
"
:
 
1
9
7
8
4
,
 
"
s
h
a
r
e
d
_
g
e
n
e
_
i
d
s
"
:
 
5
7
8
2
0
,
 
"
l
o
g
2
_
r
a
w
_
a
l
l
"
:
 
{
"
n
"
:
 
5
7
8
2
0
,
 
"
p
e
a
r
s
o
n
_
l
o
g
2
"
:
 
0
.
9
5
2
7
9
0
7
8
1
4
3
8
5
2
6
,
 
"
s
p
e
a
r
m
a
n
"
:
 
0
.
9
2
6
1
1
0
2
8
6
1
6
0
6
8
4
6
}
,
 
"
l
o
g
2
_
r
a
w
_
b
o
t
h
_
g
e
1
"
:
 
{
"
n
"
:
 
1
9
5
8
6
,
 
"
p
e
a
r
s
o
n
_
l
o
g
2
"
:
 
0
.
9
5
6
8
6
3
5
8
2
6
7
6
0
1
0
6
,
 
"
s
p
e
a
r
m
a
n
"
:
 
0
.
9
5
9
4
6
6
8
6
9
9
4
5
0
8
1
7
}
,
 
"
n
_
b
o
t
h
_
g
e
1
"
:
 
1
9
5
8
6
,
 
"
l
o
g
2
_
r
a
w
_
b
o
t
h
_
g
e
1
0
"
:
 
{
"
n
"
:
 
1
5
3
5
5
,
 
"
p
e
a
r
s
o
n
_
l
o
g
2
"
:
 
0
.
9
6
8
3
9
5
4
3
5
6
1
6
9
3
9
4
,
 
"
s
p
e
a
r
m
a
n
"
:
 
0
.
9
6
9
4
0
2
0
4
8
8
0
6
3
4
5
8
}
,
 
"
n
_
b
o
t
h
_
g
e
1
0
"
:
 
1
5
3
5
5
,
 
"
l
o
g
2
_
c
p
m
_
a
l
l
"
:
 
{
"
n
"
:
 
5
7
8
2
0
,
 
"
p
e
a
r
s
o
n
_
l
o
g
2
"
:
 
0
.
9
6
3
5
3
8
6
6
2
1
2
3
6
0
4
1
,
 
"
s
p
e
a
r
m
a
n
"
:
 
0
.
9
2
6
1
1
0
2
8
6
1
6
0
6
8
4
6
}
,
 
"
l
o
g
2
_
c
p
m
_
b
o
t
h
_
g
e
1
0
"
:
 
{
"
n
"
:
 
1
5
3
5
5
,
 
"
p
e
a
r
s
o
n
_
l
o
g
2
"
:
 
0
.
9
6
9
5
3
9
7
3
7
3
7
1
5
2
9
2
,
 
"
s
p
e
a
r
m
a
n
"
:
 
0
.
9
6
9
4
0
2
0
4
8
8
0
6
3
4
5
8
}
,
 
"
l
o
g
2
f
c
_
r
a
w
_
b
o
t
h
_
g
e
1
0
"
:
 
{
"
m
e
a
n
"
:
 
0
.
0
2
2
0
2
5
1
9
6
3
6
9
8
2
0
3
2
7
,
 
"
m
e
d
i
a
n
"
:
 
0
.
0
,
 
"
s
d
"
:
 
0
.
5
2
7
2
6
7
4
0
8
6
0
6
4
9
3
2
,
 
"
m
a
d
"
:
 
0
.
0
1
8
0
3
3
9
2
2
8
3
0
2
6
2
8
4
,
 
"
f
r
a
c
_
a
b
s
_
g
t
_
0
.
5
"
:
 
0
.
0
6
9
6
8
4
1
4
1
9
7
3
2
9
8
6
,
 
"
f
r
a
c
_
a
b
s
_
g
t
_
1
"
:
 
0
.
0
3
4
6
4
6
6
9
4
8
8
7
6
5
8
7
4
4
,
 
"
f
r
a
c
_
a
b
s
_
g
t
_
2
"
:
 
0
.
0
1
5
2
3
9
3
3
5
7
2
1
2
6
3
4
3
2
,
 
"
p
0
5
"
:
 
-
0
.
3
6
1
2
5
8
4
1
3
7
7
3
4
2
0
6
,
 
"
p
9
5
"
:
 
0
.
2
7
5
6
3
4
4
4
2
6
1
3
4
2
7
8
4
}
,
 
"
l
o
g
2
f
c
_
c
p
m
_
b
o
t
h
_
g
e
1
0
"
:
 
{
"
m
e
a
n
"
:
 
0
.
0
1
6
6
6
6
6
6
8
5
3
0
6
0
7
9
1
8
,
 
"
m
e
d
i
a
n
"
:
 
-
0
.
0
0
0
2
9
4
7
0
6
5
2
1
6
2
1
2
2
4
1
,
 
"
s
d
"
:
 
0
.
4
6
7
7
2
6
9
1
7
6
7
2
4
3
8
2
4
,
 
"
m
a
d
"
:
 
0
.
0
1
7
0
3
5
6
1
1
3
9
7
3
3
0
2
3
,
 
"
f
r
a
c
_
a
b
s
_
g
t
_
0
.
5
"
:
 
0
.
0
6
0
8
9
2
2
1
7
5
1
8
7
2
3
5
4
,
 
"
f
r
a
c
_
a
b
s
_
g
t
_
1
"
:
 
0
.
0
2
9
3
7
1
5
4
0
2
1
4
9
1
3
7
1
,
 
"
f
r
a
c
_
a
b
s
_
g
t
_
2
"
:
 
0
.
0
1
2
4
3
8
9
4
4
9
6
9
0
6
5
4
5
2
,
 
"
p
0
5
"
:
 
-
0
.
3
2
0
6
2
3
1
0
6
5
5
0
7
8
,
 
"
p
9
5
"
:
 
0
.
2
3
3
2
9
9
2
4
5
6
6
7
9
7
7
4
4
}
,
 
"
l
o
g
2
f
c
_
c
p
m
_
b
o
t
h
_
g
e
5
0
"
:
 
{
"
m
e
a
n
"
:
 
-
0
.
0
1
3
0
3
2
3
4
7
1
1
2
9
3
1
7
3
3
,
 
"
m
e
d
i
a
n
"
:
 
-
0
.
0
0
0
3
5
8
0
4
9
4
8
2
3
9
0
4
8
7
8
4
,
 
"
s
d
"
:
 
0
.
3
5
2
5
8
3
3
2
0
8
5
4
9
6
5
4
7
,
 
"
m
a
d
"
:
 
0
.
0
1
8
3
9
7
0
8
7
8
3
3
0
4
3
2
8
,
 
"
f
r
a
c
_
a
b
s
_
g
t
_
0
.
5
"
:
 
0
.
0
4
6
6
3
1
2
0
5
6
7
3
7
5
8
8
6
,
 
"
f
r
a
c
_
a
b
s
_
g
t
_
1
"
:
 
0
.
0
1
9
2
3
7
5
8
8
6
5
2
4
8
2
2
7
,
 
"
f
r
a
c
_
a
b
s
_
g
t
_
2
"
:
 
0
.
0
0
6
7
3
7
5
8
8
6
5
2
4
8
2
2
7
,
 
"
p
0
5
"
:
 
-
0
.
3
1
2
1
5
1
0
4
8
0
7
5
0
1
0
5
4
,
 
"
p
9
5
"
:
 
0
.
1
4
2
1
2
4
8
6
5
1
6
3
0
2
0
2
8
}
}
,
 
"
i
s
o
f
o
r
m
_
q
u
a
n
t
"
:
 
{
"
s
h
a
r
e
d
_
t
r
a
n
s
c
r
i
p
t
s
"
:
 
1
9
6
5
2
0
,
 
"
g
p
u
_
t
r
a
n
s
c
r
i
p
t
s
"
:
 
1
9
6
5
2
0
,
 
"
s
t
a
r
_
t
r
a
n
s
c
r
i
p
t
s
"
:
 
1
9
6
5
2
0
,
 
"
g
p
u
_
d
e
t
e
c
t
e
d
_
g
t
0
"
:
 
6
5
2
4
9
,
 
"
s
t
a
r
_
d
e
t
e
c
t
e
d
_
g
t
0
"
:
 
6
1
5
5
0
,
 
"
g
p
u
_
t
o
t
a
l
_
f
l
o
a
t
"
:
 
1
1
9
1
3
3
0
8
.
9
9
8
2
7
,
 
"
s
t
a
r
_
t
o
t
a
l
_
f
l
o
a
t
"
:
 
1
1
9
0
9
9
6
9
.
9
8
7
4
6
1
9
9
9
,
 
"
t
o
t
a
l
_
r
a
t
i
o
_
g
p
u
_
o
v
e
r
_
s
t
a
r
"
:
 
1
.
0
0
0
2
8
0
3
5
4
2
5
8
7
8
6
1
,
 
"
l
o
g
2
_
a
l
l
"
:
 
{
"
n
"
:
 
1
9
6
5
2
0
,
 
"
p
e
a
r
s
o
n
_
l
o
g
2
"
:
 
0
.
9
4
5
1
8
3
0
4
4
8
6
5
9
3
3
2
,
 
"
s
p
e
a
r
m
a
n
"
:
 
0
.
9
0
9
4
2
9
0
4
7
4
6
1
7
2
4
6
}
,
 
"
l
o
g
2
_
b
o
t
h
_
g
e
1
"
:
 
{
"
n
"
:
 
4
7
8
5
7
,
 
"
p
e
a
r
s
o
n
_
l
o
g
2
"
:
 
0
.
9
5
0
9
0
0
7
9
7
0
2
6
2
1
3
9
,
 
"
s
p
e
a
r
m
a
n
"
:
 
0
.
9
4
3
2
2
7
9
7
6
3
9
5
8
7
2
4
}
,
 
"
n
_
b
o
t
h
_
g
e
1
"
:
 
4
7
8
5
7
,
 
"
l
o
g
2
_
b
o
t
h
_
g
e
1
0
"
:
 
{
"
n
"
:
 
2
8
6
5
7
,
 
"
p
e
a
r
s
o
n
_
l
o
g
2
"
:
 
0
.
9
5
8
7
0
6
5
6
9
6
4
5
4
1
8
9
,
 
"
s
p
e
a
r
m
a
n
"
:
 
0
.
9
5
3
3
4
4
3
3
0
4
5
7
5
2
5
8
}
,
 
"
n
_
b
o
t
h
_
g
e
1
0
"
:
 
2
8
6
5
7
,
 
"
l
o
g
2
f
c
_
b
o
t
h
_
g
e
1
0
"
:
 
{
"
m
e
d
i
a
n
"
:
 
0
.
0
,
 
"
m
e
a
n
"
:
 
0
.
0
1
3
7
6
3
8
6
3
1
6
9
6
2
3
7
0
9
,
 
"
s
d
"
:
 
0
.
5
6
5
0
2
3
4
4
8
4
0
3
4
1
8
4
,
 
"
f
r
a
c
_
a
b
s
_
g
t
_
1
"
:
 
0
.
0
5
1
7
5
0
0
0
8
7
2
3
8
7
2
0
0
4
}
}
}

## encode/isoform_counts_c4d_summary.json (selected exact values)

{"stage": "transcript_count_bam_gpu_c4", "qc": {"total_records": 24547398, "primary_records": 24547398, "primary_mapped": 20623674, "primary_unmapped": 3923724, "mapped_rate_of_primary": 0.840157, "secondary_records": 0, "supplementary_records": 0, "duplicate_records": 0, "qc_fail_records": 0, "paired_primary_mapped": 20623674, "read1_primary_mapped": 10386974, "read2_primary_mapped": 10236700, "properly_paired_primary_mapped": 17915892, "properly_paired_rate_of_primary_mapped": 0.868705, "eligible_primary_mapped_after_exclusions": 20623674}, "outputs": {"transcript_counts_tsv": "<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_encode_ENCSR000AFM_20261222/isoform/transcript_counts_c4d.tsv", "transcript_counts_sha256": "55dff3b355efcd16564a10e61aff6356c0a7aca248c9080e664a64c84980416d", "isoform_usage_tsv": "<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_encode_ENCSR000AFM_20261222/isoform/isoform_usage_c4d.tsv", "isoform_usage_sha256": "81bf6f916ecd35a8532f4738c0acc2e524e6ab6841302f43537855bff4dfd273", "note": "count_float is EM/fallback expected count; count is largest-remainder integer preserving exact C3c gene sums; fraction_in_gene uses assigned_gene_total"}, "inputs_sha": {"bam_size_bytes": 1823448736, "bam_sha256": "5e7a73f0cc8254c430cb41c723244ea19632f0d67d88eef9d803e1c713ab906c", "bam_sha256_source": "actual SHA-256 of bam/out.sorted.bam recomputed 2026-12-23 KST (corrects malformed prior value 47febe4fbabc1d94dc754012ac5758e3e30f8d096fe93b45335d72e4907ce12)", "plain_bam_size_bytes": 5864835033, "gene_model_sha256": "13aa32262f5e5640b519676e9e0d59cdc20c662bfb47e128d67d531634750dbb", "transcript_model_sha256": "3cde2f414b0ea26dd2f88ac64d53cf2678bfbbc0e64e076722157c45074ec415", "bam_parse_helper_sha256": "c603abe0af4cb521792c274df4cac76dec16393c4b3b517e46281bb21ae35f33"}}

## encode/isoform_counts_star_summary.json (selected exact values)

{"stage": "transcript_count_bam_gpu_c4", "qc": {"total_records": 25899296, "primary_records": 24547398, "primary_mapped": 18162400, "primary_unmapped": 6384998, "mapped_rate_of_primary": 0.739891, "secondary_records": 1351898, "supplementary_records": 0, "duplicate_records": 0, "qc_fail_records": 0, "paired_primary_mapped": 18162400, "read1_primary_mapped": 9081200, "read2_primary_mapped": 9081200, "properly_paired_primary_mapped": 18162400, "properly_paired_rate_of_primary_mapped": 1.0, "eligible_primary_mapped_after_exclusions": 18162400}, "outputs": {"transcript_counts_tsv": "<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_encode_ENCSR000AFM_20261222/star_extract/transcript_counts_star.tsv", "transcript_counts_sha256": "cc5cfc9b35849d0375f3d08873ce527c7ab838e90f8c0f62a7d046184d4c25e2", "isoform_usage_tsv": "<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_encode_ENCSR000AFM_20261222/star_extract/isoform_usage_star.tsv", "isoform_usage_sha256": "aa1a834f7ebd3b8c89b0ed229f542fad9ea5a573b3012f2069ed96e220cd7c3d", "note": "count_float is EM/fallback expected count; count is largest-remainder integer preserving exact C3c gene sums; fraction_in_gene uses assigned_gene_total"}, "inputs_sha": {"bam_size_bytes": 2258905466, "bam_sha256": "903bf8daaae4263d946a9d911322199144312a4d78c52ccfd9f860a635052de1", "bam_sha256_source": "actual SHA-256 of ENCFF796MMH.bam recomputed 2026-12-23 KST (corrects malformed prior value 47febe4fbabc1d94dc754012ac5758e3e30f8d096fe93b45335d72e4907ce12)", "plain_bam_size_bytes": 6686271926, "gene_model_sha256": "13aa32262f5e5640b519676e9e0d59cdc20c662bfb47e128d67d531634750dbb", "transcript_model_sha256": "3cde2f414b0ea26dd2f88ac64d53cf2678bfbbc0e64e076722157c45074ec415", "bam_parse_helper_sha256": "c603abe0af4cb521792c274df4cac76dec16393c4b3b517e46281bb21ae35f33"}}

## encode/gene_counts_c3c_summary.json (selected exact values)

{"stage": "gene_count_bam_gpu_c3c", "qc": {"alignment_flag_qc": {"total_records": 24547398, "primary_records": 24547398, "primary_mapped": 20623674, "primary_unmapped": 3923724, "mapped_rate_of_primary": 0.840157, "secondary_records": 0, "supplementary_records": 0, "duplicate_records": 0, "qc_fail_records": 0, "paired_primary_mapped": 20623674, "read1_primary_mapped": 10386974, "read2_primary_mapped": 10236700, "properly_paired_primary_mapped": 17915892, "properly_paired_rate_of_primary_mapped": 0.868705, "eligible_primary_mapped_after_exclusions": 20623674}, "assignment": {"count_unit": "read (each eligible primary mapped mate counted once; paired-end BAM)", "primary_mapped_reads": 20623674, "eligible_mapped_reads_after_exclusions": 20623674, "aligned_blocks": 26393382, "reads_with_gene_overlap": 12287667, "reads_assigned_unique_gene": 11913309, "reads_ambiguous_multi_gene_excluded": 374358, "reads_unassigned_no_exon_overlap": 8336007, "unknown_chrom_primary_mapped": 0, "detected_genes": 22695, "total_assigned_reads": 11913309, "gene_universe": 57820, "assigned_fraction_of_total_reads": 0.485319, "assigned_fraction_of_primary_mapped": 0.577652, "rule": "primary mapped reads; secondary/supplementary/duplicate/QC-fail excluded; merged gene exon intervals (GENCODE v19 gene_model.bin); read assigned only if it overlaps exactly one gene; multi-gene reads excluded as ambiguous; MAPQ not filtered; read-level count"}, "unassigned_reasons": {"total_reads": 24547398, "unmapped_reads": 3923724, "unmapped_fraction_of_total": 0.159843, "excluded_secondary_supplementary": 0, "excluded_duplicate_qcfail": 0, "assigned_unique_gene": 11913309, "ambiguous_multi_gene": 374358, "no_exon_overlap": 8336007, "unknown_chrom": 0, "check_sum_assigned_multi_no_overlap_equals_eligible": true}, "strandedness_check": {"method": "For uniquely assigned reads, compare read1 alignment strand (FLAG 0x10) with gene strand (+/-); unstranded expectation ~0.50 same/0.50 opposite; forward stranded ~1.00, reverse stranded ~0.00", "read1_assigned_with_gene_strand": 6002156, "read1_same_as_gene_strand": 35139, "read1_opposite_to_gene_strand": 5967017, "read1_same_fraction": 0.005854, "read2_assigned_with_gene_strand": 5911153, "read2_same_as_gene_strand": 5869973, "read2_same_fraction": 0.993034, "inferred": "stranded_or_other", "option_used": "unstranded (s=0 equivalent; both strands counted)"}, "gene_count_distribution": {"gene_universe": 57820, "detected_genes_count_gt0": 22695, "zero_count_genes": 35125, "bins": ["0", "1", "2-4", "5-9", "10-99", "100+"], "gene_counts_by_bin": [35125, 1416, 2439, 1689, 7508, 9643], "gene_fractions_by_bin": [0.607489, 0.02449, 0.042183, 0.029211, 0.129851, 0.166776], "mean_count_all_genes": 206.0413, "mean_count_detected_genes": 524.931, "median_count_detected_genes": 64.0, "max_gene_count": 781937, "total_count_sum": 11913309}, "mitochondrial": {"definition": "assigned reads to chrM genes or gene_name starting MT-", "gene_count_in_universe": 37, "genes_with_count_gt0": 30, "assigned_reads": 13702, "fraction_of_assigned_reads": 0.00115, "fraction_of_total_reads": 0.000558, "primary_mapped_records_on_chrM": 14397, "fraction_of_primary_mapped_on_chrM": 0.000698}, "ribosomal": {"definition": "assigned reads to genes with gene_name starting RPL or RPS", "gene_count_in_universe": 929, "genes_with_count_gt0": 370, "assigned_reads": 186806, "fraction_of_assigned_reads": 0.01568, "fraction_of_total_reads": 0.00761}}, "outputs": {"gene_counts_tsv": "<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_encode_ENCSR000AFM_20261222/quantify/gene_counts_c3c.tsv", "gene_counts_tsv_size_bytes": 1996878, "gene_counts_tsv_sha256": "b8c0ec41e31ba08b21b437bc354fca2004f2b08cfe7d3f4ff597f6d083331274", "gene_counts_tsv_sha256_method": "GPU gpugzip verify --algo sha256", "columns": ["gene_id", "gene_name", "count", "length"], "rows": 57820, "row_order": "gene_model.bin order (GENCODE v19 GTF order)", "count_bridge": "not produced in C3 (not requested)"}, "inputs_sha": {"bam_size_bytes": 1823448736, "bam_sha256": "5e7a73f0cc8254c430cb41c723244ea19632f0d67d88eef9d803e1c713ab906c", "bam_sha256_source": "actual SHA-256 of bam/out.sorted.bam recomputed 2026-12-23 KST (corrects prior manifest value 47febe4fbabc1d94dc754012acd5758e3e30f8d096fe93b45335d72e4907ce12)", "bai_size_bytes": 2893328, "bai_sha256": "5876be8e288de8b08bacc2d161da4996f2e2360c5b22c03dd550d59f67f109c2", "bai_sha256_source": "actual SHA-256 of bam/out.sorted.bam.bai recomputed 2026-12-23 KST (corrects prior manifest value 0a4afdbaa75fdc868b9110162d874ad18a4a9d3190724f2f569701f2b802e56e)", "plain_bam_size_bytes": 5864835033, "gencode_gtf_sha256": "946d6e09937fb3b4e9d4af65dff9557621e749794d93b47afd9d7a4a8354985d", "gencode_gtf_sha256_source": "reference/hg19/SHA256SUMS", "gene_model_sha256": "13aa32262f5e5640b519676e9e0d59cdc20c662bfb47e128d67d531634750dbb"}}

## encode/star_gene_counts_summary.json (selected exact values)

{"stage": "gene_count_bam_gpu_c3c", "qc": {"alignment_flag_qc": {"total_records": 25899296, "primary_records": 24547398, "primary_mapped": 18162400, "primary_unmapped": 6384998, "mapped_rate_of_primary": 0.739891, "secondary_records": 1351898, "supplementary_records": 0, "duplicate_records": 0, "qc_fail_records": 0, "paired_primary_mapped": 18162400, "read1_primary_mapped": 9081200, "read2_primary_mapped": 9081200, "properly_paired_primary_mapped": 18162400, "properly_paired_rate_of_primary_mapped": 1.0, "eligible_primary_mapped_after_exclusions": 18162400}, "assignment": {"count_unit": "read (each eligible primary mapped mate counted once; paired-end BAM)", "primary_mapped_reads": 18162400, "eligible_mapped_reads_after_exclusions": 18162400, "aligned_blocks": 23467355, "reads_with_gene_overlap": 12295655, "reads_assigned_unique_gene": 11909970, "reads_ambiguous_multi_gene_excluded": 385685, "reads_unassigned_no_exon_overlap": 5866745, "unknown_chrom_primary_mapped": 159192, "detected_genes": 19784, "total_assigned_reads": 11909970, "gene_universe": 57820, "assigned_fraction_of_total_reads": 0.459857, "assigned_fraction_of_primary_mapped": 0.655749, "rule": "primary mapped reads; secondary/supplementary/duplicate/QC-fail excluded; merged gene exon intervals (GENCODE v19 gene_model.bin); read assigned only if it overlaps exactly one gene; multi-gene reads excluded as ambiguous; MAPQ not filtered; read-level count"}, "unassigned_reasons": {"total_reads": 25899296, "unmapped_reads": 6384998, "unmapped_fraction_of_total": 0.246532, "excluded_secondary_supplementary": 1351898, "excluded_duplicate_qcfail": 0, "assigned_unique_gene": 11909970, "ambiguous_multi_gene": 385685, "no_exon_overlap": 5866745, "unknown_chrom": 159192, "check_sum_assigned_multi_no_overlap_equals_eligible": true}, "strandedness_check": {"method": "For uniquely assigned reads, compare read1 alignment strand (FLAG 0x10) with gene strand (+/-); unstranded expectation ~0.50 same/0.50 opposite; forward stranded ~1.00, reverse stranded ~0.00", "read1_assigned_with_gene_strand": 5959454, "read1_same_as_gene_strand": 33596, "read1_opposite_to_gene_strand": 5925858, "read1_same_fraction": 0.005637, "read2_assigned_with_gene_strand": 5950516, "read2_same_as_gene_strand": 5915569, "read2_same_fraction": 0.994127, "inferred": "stranded_or_other", "option_used": "unstranded (s=0 equivalent; both strands counted)"}, "gene_count_distribution": {"gene_universe": 57820, "detected_genes_count_gt0": 19784, "zero_count_genes": 38036, "bins": ["0", "1", "2-4", "5-9", "10-99", "100+"], "gene_counts_by_bin": [38036, 770, 2139, 1345, 6380, 9150], "gene_fractions_by_bin": [0.657835, 0.013317, 0.036994, 0.023262, 0.110342, 0.15825], "mean_count_all_genes": 205.9836, "mean_count_detected_genes": 602.0001, "median_count_detected_genes": 81.0, "max_gene_count": 982515, "total_count_sum": 11909970}, "mitochondrial": {"definition": "assigned reads to chrM genes or gene_name starting MT-", "gene_count_in_universe": 37, "genes_with_count_gt0": 29, "assigned_reads": 13605, "fraction_of_assigned_reads": 0.001142, "fraction_of_total_reads": 0.000525, "primary_mapped_records_on_chrM": 14150, "fraction_of_primary_mapped_on_chrM": 0.000779}, "ribosomal": {"definition": "assigned reads to genes with gene_name starting RPL or RPS", "gene_count_in_universe": 929, "genes_with_count_gt0": 230, "assigned_reads": 235473, "fraction_of_assigned_reads": 0.019771, "fraction_of_total_reads": 0.009092}}, "outputs": {"gene_counts_tsv": "<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_encode_ENCSR000AFM_20261222/star_extract/star_gene_counts.tsv", "gene_counts_tsv_size_bytes": 1994747, "gene_counts_tsv_sha256": "9edf2d527f771e93810ff82318c4f486953ef23f6ea05bc49b4bb7ce452c9203", "gene_counts_tsv_sha256_method": "GPU gpugzip verify --algo sha256", "columns": ["gene_id", "gene_name", "count", "length"], "rows": 57820, "row_order": "gene_model.bin order (GENCODE v19 GTF order)", "count_bridge": "not produced in C3 (not requested)"}, "inputs_sha": {"bam_size_bytes": 2258905466, "bam_sha256": "903bf8daaae4263d946a9d911322199144312a4d78c52ccfd9f860a635052de1", "bam_sha256_source": "actual SHA-256 of ENCFF796MMH.bam recomputed 2026-12-23 KST (corrects prior manifest value 47febe4fbabc1d94dc754012acd5758e3e30f8d096fe93b45335d72e4907ce12)", "bai_size_bytes": null, "bai_sha256": null, "bai_sha256_source": "bam4_manifest.json / bam4_sha256sums.txt", "plain_bam_size_bytes": 6686271926, "gencode_gtf_sha256": "946d6e09937fb3b4e9d4af65dff9557621e749794d93b47afd9d7a4a8354985d", "gencode_gtf_sha256_source": "reference/hg19/SHA256SUMS", "gene_model_sha256": "13aa32262f5e5640b519676e9e0d59cdc20c662bfb47e128d67d531634750dbb"}}

## seqc_site_support_results.json (selected exact values)

{"MAY_A_t1": {"gpu_calls": 156982, "matched_calls": 144360, "ref_recovered": 144360, "ref_total": 566100, "precision_proxy": 0.9195958772343326, "recall": 0.2550079491255962, "f1": 0.399290813490033}, "MAY_A_t5": {"gpu_calls": 78273, "matched_calls": 76696, "ref_recovered": 76696, "ref_total": 566100, "precision_proxy": 0.9798525672965135, "recall": 0.13548136371665784, "f1": 0.2380484595102526}, "site_detection_count_sampleA": [{"n_sites_with_sampleA_junction": 0, "n_seqc_junctions": 0, "n_gpu_detected_any_support": 0, "gpu_recovery_fraction": null, "gpu_recovered_support_ge1": 0, "gpu_recovery_fraction_ge1": null, "gpu_recovered_support_ge3": 0, "gpu_recovery_fraction_ge3": null, "gpu_recovered_support_ge5": 0, "gpu_recovery_fraction_ge5": null, "gpu_recovered_support_ge10": 0, "gpu_recovery_fraction_ge10": null, "gpu_recovered_support_ge20": 0, "gpu_recovery_fraction_ge20": null}, {"n_sites_with_sampleA_junction": 1, "n_seqc_junctions": 475155, "n_gpu_detected_any_support": 1023, "gpu_recovery_fraction": 0.002152981658616662, "gpu_recovered_support_ge1": 1023, "gpu_recovery_fraction_ge1": 0.002152981658616662, "gpu_recovered_support_ge3": 185, "gpu_recovery_fraction_ge3": 0.0003893466342561901, "gpu_recovered_support_ge5": 113, "gpu_recovery_fraction_ge5": 0.00023781713335648368, "gpu_recovered_support_ge10": 58, "gpu_recovery_fraction_ge10": 0.00012206543128031905, "gpu_recovered_support_ge20": 15, "gpu_recovery_fraction_ge20": 3.156864602077217e-05}, {"n_sites_with_sampleA_junction": 2, "n_seqc_junctions": 149139, "n_gpu_detected_any_support": 809, "gpu_recovery_fraction": 0.005424469789927517, "gpu_recovered_support_ge1": 809, "gpu_recovery_fraction_ge1": 0.005424469789927517, "gpu_recovered_support_ge3": 155, "gpu_recovery_fraction_ge3": 0.0010392989090714031, "gpu_recovered_support_ge5": 104, "gpu_recovery_fraction_ge5": 0.0006973360422156511, "gpu_recovered_support_ge10": 40, "gpu_recovery_fraction_ge10": 0.00026820617008294274, "gpu_recovered_support_ge20": 14, "gpu_recovery_fraction_ge20": 9.387215952902997e-05}, {"n_sites_with_sampleA_junction": 3, "n_seqc_junctions": 86380, "n_gpu_detected_any_support": 783, "gpu_recovery_fraction": 0.009064598286640427, "gpu_recovered_support_ge1": 783, "gpu_recovery_fraction_ge1": 0.009064598286640427, "gpu_recovered_support_ge3": 129, "gpu_recovery_fraction_ge3": 0.0014934012502894189, "gpu_recovered_support_ge5": 70, "gpu_recovery_fraction_ge5": 0.0008103727714748784, "gpu_recovered_support_ge10": 37, "gpu_recovery_fraction_ge10": 0.0004283398934938643, "gpu_recovered_support_ge20": 15, "gpu_recovery_fraction_ge20": 0.00017365130817318823}, {"n_sites_with_sampleA_junction": 4, "n_seqc_junctions": 64490, "n_gpu_detected_any_support": 874, "gpu_recovery_fraction": 0.013552488757946969, "gpu_recovered_support_ge1": 874, "gpu_recovery_fraction_ge1": 0.013552488757946969, "gpu_recovered_support_ge3": 140, "gpu_recovery_fraction_ge3": 0.0021708792060784617, "gpu_recovered_support_ge5": 95, "gpu_recovery_fraction_ge5": 0.0014730966041246706, "gpu_recovered_support_ge10": 57, "gpu_recovery_fraction_ge10": 0.0008838579624748023, "gpu_recovered_support_ge20": 29, "gpu_recovery_fraction_ge20": 0.0004496821212591099}, {"n_sites_with_sampleA_junction": 5, "n_seqc_junctions": 61235, "n_gpu_detected_any_support": 1398, "gpu_recovery_fraction": 0.02283008083612313, "gpu_recovered_support_ge1": 1398, "gpu_recovery_fraction_ge1": 0.02283008083612313, "gpu_recovered_support_ge3": 177, "gpu_recovery_fraction_ge3": 0.0028905037968482076, "gpu_recovered_support_ge5": 115, "gpu_recovery_fraction_ge5": 0.0018780109414550503, "gpu_recovered_support_ge10": 63, "gpu_recovery_fraction_ge10": 0.0010288233853188535, "gpu_recovered_support_ge20": 25, "gpu_recovery_fraction_ge20": 0.0004082632481424022}, {"n_sites_with_sampleA_junction": 6, "n_seqc_junctions": 298639, "n_gpu_detected_any_support": 140596, "gpu_recovery_fraction": 0.4707891467624791, "gpu_recovered_support_ge1": 140596, "gpu_recovery_fraction_ge1": 0.4707891467624791, "gpu_recovered_support_ge3": 97975, "gpu_recovery_fraction_ge3": 0.3280716852119114, "gpu_recovered_support_ge5": 76406, "gpu_recovery_fraction_ge5": 0.25584736086043686, "gpu_recovered_support_ge10": 46840, "gpu_recovery_fraction_ge10": 0.15684488630085153, "gpu_recovered_support_ge20": 22676, "gpu_recovery_fraction_ge20": 0.07593114094274359}], "gpu_class_vs_site_support": [{"gpu_class": "annotated", "n_gpu_junctions": 141830, "n_in_MAY_A": 138041, "fraction_in_MAY_A": 0.9732849185644786, "mean_sites_detected_sampleA": 5.827603468941691, "n_detected_in_ge2_sites_sampleA": 138430, "fraction_ge2_sites_sampleA": 0.9760276387224142}, {"gpu_class": "known_but_unannotated", "n_gpu_junctions": 8659, "n_in_MAY_A": 5077, "fraction_in_MAY_A": 0.5863263656311353, "mean_sites_detected_sampleA": 3.0552026792932208, "n_detected_in_ge2_sites_sampleA": 4894, "fraction_ge2_sites_sampleA": 0.5651922854833121}, {"gpu_class": "unannotated", "n_gpu_junctions": 6493, "n_in_MAY_A": 1242, "fraction_in_MAY_A": 0.1912829200677653, "mean_sites_detected_sampleA": 0.9345448945017711, "n_detected_in_ge2_sites_sampleA": 1136, "fraction_ge2_sites_sampleA": 0.17495764669644231}]}

## seqc_recall_audit_results.json (selected exact values)

{"depth_ratio": {"f_gpu_over_mayA_junction_support": 0.00804928439685466, "gpu_total_support": 1954431, "mayA_total_support": 242808044, "effective_support_min_for_t1": 125}, "decomposition_unmatched_MAY_A": {"smin_50": {"M1_non_genomic_ERCC": {"n": 299, "fraction_of_unmatched": 0.0007089676103760611, "fraction_of_reference": 0.000528175234057587}, "M2_non_canonical_motif": {"n": 0, "fraction_of_unmatched": 0.0, "fraction_of_reference": 0.0}, "S_low_support_below_depth_match": {"n": 397760, "fraction_of_unmatched": 0.9431403234220136, "fraction_of_reference": 0.7026320438085144}, "M3_boundary_shift_1to2bp": {"n": 42, "fraction_of_unmatched": 9.958742353108551e-05, "fraction_of_reference": 7.419183889772125e-05}, "R_high_support_no_shift": {"n": 23639, "fraction_of_unmatched": 0.05605112154407929, "fraction_of_reference": 0.04175763999293411}, "_matched_by_GPU_any": {"n": 144360, "fraction_of_reference": 0.2550079491255962}, "_unmatched_total": {"n": 421740, "fraction_of_reference": 0.7449920508744038}, "_support_min_used": 50}, "smin_125": {"M1_non_genomic_ERCC": {"n": 299, "fraction_of_unmatched": 0.0007089676103760611, "fraction_of_reference": 0.000528175234057587}, "M2_non_canonical_motif": {"n": 0, "fraction_of_unmatched": 0.0, "fraction_of_reference": 0.0}, "S_low_support_below_depth_match": {"n": 412331, "fraction_of_unmatched": 0.9776900459999052, "fraction_of_reference": 0.7283713124889596}, "M3_boundary_shift_1to2bp": {"n": 20, "fraction_of_unmatched": 4.742258263385024e-05, "fraction_of_reference": 3.532944709415297e-05}, "R_high_support_no_shift": {"n": 9090, "fraction_of_unmatched": 0.021553563807084935, "fraction_of_reference": 0.016057233704292528}, "_matched_by_GPU_any": {"n": 144360, "fraction_of_reference": 0.2550079491255962}, "_unmatched_total": {"n": 421740, "fraction_of_reference": 0.7449920508744038}, "_support_min_used": 125}, "smin_250": {"M1_non_genomic_ERCC": {"n": 299, "fraction_of_unmatched": 0.0007089676103760611, "fraction_of_reference": 0.000528175234057587}, "M2_non_canonical_motif": {"n": 0, "fraction_of_unmatched": 0.0, "fraction_of_reference": 0.0}, "S_low_support_below_depth_match": {"n": 418238, "fraction_of_unmatched": 0.9916963057808128, "fraction_of_reference": 0.7388058646882176}, "M3_boundary_shift_1to2bp": {"n": 13, "fraction_of_unmatched": 3.082467871200266e-05, "fraction_of_reference": 2.2964140611199434e-05}, "R_high_support_no_shift": {"n": 3190, "fraction_of_unmatched": 0.007563901930099113, "fraction_of_reference": 0.0056350468115174}, "_matched_by_GPU_any": {"n": 144360, "fraction_of_reference": 0.2550079491255962}, "_unmatched_total": {"n": 421740, "fraction_of_reference": 0.7449920508744038}, "_support_min_used": 250}}, "high_support_missing_summary": {"n": 9090, "median_support_mayA": 203.0, "support_ge_1000": 146, "detected_other_tables_ge2_of_24": 9090, "top_chroms": [["chr1", 895], ["chr2", 625], ["chr12", 488], ["chr3", 487], ["chr17", 468], ["chr19", 468], ["chr11", 466], ["chr4", 448], ["chr7", 448], ["chr6", 439]], "samples_ge_12_of_24_tables": 9084, "detection_count_hist": {"0": 0, "1": 0, "2": 0, "3": 1, "4": 1, "5": 0, "6": 0, "7": 0, "8": 0, "9": 2, "10": 1, "11": 1, "12": 2, "13": 0, "14": 2, "15": 1, "16": 1, "17": 6, "18": 141, "19": 92, "20": 65, "21": 73, "22": 81, "23": 137, "24": 8483}, "depth_detectable_unmatched_n": 9110, "shift_within_10bp_any_n": 277, "shift_within_10bp_outside_2bp_n": 257, "wide_shift_top_offsets": [["ds=0,de=-3", 29], ["ds=0,de=-4", 27], ["ds=0,de=3", 26], ["ds=3,de=0", 21], ["ds=4,de=0", 15], ["ds=4,de=4", 15], ["ds=-4,de=0", 12], ["ds=-3,de=0", 12], ["ds=0,de=2", 7], ["ds=0,de=4", 7]]}, "excess_missing_vs_random_lane_model": {"low_support_expected_missing": 409330.8343155145, "low_support_observed_missing": 412331, "low_support_excess_missing": 3000.165684485517, "high_support_expected_missing": 6633.741216628382, "high_support_observed_missing": 9110, "high_support_excess_missing": 2476.258783371618, "total_excess_missing": 5476.424467857135, "total_excess_fraction_of_MAY_A": 0.009673952425114176, "note": "random-lane thinning model: each MAY_A junction read retained in lane L01 with prob f=gpu_total_support/mayA_total_support; expected detection 1-exp(-f*S)"}}

## report.json (selected exact values)

{"schema": "ai-drylab.rnaseq_gpu_encode_seqc_validation.v1", "date_kst": "2026-12-23", "rules": {"gpu_first": "GPU pipeline only; STAR/salmon/featureCounts not run; existing STAR BAM used read-only as reference", "external_tools_not_run": ["STAR", "salmon", "featureCounts", "R", "Rscript"], "plain_bam_deleted": true, "git_commit": "pending in this turn (07:09 KST instruction)"}, "seqc_path_audit": {"comparison_definition": {"precision_proxy": "fraction of GPU junctions at GPU support >= threshold that are present in the reference SEQC junction table", "recall": "fraction of reference SEQC junctions present in GPU junctions at support >= threshold", "note": "reference is a public Subread/Subjunc call table, not an experimental truth set; precision is a site-supported call fraction proxy"}, "limits": ["GPU input is one lane (L01, 4.49M pairs); Bioconductor site sample tables pool site data, so recall is a single-lane lower bound", "SEQC junction tables have no strand column; matching is by chrom/start/end only", "GPU junctions include alt/hap contigs absent from SEQC hg19 tables; rda tables include ERCC junctions not in GPU calls", "MOESM15 tool flag totals are counted only for rows whose contig is in the GPU contig list (3,565,421 rows parsed)"]}, "open_items": ["plain BAM deleted 2026-12-23 07:13 KST (12,551,106,959 bytes freed; see encode/plain_bam_cleanup.txt)", "scripts/rnaseq_full_gpu/ and run summary JSONs live outside the git worktree (<DATA_ROOT>/.../portfolio); git commit includes evidence copies and records", "SEQC recall is a single-lane (L01) lower bound; MAY site other lanes not available", "Recall audit high-support (S>=125) missing junctions: 9,090 unmatched (1.61% of MAY_A; excess vs random-lane model ~2,476); root cause (mapper anchor/repeats) not diagnosed", "Hash metadata fixes completed (bai_sha256, STAR bam_sha256 x2); no known stale hash values remain", "ENCODE gene >=50 correlation recomputed on GPU: n=11,280, log2 Pearson 0.973922342300 (rounded 0.9739), Spearman 0.975522949916; recorded in encode_gene_corr/ and cited in preprint v2 (updated 2026-12-23 08:31 KST). Earlier pre-recompute source message not recoverable; recomputation matches rounded 0.9739."], "bam_sha256_fix": {"actual_bam": "runs/rnaseq_full_gpu_encode_ENCSR000AFM_20261222/bam/out.sorted.bam", "actual_bam_sha256": "5e7a73f0cc8254c430cb41c723244ea19632f0d67d88eef9d803e1c713ab906c", "files": {"quantify/gene_counts_c3c_summary.json": {"old_bam_sha256": "47febe4fbabc1d94dc754012acd5758e3e30f8d096fe93b45335d72e4907ce12", "new_bam_sha256": "5e7a73f0cc8254c430cb41c723244ea19632f0d67d88eef9d803e1c713ab906c", "sha256_before": "032e5c57ae38e5e752f9b980d234654c3a3af82021453e786f34c1d42c1956b9", "sha256_after": "9782681349d62a0e5f9aa9d1af050a1b1e3f9f27aa95d2f379bee4b27d32d906"}, "isoform/isoform_counts_c4d_summary.json": {"old_bam_sha256": "47febe4fbabc1d94dc754012ac5758e3e30f8d096fe93b45335d72e4907ce12 (63 hex chars, malformed)", "new_bam_sha256": "5e7a73f0cc8254c430cb41c723244ea19632f0d67d88eef9d803e1c713ab906c", "sha256_before": "7687451c7511b140b0e17b09f49c070f995d9dd1e7470abb0a8cc5f6675e547b", "sha256_after": "34151ce8d55f643871bf2a483c6e7e161849c587a03dc797b17c20bced193bed"}}, "record": "encode/bam_sha256_fix.txt", "corrected_copies": "encode/gene_counts_c3c_summary.json, encode/isoform_counts_c4d_summary.json", "remaining_discrepancies_not_changed": ["c3c inputs.bai_sha256 0a4afdba... != actual out.sorted.bam.bai SHA-256 5876be8e...", "star_extract/star_gene_counts_summary.json and isoform_counts_star_summary.json inputs.bam_sha256 47febe4f... != actual ENCFF796MMH.bam SHA-256 903bf8da..."]}}

## Known item to check: ENCODE gene log2 Pearson at counts >= 50 (0.9739)

- Operator instruction says: `0.9739` is an already-known item (>=50 correlation; original source record not found) and must be included in the candidate list.
- Evidence README section 9 records a GPU recomputation (2026-12-23 08:28 KST): shared genes 57,820; both >=50 n=11,280; log2 Pearson 0.973922342300; log2 Spearman 0.975522949916; prior source record file not found; 4-digit rounding = 0.9739. See `encode_gene_corr/gene_corr_results.json`.
- Whether the attached preprint currently contains or omits this value must be read from the attached preprint itself; this fact sheet makes no claim about the preprint text.
- The reviewer must include this item in the candidate list and state whether the preprint text is consistent with the evidence record.
