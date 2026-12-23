# GPU 다중 샘플 DEG 구현·재현성 검증 (옵션 0, 2026-12-23 KST)

- 작성: 2026-12-23 KST (Buffy / Freebuff Desktop)
- 상태: **실행 완료. 단, 설계의 엄격 합격 기준은 부분 미달** — T0/T1/T2/T4는 통과, T3(청크 256/1024/전체)는 해시·최대차·비트 일치 기준 실패(원인: GPU 배치 크기 의존 반올림, 아래 §4).
- 범위: 승인된 **옵션 0만** 사용(로컬 GSE37704 + SEQC GSE47774 카운트, 다운로드 0, FASTQ 0). 해석은 탐색적·기술 재현성으로 한정.
- CPU 통계 라이브러리(PyDESeq2·DESeq2·edgeR·limma 등) 실행 없음. 모든 통계 연산은 torch ROCm float64 GPU에서 수행. CPU는 파일 I/O·문자열 매핑·JSON/TSV 직렬화·오케스트레이션만 담당.
- 실행 폴더: `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_deg_repro_20261223/`
- 기계가독 요약: `report.json` (schema `ai-drylab.rnaseq_gpu_deg_repro.v1`)
- 명령 원문: `commands.txt`
- 설계 문서: `70-docs/RNA-SEQ-GPU-MULTISAMPLE-DEG-REPRO-DESIGN-20261223.md` (사본 `design.md`)
- 커밋/push: 하지 않음(지시대로).

## 1. 구현 내용

새 모듈 `analysis/deg_bulk_gpu.py` (원본: `<DATA_ROOT>/AIOS_DATA/portfolio/scripts/rnaseq_full_gpu/deg_bulk_gpu.py`, SHA-256 `8c7d1c586de800b9acf8c9334b6bd6b5bb9873baa851f78722b7d78236e81301`):

1. 정규화: all-positive 유전자 median-of-ratios (fallback poscounts), GPU.
2. NB GLM: `~condition`(절편+조건, p=2), vectorized Fisher scoring/IRLS, log link + log size-factor offset. 수렴 tol 1e-8, max 60회(설계 50회보다 여유; 코드 기본 60).
3. Dispersion: 유전자별 Cox-Reid adjusted profile likelihood, log 격자 64점(1e-8~10), 평균 구간 20-bin 중앙값 추세 + 로그 dispersion 정규 EB 축소(τ²=4 상한, 가중치 0.889). *설계의 사전분포 추정을 단순 moment 기반으로 구현 — 한계 §6.*
4. QL dispersion: residual deviance/df(4) + squeezeVar moment 근사. 두 데이터 모두 `df_prior=1000`(관측 log 분산이 trigamma(df/2)보다 작아 무한 사전분포 쪽), `s0²` 1.0727(GSE)/1.1496(SEQC).
5. 검정: LRT deviance 감소/ql_disp = F(1, df_res+df_prior), `betai`로 p 계산(양측 F 동치). LFC=β/ln2, SE=sqrt(ql_disp·Var(β)), LFC 축소 없음.
6. BH: 검정 유전자 전체에 대해 GPU BH, 동률은 gene_id 정렬 안정 정렬.
7. 진단: per-observation NB deviance residual, Pearson residual 기반 Cook 거리(닫힌식, leverage), 요약 분위수, Cook>1/>4 유전자 수.
8. 재현성 하네스: T0 반복, T1 샘플 순열 5 seed, T2 유전자 행 순열 3 seed, T3 청크 256/1024/전체, T4 체크포인트 중단·재개. 샘플/유전자 순서는 로더에서 ID 기준 canonical 정렬(순열 불변성 확보).
   - 체크포인트는 phaseA(적합·deviance·raw QL)와 final(검정·잔차·Cook) 청크 파일로 저장. 중단 시험은 **의도적 청크 경계 종료(CLI RC=75)**이며 SIGKILL이 아님.

열 제어 래퍼 `run_gpu_duty_thermal.sh` (SHA-256 `a28f92fac98496541811046796d0f3b157825ed3706eb5fc28c196819eb72967`): 시작 전 Tctl < 65 °C 대기, 1.2 s on/3.0 s off 듀티사이클, Tctl > 90 °C 감속(휴지), ≥ 95 °C SIGKILL. 모든 최종 실행에서 시작 게이트 대기 0초(시작 Tctl 50.0/52.1 °C), 95 °C 중단 없음.

## 2. 입력·출력 해시

| 항목 | SHA-256 |
|---|---|
| GSE37704 Figshare counts (`GSE37704_figshare_featurecounts.csv`) | `31bc93772a101550b55e598bf2e75655be25714e8d5e8f2f8abb07093676eb22` |
| GSE37704 metadata (`GSE37704_figshare_metadata.csv`) | `29c13170feb199e86ced6995f4eaacd28b94d57b9a249c4856d9b7a34a8a727e` |
| `inputs/coldata_gse37704.csv` | `5e34569af358a036c92547d39efd74b4ad7f73666a18ceb180e054f6c4873197` |
| SEQC GSE47774 MAY counts (`GSE47774_SEQC_ILM_MAY.txt.gz`) | `fa5edf667c3e935d76a6dd4ffd14abcce13d7c7d47ead364bb0a096a9ddb9b27` |
| `inputs/coldata_seqc_may_AB_3v3.csv` | `757b79289f86b6b47bc32914c06838cf5841040b961f60ba0b8c2abdbdc408e1` |
| `deg_bulk_gpu.py` | `8c7d1c586de800b9acf8c9334b6bd6b5bb9873baa851f78722b7d78236e81301` |
| `run_gpu_duty_thermal.sh` | `a28f92fac98496541811046796d0f3b157825ed3706eb5fc28c196819eb72967` |
| GSE37704 baseline `deg_results.tsv` | `ba3b7e915243c1aa53638719b68e5db31262ccba8dbd464130315e9ac325087f` |
| GSE37704 baseline `deg_summary.json` | `50d34688418dc088c1f36e684f20fdd789862143dc95f8e171a036dea95fe604` |
| SEQC MAY A vs B baseline `deg_results.tsv` | `a6bf5b7b96601e920ae461edc863ebd2e8cbc81d5fdbb42930cf3f827421012f` |
| SEQC MAY A vs B baseline `deg_summary.json` | `59f5e168318f154f647b89fa6abacf10b82c0c673b4cca4ddef806e8a1ec1948` |
| GSE37704 민감도(≥20) `deg_results.tsv` | `62fa6c7019c540c23502dd6e2428db179ad7335a605297bd6426fc23e0ea5952` |
| SEQC 민감도(≥20) `deg_results.tsv` | `8e4189276b04878b76509cb14dad4abaea163d9597bd0a06b9fde4c1e73c1dbe` |
| GSE37704 `repro_metrics.json` | `dd974ca2f03db4f8711132fb990c6fff2e6f1b949bcc2e529183e90fc4f6fa8b` |
| SEQC `repro_metrics.json` | `398daf5f3bb2b34b17d0503495d05c1681fc87b59fd40bc627208530282f033b` |

파일별 SHA-256은 `SHA256SUMS.txt`와 `40-evidence/MANIFEST.json`에 등록.

## 3. 기준 실행 결과 (탐색적)

### 3.1 GSE37704: hoxa1_kd vs control_sirna (3 vs 3 생물학적 반복)

- 입력 19,808 유전자, 필터(총 count ≥10) 후 검정 **13,783**, 수렴 13,756, 수렴 실패 flag 27(완전분리·경계), nonfinite 0.
- DEG: **FDR<0.05 9,436개(up 4,705 / down 4,731)**, **FDR<0.01 8,496개(up 4,210 / down 4,286)**.
  - 참고(역사 기록, 재실행 안 함): 과거 CPU PyDESeq2는 FDR<0.01 7,217개(up 3,558/down 3,659), FDR<0.05 8,292개. 같은 방향 규모이나 수치는 다름 — GPU 구현의 dispersion/QL 사전분포 차이와 필터·수렴 처리 차이로 보이며, CPU 결과에 맞추지 않았다.
- 잔차: ql_dispersion 중앙값 1.0723(IQR 1.0712~1.0729, 0~100% 1.0684~1.0827); deviance residual 분위수(0/5/50/95/100%) -3.243/-1.323/-0.008/1.253/2.434; max Cook 중앙값 0.625(0.008~3.225), Cook>1 1,355 유전자, Cook>4 0.
- 산출: `gse37704/deg_results.tsv` (컬럼: gene_id, baseMean, log2FC, SE, stat, pvalue, padj, ql_dispersion, converged, flag, max_cooks), `gse37704/deg_summary.json`.
- 필터 민감도(총 count ≥20): 검정 13,164, 수렴 13,152, FDR<0.05 9,343(up 4,659/down 4,684), FDR<0.01 8,469(up 4,196/down 4,273). (`gse37704/sens20_*`)

### 3.2 SEQC GSE47774 MAY A vs B (flowcell BD0E99ACXX, L01–L03 각 3 lane, TranscriptID 단위)

- 샘플: `SEQC_ILM_MAY_A_1_L01..L03_ATCACG_BD0E99ACXX` vs `SEQC_ILM_MAY_B_1_L01..L03_CGATGT_BD0E99ACXX`. A=UHRR, B=HBRR 혼합물로 서로 다른 RNA이며 lane은 **기술 반복**임. 생물학적 반복 아님.
- 입력 43,919 transcript ID, 필터 후 검정 **34,999**, 수렴 33,381, 수렴 실패 flag 1,618, nonfinite 0.
- DEG: FDR<0.05 28,611개(up 14,730/down 13,881), FDR<0.01 26,755개(up 13,824/down 12,931). A/B가 서로 다른 혼합물이므로 큰 DEG 수는 예상되나, 이는 기술 재현성·탐색 결과일 뿐 생물학적 일반화가 아니다.
- 잔차: ql_dispersion 중앙값 1.149(IQR 1.148~1.150, 0~100% 1.145~1.165); deviance residual 분위수(0/5/50/95/100%) -3.850/-1.376/0.000/1.245/3.373; max Cook 중앙값 0.616(0.001~4.000), Cook>1 4,143, Cook>4 0.
- 산출: `seqc_may_AB/deg_results.tsv`, `deg_summary.json`.
- 필터 민감도(≥20): 검정 33,514, 수렴 32,363, 실패 1,151, FDR<0.05 27,893, FDR<0.01 26,620. (`seqc_may_AB/sens20_*`)

## 4. 재현성 지표와 설계 합격 기준 대조

정의: SHA=고정 포맷 TSV(유전자 ID 정렬, `%.12g`) SHA-256 동일 여부; max|Δ|는 공통 유전자의 log2FC·SE·stat·p·padj·ql_disp·Cook 절대차 최대; 상관은 log2FC와 -log10(p)의 Pearson/Spearman; topN은 padj 오름차순(gene_id 안정 정렬) 상위 100/500/1,000 Jaccard; FDR 집합은 padj<0.05/0.01 Jaccard; 잔차는 요약 분위수 최대차.

### 4.1 GSE37704 (기준 SHA `ba3b7e91…`)

| 시험 | SHA 일치 | max\|Δp\| | max\|Δpadj\| | r(log2FC) | Spearman(-log10p) | topN Jaccard 100/500/1000 | FDR 0.05/0.01 Jaccard | 잔차 maxΔ | 판정 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| T0 반복(독립 로드·재실행) | 일치 | 0 | 0 | 1.0 | 1.0 | 1/1/1 | 1/1 | 0 | PASS |
| T1 샘플 순열 seed 1–5 (각각) | 일치 | 0 | 0 | 1.0 | 1.0 | 1/1/1 | 1/1 | 0 | PASS (5/5) |
| T2 유전자 행 순열 seed 1–3 (각각) | 일치 | 0 | 0 | 1.0 | 1.0 | 1/1/1 | 1/1 | 0 | PASS (3/3) |
| T3 청크 256 | **불일치** | 4.108e-15 | 5.496e-15 | 1.0 | 0.9999999999977 | 1/1/1 | 1/1 | 0 | **FAIL** |
| T3 청크 1024 | **불일치** | 2.665e-15 | 3.525e-15 | 1.0 | 0.9999999999966 | 1/1/1 | 1/1 | 0 | **FAIL** |
| T3 청크 전체(19808) | **불일치** | 2.442e-15 | 3.220e-15 | 1.0 | 1.0 | 1/1/1 | 1/1 | 0 | **FAIL** |
| T4 체크포인트 중단·재개 | 일치 | 0 | 0 | 1.0 | 1.0 | 1/1/1 | 1/1 | 0 | PASS |

- T3에서 log2FC·SE·stat·ql_dispersion·max Cook은 비트 동일(diff 0)이었고, 차이는 p/padj의 1 ULP급뿐이다. 그러나 설계 기준은 해시 완전 일치·최대차 0이므로 **실패로 기록**했고, 허용오차로 통과시키거나 반올림을 바꾸지 않았다.
- T3 실패 항목: `tsv_sha256_mismatch`, `max_abs_diff_nonzero`, `tensor_not_bitwise_equal`; 256/1024는 `spearman_neglog10p_not_1` 추가. SHA 불일치는 `%.12g` 표기에서도 p/padj 미세 차이가 드러난 것.
- T4: 하네스 내 의도적 중단(2청크 후 정지)·재개는 기준과 해시 일치. 추가로 별도 프로세스에서 `--stop-after-chunks 2` 실행 → **RC=75**(`checkpoint_stopped`) → 별도 프로세스 `--resume` 실행 → RC=0, 출력 SHA `ba3b7e915243c1aa53638719b68e5db31262ccba8dbd464130315e9ac325087f`로 기준과 동일 확인. 단 SIGKILL/95 °C 중단 후 재개는 시험하지 않음.

### 4.2 SEQC MAY A vs B (기준 SHA `a6bf5b7b…`)

| 시험 | SHA 일치 | max\|Δp\| | max\|Δpadj\| | r(log2FC) | Spearman(-log10p) | topN Jaccard 100/500/1000 | FDR 0.05/0.01 Jaccard | 잔차 maxΔ | 판정 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| T0 반복 | 일치 | 0 | 0 | 1.0 | 1.0 | 1/1/1 | 1/1 | 0 | PASS |
| T1 샘플 순열 seed 1–5 (각각) | 일치 | 0 | 0 | 1.0 | 1.0 | 1/1/1 | 1/1 | 0 | PASS (5/5) |
| T2 유전자 행 순열 seed 1–3 (각각) | 일치 | 0 | 0 | 1.0 | 1.0 | 1/1/1 | 1/1 | 0 | PASS (3/3) |
| T3 청크 256 | **불일치** | 5.329e-15 | 6.189e-15 | 1.0 | 0.9999999999950 | 1/1/1 | 1/1 | 0 | **FAIL** |
| T3 청크 1024 | **불일치** | 1.776e-15 | 2.054e-15 | 1.0 | 0.9999999999961 | 1/1/1 | 1/1 | 0 | **FAIL** |
| T3 청크 전체(43919) | **불일치** | 1.221e-15 | 1.416e-15 | 1.0 | 0.9999999999978 | 1/1/1 | 1/1 | 0 | **FAIL** |
| T4 체크포인트 중단·재개 | 일치 | 0 | 0 | 1.0 | 1.0 | 1/1/1 | 1/1 | 0 | PASS |

- T3 실패 항목은 GSE와 동일(`tsv_sha256_mismatch`, `max_abs_diff_nonzero`, `tensor_not_bitwise_equal`, `spearman_neglog10p_not_1`). Pearson(log2FC/-log10p/padj)는 모두 1.0, Spearman(log2FC/padj)도 모두 1.0.
- 결과: 두 데이터 모두 하네스 12개 시나리오 중 **10개 PASS / 2개 FAIL**, 별도 T3 전체 청크도 FAIL. **설계의 엄격 재현성 합격 기준은 완전 충족되지 않음.** 원인은 유전자 청크 배치 크기에 따른 GPU reduction 반올림 차이(ULP)로 추정되며, 코드·수치를 기준에 맞추기 위해 임의 보정하지 않았다.

## 5. 온도·소요 시간

| 실행 | 시작 게이트 | max Tctl | avg Tctl | 모드(샘플 수) | 벽시계 | RC |
|---|---:|---:|---:|---|---:|---:|
| GSE37704 suite (T0–T4, 14회 계산) | 50.0 °C, wait 0 s | **72.0 °C** | 56.43 °C | normal 36, end 1 | 154 s (suite 148.4 s) | 0 |
| SEQC MAY suite (T0–T4, 14회 계산) | 52.1 °C, wait 0 s | **92.8 °C** | 66.32 °C | normal 86, throttle>90C 1, cool>=85C 1, end 1 | 377 s (suite 375.3 s) | 0 |
| T3 전체 청크 추가 비교(2 데이터) | — | 79.5 °C | 59.72 °C | normal 15, end 1 | 65 s | 0 |
| 필터 민감도 ≥20(2 데이터) | — | 72.5 °C | 59.28 °C | normal 8, end 1 | 36 s | 0 |
| T4 CLI 중단(2청크) | — | 71.1 °C | 59.08 °C | normal 2, end 1 | 10 s | 75 |
| T4 CLI 재개 | — | 75.0 °C | 62.72 °C | normal 4, end 1 | 17 s | 0 |

- SEQC suite에서 08:57:10 KST에 **92.8 °C > 90 °C** 감속 이벤트 1회 발생, 래퍼가 휴지 후 `cool>=85C` 경유, 95 °C 강제 중단은 없음. 모든 실행은 듀티사이클 1.2 s on/3.0 s off로 수행.
- 기준 실행 1회 내부 wall: GSE 7.638 s, SEQC 8.263 s; VRAM 피크 14.67 MB(GSE), 36.16 MB(SEQC). wall 대부분은 듀티사이클 휴지와 로드·I/O.
- 로그: `logs/gse37704_suite.log`(+`.thermal.tsv`), `logs/seqc_suite.log`(+`.thermal.tsv`), `logs/gse37704_cli_stop.log`, `logs/gse37704_cli_resume.log`, `logs/chunk_all_checks.log`, `logs/sens20.log`.

## 6. 실패·미달 항목과 한계

1. **T3 청크 분할 엄격 기준 실패**(위 §4): 해시 불일치, p/padj 최대차 ~1e-15. T0/T1/T2/T4는 통과. 설계 기대(모든 시험 해시 완전 일치)와 다르므로 그대로 기록.
2. **옵션 0 데이터**: GSE37704는 공개 STAR/featureCounts 카운트(GRCh38 reanalysis), SEQC GSE47774는 Subread hg19 transcript count로, 우리 GPU 정렬·정량 산출물이 아님. End-to-end GPU 다중 샘플 증거가 아니다.
3. **SEQC A vs B 해석 한계**: A(UHRR) vs B(HBRR)는 서로 다른 RNA 혼합물이고 lane 3개는 기술 반복. DEG 수(28,611)를 생물학적 차이·재현성으로 일반화할 수 없음. TranscriptID 단위이며 유전자 수준 집계 아님.
4. **n=3 vs 3 탐색적**: 검정력 낮음, LFC 축소 없음. GSE37704 27개, SEQC 1,618개 유전자는 완전분리로 IRLS 수렴 실패 flag(converged=0, flag=2)가 붙었고 극단적 경계 LFC가 생길 수 있음. 필터링하지 않았고, Cook>1 유전자도 제거하지 않음(GSE 1,355, SEQC 4,143).
5. **구현 단순화**: dispersion 사전분포는 정규 moment 근사(τ² 상한 4), QL squeezeVar는 `df_prior=1000` 상한으로 사실상 s0² 쪽으로 강하게 축소됨. Welch t 보조 민감도, independent filtering, 검정력 곡선, df-prior 불확실성 부트스트랩은 구현/실행하지 않음. SEQC lane 평균/qPCR 방향 일치율도 이번 범위에서 계산하지 않음.
6. **T4 중단 방식**: 의도적 청크 경계 종료(RC=75)와 별도 프로세스 재개만 시험. 실제 SIGKILL·95 °C 중단 후 재개는 미시험. 하네스 내 T4는 같은 프로세스에서 체크포인트 파일을 다시 읽는 방식.
7. **열 이벤트**: SEQC suite에서 92.8 °C 감속 1회. 95 °C 강제 중단·실패는 없었으나, SEQC 재실행 시 온도 여유가 크지 않음.

## 7. 검증

```bash
cd <REPO_ROOT>
python3 90-dev-tools/verify_evidence_integrity.py --dir 40-evidence --manifest 40-evidence/MANIFEST.json --reanchor
```

- 이 폴더의 모든 파일은 `40-evidence/MANIFEST.json`에 reanchor 등록하고 검증 명령으로 확인한다.
- 시나리오별 전체 TSV·JSON은 실행 폴더 `repro/gse37704/`(31 MB), `repro/seqc_may_AB/`(77 MB), `repro/gse37704_cli_ckpt/`에 보존. evidence에는 기준 TSV·summary·metrics·thermal 로그·명령·스크립트 스냅샷을 복사했다.
- 무관 staged 파일 `60-shared-services/rapipe/configs/gse301119_residual_only.json`은 건드리지 않았고 git commit/push도 하지 않았다.
