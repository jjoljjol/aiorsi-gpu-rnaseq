# T3 청크 분할 재현성 FAIL 원인·수정·재실행 (2026-12-23 KST)

- 상태: **수정 완료, 엄격 기준 통과** — GSE37704·SEQC 모두 하네스 **12/12 PASS**, 청크 전체 비교 PASS, 전 시험 해시 일치·최대차 0.
- 기존 기록은 덮어쓰지 않았다. 이전 실행: `runs/rnaseq_full_gpu_deg_repro_20261223/` 및 이 증거 폴더 루트. 새 실행: `runs/rnaseq_full_gpu_deg_repro_t3fix_20261223/` 및 현재 하위 폴더 `t3fix_20261223/`.
- 커밋·push 없음. 다운로드 0, FASTQ 미사용, CPU 통계 라이브러리 미실행.
- 수정 파일: `<DATA_ROOT>/AIOS_DATA/portfolio/scripts/rnaseq_full_gpu/deg_bulk_gpu.py` (`betacf`만 변경; SHA-256 old `8c7d1c58…`, new `aa9026ad254ec6a80efc889b8dd4c17dfcf7da3be8671a2ef825d97a7236a993`).

## 1. 원인 지점 (최소재현으로 확인)

**위치:** `deg_bulk_gpu.py::betacf` (정규화 불완전 베타 `betai`가 호출). 기존 코드:

```python
if torch.max(torch.abs(delta - 1.0)).item() < EPS_CF:
    break
```

이 조건은 **현재 청크 전체 유전자의 최대 |delta−1|**을 봤다. 그래서 청크 크기가 다르면 연속분수 반복이 끝나는 시점이 달라졌다. 같은 유전자가 청크 256에서는 108회, 1024에서는 132회, 4096/전체에서는 169회(back 분기)까지 갱신되어 p/padj가 1 ULP 수준으로 달라졌다. 다른 reduction(sum 기반 정규화·GLM·APL·QL·median-of-ratios)은 원인이 아니었다: 청크 간 `baseMean`, `log2FC`, `SE`, `stat`, `ql_dispersion`, `max_cooks`는 비트 동일했고 `pvalue`/`padj`만 달랐다.

**최소재현 결과** (`scripts/debug_betai_chunk.py`, 기존 코드, 기준 실행의 정확한 `stat` 벡터에 `betai`만 재적용):

| 청크 | 4096 대비 다른 p 유전자 | 최대 abs diff | 비트 일치 |
|---:|---:|---:|---|
| 256 | 3,204 / 13,783 | 4.108e-15 | False |
| 1,024 | 2,298 / 13,783 | 2.665e-15 | False |
| 4,096 | 0 | 0 | True |
| 13,783 (전체) | 2,187 / 13,783 | 2.442e-15 | False |

- 기존 `betacf` 반복 횟수(배치 최대 수렴): front는 모든 청크 300회, back은 108(256)/132(1024)/169(4096)/169(전체)회.
- 기존 `betai`를 청크 4096으로 재계산한 값은 파이프라인 기준 p와 비트 동일했다 → 차이는 전적으로 `betai` 내부 청크 의존 반복 종료에서 발생.

## 2. 수정 내용

`betacf`를 **원소별 수렴·고정(freeze)**으로 변경했다.

- 각 원소가 자기 `|delta−1| < EPS_CF`에 도달하면 그 원소의 `d`, `c`, `h`를 그 시점에 고정한다.
- 루프는 활성 원소가 없을 때만 끝난다. 청크 크기에 따라 루프 전체 횟수는 달라도, 이미 수렴한 원소는 더 이상 갱신되지 않으므로 각 유전자의 연산 열은 청크 구성과 무관하다.
- 통계 방법·필터·임계값·BH·TSV 포맷(`%.12g`)·허용오차는 바꾸지 않았다. 기준 완화·임의 보정 없음.
- 검증(`scripts/debug_betai_freeze.py`): 수정 `betai`는 청크 256/1024/4096/13783 모두 비트 동일, 최대차 0.

## 3. 재실행 결과

### 3.1 T0–T4 재현성 (기존 시드·청크 설정 동일)

| 데이터 | T0 반복 | T1 샘플순열 5 seed | T2 행순열 3 seed | T3 청크 256 | T3 청크 1024 | T3 청크 전체 | T4 체크포인트 | 합계 |
|---|---|---|---|---|---|---|---|---|
| GSE37704 | PASS | PASS 5/5 | PASS 3/3 | PASS (SHA 일치, maxΔ 0) | PASS (SHA 일치, maxΔ 0) | PASS (19808, SHA 일치, maxΔ 0) | PASS | **12/12** |
| SEQC MAY A vs B | PASS | PASS 5/5 | PASS 3/3 | PASS (SHA 일치, maxΔ 0) | PASS (SHA 일치, maxΔ 0) | PASS (43919, SHA 일치, maxΔ 0) | PASS | **12/12** |

- 모든 시나리오에서 TSV SHA-256 일치, `max|Δ|`(baseMean/log2FC/SE/stat/p/padj/ql_disp/max_cooks) 0, Pearson·Spearman 상관 1.0, top100/500/1000 Jaccard 1.0, FDR 0.05/0.01 Jaccard 1.0, 잔차 요약 최대차 0.
- T4 추가: 별도 CLI 프로세스 `--stop-after-chunks 2` → RC=75, 별도 프로세스 `--resume` → RC=0, 출력 SHA가 기준과 동일(`db79fae3…`). 실제 SIGKILL·95 °C 중단 후 재개는 미시험.

### 3.2 기준 결과 유지 여부

| 데이터 | 입력 | 검정(≥10) | 수렴/실패 | FDR<0.05 (up/down) | FDR<0.01 | 이전 run과 비교 |
|---|---:|---:|---:|---|---:|---|
| GSE37704 | 19,808 | 13,783 | 13,756 / 27 | 9,436 (4,705/4,731) | 8,496 | 검정 수·DEG 수·up/down·수렴·flag 모두 동일 |
| SEQC MAY A vs B | 43,919 | 34,999 | 33,381 / 1,618 | 28,611 (14,730/13,881) | 26,755 | 검정 수·DEG 수·up/down·수렴·flag 모두 동일 |

- **기준 TSV SHA는 이전 실행과 달라졌다.** 원인은 수정한 `betacf` 수렴 방식이 바뀌어 p/padj가 원소별 수렴값으로 다시 계산됐기 때문이다. 통계 방법·유전자 집합·DEG 판정 수는 바뀌지 않았다.
  - GSE37704: old `ba3b7e915243c1aa53638719b68e5db31262ccba8dbd464130315e9ac325087f` → new `db79fae3acb0f8eb094cf5098b4dad7a5ab4453eac548dd540165ec79f3b626d`
  - SEQC: old `a6bf5b7b96601e920ae461edc863ebd2e8cbc81d5fdbb42930cf3f827421012f` → new `17d4664231353a43b1f7d2de4f7d9a984a3aa326695c601c825d5564dc5ce310`
- 이전·새 TSV 열별 비교: `baseMean`·`log2FC`·`SE`·`stat`·`ql_dispersion`·`max_cooks`·`converged`·`flag`는 완전 동일. `pvalue`/`padj`만 텍스트 차이: GSE p 68행/padj 76행, SEQC p 179행/padj 168행; 최대 절대차 약 1.0e-12(표기 반올림 포함). FDR 0.05/0.01 경계를 넘어 판정이 바뀐 유전자는 없다(카운트 동일).

## 4. 온도·소요 시간 (새 실행)

| 실행 | max Tctl | 평균 Tctl | 벽시계 | 모드 | RC |
|---|---:|---:|---:|---|---:|
| 원인 재현 (`debug_betai_chunk`) | 71.1 °C | 65.73 °C | 95 s | normal 22 | 0 |
| 수정 검증 (`debug_betai_freeze`) | 70.2 °C | 63.77 °C | 43 s | normal 10 | 0 |
| GSE37704 suite | **71.4 °C** | 57.01 °C | 163 s (suite 156.5 s) | normal 38 | 0 |
| SEQC suite | **75.6 °C** | 57.93 °C | 400 s (suite 394.0 s) | normal 94 | 0 |
| T3 전체 청크 비교 | 71.4 °C | 57.18 °C | 65 s | normal 15 | 0 |
| CLI 중단(2청크) | 70.9 °C | 60.70 °C | 9 s | normal 2 | 75 |
| CLI 재개 | 74.6 °C | 59.57 °C | 18 s | normal 4 | 0 |

- 모든 실행은 기존 래퍼의 시작 전 65 °C 미만 대기·1.2 s on/3.0 s off 듀티사이클·>90 °C 감속·≥95 °C 중단을 그대로 사용했다. 이번 실행들에는 90 °C 초과·95 °C 중단이 없었다.
- VRAM 피크: GSE 14.67 MB, SEQC 36.16 MB(기준 실행). 장시간 벽시계는 대부분 듀티사이클 휴지와 I/O.

## 5. 산출물·해시

| 파일 | SHA-256 |
|---|---|
| 수정 `scripts/deg_bulk_gpu.py` | `aa9026ad254ec6a80efc889b8dd4c17dfcf7da3be8671a2ef825d97a7236a993` |
| 기존 `scripts/deg_bulk_gpu_old.py` | `8c7d1c586de800b9acf8c9334b6bd6b5bb9873baa851f78722b7d78236e81301` |
| GSE37704 `gse37704/deg_results.tsv` | `db79fae3acb0f8eb094cf5098b4dad7a5ab4453eac548dd540165ec79f3b626d` |
| SEQC `seqc_may_AB/deg_results.tsv` | `17d4664231353a43b1f7d2de4f7d9a984a3aa326695c601c825d5564dc5ce310` |
| GSE37704 `repro/gse37704/repro_metrics.json` | `b18f9ac14fc81713b28d4ea85b913ae2ea7374706064aef174456caee2a903a2` |
| SEQC `repro/seqc_may_AB/repro_metrics.json` | `3f616497fd74ff9ec986f5d7d6d224b9dd109bb95652df21ab3fe52975512112` |

- 수정 전후 스크립트·디버그 스크립트·재현성 metrics·thermal 로그는 이 폴더에 복사했다. 시나리오별 전체 TSV·체크포인트는 새 실행 폴더 `repro/`에 있다.
- 전체 파일 해시는 `SHA256SUMS.txt`와 `40-evidence/MANIFEST.json`에 등록한다.
- 검증 명령: `cd <REPO_ROOT> && python3 90-dev-tools/verify_evidence_integrity.py --dir 40-evidence --manifest 40-evidence/MANIFEST.json --reanchor`
- 한계: 옵션 0 공개 카운트 기반 탐색적 검증이며 end-to-end GPU 정렬·정량 증거가 아니다. SEQC A/B는 서로 다른 RNA 혼합물·기술 lane이다. T4는 의도적 청크 경계 종료이며 SIGKILL·열 중단 재개는 미시험.
