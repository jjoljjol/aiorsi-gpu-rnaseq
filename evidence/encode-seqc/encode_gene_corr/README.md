# ENCODE ENCSR000AFM rep1 gene count 상관 재확인 (2026-12-23 08:21 지시)

- 실행 폴더: `<DATA_ROOT>/AIOS_DATA/portfolio/runs/rnaseq_full_gpu_encode_gene_corr_20261223/`
- 실행: 2026-12-23 08:28 KST, GPU(ROCm torch 2.15.0, HIP 7.17.0, AMD Radeon 8060S Graphics, float64).
  RC=0, max Tctl 61.8 °C, wrapper wall 9 s, GPU wall 3.879 s, peak VRAM 5,836,288 B. 시작 전 44.9 °C(<65 °C), 듀티사이클 1.2 s on/3.0 s off, >90 °C 감속·>=95 °C 중단 규칙을 넣은 `run_gpu_duty_thermal.sh` 사용(실행 중 90 °C 초과 없음).
- CPU 역할: TSV 읽기·gene_id 교집합·JSON/TSV 쓰기만. 필터 마스크, log2, Pearson, 순위·Spearman, n 계산은 전부 GPU.

## 정의

| 항목 | 값 |
|---|---|
| GPU count 파일 | `runs/rnaseq_full_gpu_encode_ENCSR000AFM_20261222/quantify/gene_counts_c3c.tsv` (SHA-256 `b8c0ec41e31ba08b21b437bc354fca2004f2b08cfe7d3f4ff597f6d083331274`, 57,820 gene) |
| STAR count 파일 | `runs/rnaseq_full_gpu_encode_ENCSR000AFM_20261222/star_extract/star_gene_counts.tsv` (SHA-256 `9edf2d527f771e93810ff82318c4f486953ef23f6ea05bc49b4bb7ce452c9203`, 57,820 gene) |
| 유전자 대응 | gene_id 교집합 57,820개(양 파일 동일) |
| ≥50 필터 대상 | **양쪽 raw count 모두** ≥50: GPU count ≥ 50 AND STAR count ≥ 50 |
| ≥10 필터 | 양쪽 raw count 모두 ≥10 (기존 기록과 동일) |
| 전체 | 공유 gene_id 전체 (count 0 포함) |
| log2 변환 | `log2(count + 1)` (pseudocount +1), raw read-level count 기준, CPM 미사용 |
| Pearson | `log2(count+1)`의 Pearson |
| Spearman | `log2(count+1)`의 1-based average rank의 Pearson (동률 평균순위) |

## 결과

| 필터 | n | log2 Pearson | log2 Spearman | 기존 기록 대조 |
|---|---:|---:|---:|---|
| 전체 공유 gene | 57,820 | 0.952790781440 | 0.926110286161 | 기존 0.952790781438526 / 0.9261102861606846; n 동일, ΔPearson +1.55e-12, ΔSpearman 0 |
| 양쪽 ≥10 | 15,355 | 0.968395435617 | 0.969402048806 | 기존 0.9683954356169394 / 0.9694020488063458; n 동일, ΔPearson −1.34e-14, ΔSpearman +2.22e-16 |
| **양쪽 ≥50** | **11,280** | **0.973922342300** | **0.975522949916** | 이전 파일 기록 없음. 소수 4자리 반올림 = **0.9739** |

- 이전 기록값과 차이는 GPU float64 합산 순서에 따른 1e-12 수준이며, 1e-9 허용오차 대조는 통과한다(`gene_corr_results.json`의 `checks`).

## 0.9739 출처 검색

- `0.9739`를 실행 폴더·로그·json·report·README·이전 대조 기록·v1/v2 프리프린트·70-docs·twin 70-docs에서 검색했다.
- ENCODE 실행 폴더/증거/이전 대조 기록(`accuracy_encode_results.json`, `compare.log`, `compare2.log`, `compare_encode_star.py`, `report.json`, `README.md`)에는 **0.9739 상관값 기록이 없다.** 기존 JSON에는 ≥50에 대해 `log2fc_cpm_both_ge50`만 있고 ≥50 상관은 없다.
- `0.9739` 문자열은 ENCODE `isoform/isoform_usage_c4d.tsv`·`transcript_counts_c4d.tsv`의 긴 소수(예: 0.97397360, 0.97395936)에서 부분 문자열로만 검출됐고 상관값이 아니다. 그 외에는 무관한 다른 프로젝트 파일(cellgemma, MD .gro, GDSC CSV, scipy 상수)에서만 검출됐다.
- 현재 프리프린트 v2 `70-docs/preprint/gpu-rnaseq-preprint-v2.md` **319행**은 "지시에서 제공됐지만 source 파일에서 찾지 못한 값(예: ENCODE gene log2 Pearson at counts ≥50)"이라며 이 값을 넣지 않았다고 기록한다.
- 따라서 로컬 기록에 남은 0.9739의 출처 파일·행은 **없다**. 다만 이번 GPU 재계산의 양쪽 ≥50 Pearson `0.973922342300`을 소수 4자리로 반올림하면 `0.9739`로, 예전에 보고된 숫자와 일치한다. 이전 보고 시점에 이 ≥50 상관이 파일로 저장되지 않았던 것으로 보이며, 그 숫자가 어느 보고/메시지에서 먼저 나왔는지는 로컬 산출물만으로 확인할 수 없다.

## 파일과 SHA-256

`SHA256SUMS.txt` 참고. 주요 파일:
- `gene_corr_gpu.py` `ef712214823579621e078b729d5fd52c1390dcec23fc03a6e43c7b3fd5cbbc4d`
- `run_gpu_duty_thermal.sh` `a28f92fac98496541811046796d0f3b157825ed3706eb5fc28c196819eb72967`
- `gene_corr_results.json` `68610233b52628e15d06b6c570e293dd6f46ddb1699a10bf698a81c1fad52d50`
- `gene_corr_summary.tsv` `e568844d1cf7f4c2795264746e6249826fb6834285f0e2ac7a7a92a5d4095490`
- `gene_corr_run.log` `709e201b5847191970de621c3c8642002e32617465f7877e982a71258bc69e3d`
- `gene_corr_run.log.thermal.tsv` `0ec5e9ad670a8439f33f4c56f1f4434f107e7fe906d3a04afb7a6fd2d00532de`
