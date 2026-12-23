# 2026-12-23 Glimmer reviewer activation and first R1 review

- 지시: 2026-12-23 08:22 KST
- 상태: 완료 (실제 호출 1회 성공; 첫 시도는 프롬프트 과대로 미완료, 아래 참조)
- 원칙: 글리머 출력은 `advisory_only: true` 참고 의견. 숫자·해시·판정은 결정적 코드/스크립트와 사람 원문 대조가 한다.

## 1. 만든 문서·스크립트
- 사용법/배치: `<REPO_ROOT>/70-docs/GLIMMER-REVIEWER-USAGE-20261223.md`
- 규칙: `<REPO_ROOT>/70-docs/glimmer-reviewer/RULES.md`
- 체크리스트: `<REPO_ROOT>/70-docs/glimmer-reviewer/CHECKLIST.md`
- 스크립트(원본): `<DATA_ROOT>/AIOS_DATA/portfolio/scripts/glimmer_review/`
  - `glimmer_review.py`, `build_evidence_fact_sheet.py`, `verify_review_candidates.py`, `README.md`, `prompts/R1..R4_*.md`

## 2. 첫 실전 R1 호출 (성공)
- 실행 명령: `R1_preprint_number_check/command.txt`
- 입력: `70-docs/preprint/gpu-rnaseq-preprint-v2.md` (호출 시 SHA-256 `2763697abc06a810…`), `facts/evidence_fact_sheet.md` (SHA-256 `1b2271dac1d6177d…`)
- 서버: `<AIOS_ROOT>/AI_hub/muse-glimmer/serve.sh` (llama.cpp HIP gfx1150, `-ngl 999`, dflash n-max 7), 로그 `R1_preprint_number_check/server.log`; GPU offload 확인 `gpu_check.txt` (`layer 0 is assigned to device ROCm0`).
- 결과: status `ok`, prompt 54,802 tok, completion 2,048 tok (`finish_reason=length`), wall 302.051 s, TTFT 200.687 s, decode 20.205 tok/s (server timing 20.147 tok/s), prefill 273.60 tok/s, draft acceptance 0.26967.
- 온도/VRAM: 시작 전 Tctl 52.875 °C (<65), 추론 중 peak Tctl 71.375 °C, peak edge 70.0 °C, peak VRAM 5.44 GB, GPU use avg 99.98 %; 감속(>90) 0회, 중단(>95) 0회. 샘플 81개 `thermal_samples.tsv`.
- 응답 해시: `output.txt` SHA-256 `47b34fc4acc5dcc3273a9725791cc66ff40d28a57b9d2dfab834e8da6910ae7a`; `response.sse.txt` `643795268f3a3f0c76af6d2c0facec8d09ca8461a06bca3df5f4ac73ef807405`.
- 종료: SIGTERM 프로세스 그룹, `freq_guard` 포함 종료 확인; power profile balanced, CPU scaling_max_freq 5187500, 포트 8080 닫힘.
- 모델 SHA-256: main `ded20b3b…addeb91`, draft `f60ab6de…4f461d2`, mmproj `7b7ccaf0…29da2827`.

## 3. 실패 시도 기록(원인과 로그 보존, 반복 재시도 없음)
- 시작 게이트/GPU 확인 1차: 서버 로그의 GPU 표기가 `layer 0 is assigned to device ROCm0`인데 검사 문자열이 `offload`만 찾아 호출을 거부하고 서버를 종료했다. 로그 `R1_attempt1_prompt_overflow/gpu_check_failed.json`; 검사 패턴을 ROCm0 device assignment까지 포함하도록 고친 뒤 진행.
- 2차: 프롬프트가 65,435 토큰(64k 컨텍스트 한계 직전)이라 295 s 도구 제한 안에 응답이 끝나지 않았고 클라이언트가 중단됨. 서버 로그에 prompt processing 280 tok/s, 생성 중단 기록. 이후 사실 시트를 축소해 54,802 토큰으로 한 번만 재호출해 성공.

## 4. 후보 목록과 검증
- 글리머 출력 후보: 8개 (완전 JSON 7개 + `max_tokens` 절단 1개). `R1_preprint_number_check/candidates.json`, 원문 `output.txt`.
- 결정적 검증: `R1_preprint_number_check/verified_candidates.tsv`, `candidate_verification.json`.
- 사람 원문 대조: `R1_preprint_number_check/review_decisions.md`.
  - 채택할 설명 후보 2건: (2) SEQC annotated 141,834(행 기준) vs 141,830(고유 좌표 기준), (3) ENCODE reverse-stranded 표기 vs 실제 counting option unstranded.
  - 알려진 0.9739/≥50 항목 포함: 현재 증거 `encode_gene_corr/gene_corr_results.json`에 재계산값 0.973922342300(n=11,280, Spearman 0.975522949916)이 기록됨; 프리프린트 v2도 K41로 반영. 원래 출처 기록은 여전히 없음.
  - 기각 1건(4.9%/9.2% 반올림 일치), 증거 폴더 밖 인용 K 파일에서 확인 3건(84.4 °C, SEQC gene counts, 0.949), 절단 중복 1건.

## 5. 동시 업데이트 메모
- 호출 중 다른 작업이 같은 증거/프리프린트를 08:28–08:37 KST에 갱신했다(README §9, `encode_gene_corr/`, 프리프린트 v2 K41). 호출은 갱신된 프리프린트를 읽었다. 호출에 쓴 사실 시트의 Known item 문구는 이전 프리프린트 기준이어서 stale였고, `build_evidence_fact_sheet.py`를 수정해 `facts/evidence_fact_sheet_corrected.md`를 별도 저장했다(호출 입력 원본은 보존).
