# 보완 사항과 다음 단계 (Roadmap)

2026-11 기준 저장소 상태를 점검한 결과다.
**현재 위치 (2026-11-24 갱신): 파이프라인은 toy 와 Pythia truth 로 검증됐고, 첫 실데이터 EEC (CMS 2011A MOD) 의 data/Pythia 차이 세 가지가 주로 검출기 효과임을 MOD SIM 으로 확인했다. charged 입자(pT > 1 GeV) EEC 를 입자 수준으로 unfolding 했다 (closure·stress test 통과, 체계 오차 포함). 후속(2026-12): half-rise 감소의 원인(q/g 혼합), arXiv:2201.07800 조건 비교, 간이 검출기 모형으로 응답 모형 의존성 평가. E3C/E2C 비율 타당성 점검(2026-12-07): 비율은 검출기·응답 모형 효과를 대부분 상쇄한다 (α_s 추출은 아직). 2026-12-24: 데이터 18 파일 전부로 기울기 재계산(최고 pT 의 2.5σ 는 1.1σ), Pythia 8 템플릿으로 기울기의 α_s 민감도 정량화.**

## 진행 상황

| # | 상태 | 비고 |
|---|---|---|
| A1 테스트 | ✅ | `tests/` 166개, 약 20초. `python -m pytest -q tests` |
| A2 CI | ✅ | `.github/workflows/tests.yml`: pytest + toy tier 분석 + Pythia 검증(소규모) |
| A3 lock 파일 | ✅ | pip: `requirements.txt`. conda: `environment.lock.yml` (linux-64, micromamba 로 생성 후 그 파일로 새 환경을 만들어 검증). conda 경로 검증 중 Python 3.11 numpy 다운그레이드와 conda-forge Pythia 버전 차이를 찾아 수정 |
| A4 Pythia 검증 | ✅ | PASS, 결과는 [pythia_validation_results.md](pythia_validation_results.md). sample register P8-001/002 |
| A5 통계 오차 | ✅ | `eec_with_errors()`: jet 단위 SEM. 최종 결과에는 event 단위 bootstrap 권장 |
| A6 pT 구간 | ✅ | `eec_in_pt_bins()`. Pythia 에서 작은 각도 쪽이 R_L·pT 로 겹치는 것 확인 |
| A7 정규화 규약 | ✅ | `norm="sum_pt"`(기본) / `"jet_pt"`(CMS 방식) |
| A8 메모리 | ✅ 부분 | `chunk_size` 로 블록 처리, 메모리 상한 확보. numba 루프는 아직 필요 없어 보류 |
| B1 hadronisation on/off | ✅ | `--compare-hadronisation`. R_L < 0.01 에서 parton/hadron 모양 비 0.28 |

새로 발견한 함정: **EEC 를 서로 다른 constituent 수의 샘플끼리 비교할 때 self-pair 가중치(Σz²)
차이 때문에 보이는 bin 전체가 위아래로 밀린다.** 모양 비교는 공통 범위로 재정규화해서 한다.
자세한 건 [pythia_validation_results.md](pythia_validation_results.md) §3.

C3 (MOD 데이터셋): ✅ **다운로드하고 첫 EEC 완료** — 단계 3 경로 (a) 참고.

MOD 조건 Pythia 기준선 (7 TeV, R = 0.5, leading 2, pT > 375 GeV): ✅ PASS. pT 구간 4개 모두 작은 각도 쪽이
R_L·pT 로 한 곡선에 겹침, turnover ≈ 7–9 GeV. [pythia_validation_results.md](pythia_validation_results.md) §4.
pTHatMin 을 임계값 근처에 두면 jet 의 3–9% 를 잃는다는 것을 확인하고 pT-hat bias 가중 생성으로 해결.

첫 실데이터 EEC (단계 3a, 파일 3/18, 284059 jet): ✅ 정규화 1.000000. 결과는 [mod_data_results.md](mod_data_results.md).
- data/Pythia 모양 비: R_L < 0.01 에서 0.58, 0.01–0.1 에서 0.91, 0.1–0.5 에서 1.32
- 작은 각도 쪽 half-rise R_L·pT: Pythia 는 pT 구간 사이 거의 일정(2.79→2.54 GeV), 데이터는 2.94→4.57 GeV 로 증가
- R_L ≈ 0.3 의 두 번째 극대는 중성 강입자 PFC 가 만든다 (pileup 무관)
- 검출기 수준 vs truth 라 원인은 판정하지 않았다
- (2026-11-22 정정) "`quality` 가 전부 5" 는 `ds.quality`(열 번호)를 값으로 읽은 실수. 값은 `ds.qualitys`, 품질 컷은 데이터 jet 의 3.1% 를 뺀다

MOD SIM 검출기 점검 (단계 3a, SIM 파일 27/355, 2587771 jet, n_eff 742139): ✅ 결과는 [mod_sim_results.md](mod_sim_results.md).
- 같은 jet 의 SIM-reco/SIM-gen: R_L < 0.01 에서 0.520, 0.1–0.5 에서 1.377 → 관찰 1 (0.58) 은 주로 검출기 효과. data/SIM-reco 0.906 잔여 (charged 만이면 0.99)
- R_L ≈ 0.3 극대: gen 에는 없고 reco 중성 강입자 PFC 가 만든다 → 검출기 효과. 크기는 데이터가 더 큼 (미해명)
- half-rise R_L·pT: SIM-reco 2.93→4.39 GeV (데이터 2.94→4.57), 같은 jet 의 gen 2.35→2.14 → 검출기 효과
- SIM-gen / Pythia 8 (Pythia 6 Z2 vs 8): 작은 각도 1.24, 큰 각도 0.88
- k-factor·npv 재가중은 모든 비를 ≤ 0.008 바꾼다

입자 수준 보정 (단계 4 의 첫 부분, charged 입자 pT > 1 GeV): ✅ 결과는 [mod_unfolding_results.md](mod_unfolding_results.md).
- 방법: 입자 매칭(같은 전하, dR < 0.05, 가장 가까운 pT; CMS arXiv:2402.13864 규칙)으로 만든 쌍 단위 응답, (jet pT × R_L) 2D D'Agostini, 반복 n = 2 (연속 반복 p > 0.05 규칙). bin-by-bin 과 half-rise 가 0.06 GeV 안에서 일치
- 검증: SIM 반쪽 → 다른 반쪽 closure (무작위 분할 30회) 평균 편향 ≤ 0.2%. Pythia 8 모양으로 재가중한 가짜 데이터 stress test 편향은 R_L < 0.01 에서 1–3%, 그 밖에서 < 0.5% (체계 오차로 포함)
- **핵심: 보정 후 half-rise R_L·⟨pT⟩ = 2.84 / 2.79 / 2.75 / 2.47 GeV** (검출기 수준 3.55 → 4.92). 700–1000 / 375–450 비 0.868 ± 0.036 ± 0.036 (고정 R_L 이면 1.92, Pythia 6 0.917, Pythia 8 0.914) → 입자 수준에서 R_L·pT scaling 회복
- 데이터는 작은 각도에서 Pythia 6 Z2 와 맞고 Pythia 8.318 보다 17–21% 많다. 큰 각도(0.1–0.5)는 Pythia 6 보다 1.10–1.16 배 (보정 후에도 남음), Pythia 8 과는 0.97–0.98
- 체계 오차: prior(Pythia 6→8), stress-test 편향, 추적 효율 3%, JES ±3%, JER +10%, 응답 통계, 375 GeV 아래로 빠진 jet, 반복 수, 응답 모형(간이 검출기 모형, 아래 후속). 평가 못 함: 두 트랙 분리 오모델링(검출기 수준 data/SIM-reco 0.98–1.00 으로 간접 한정), 2011 고유 JES/JER 값

후속 ✅ [mod_unfolding_followups.md](mod_unfolding_followups.md):
- half-rise 비가 1 아래인 이유: 생성기 수준에서 **쿼크/글루온 비율 변화**가 전부 (글루온 jet half-rise ≈ 쿼크의 2배, 혼합 고정 시 비 1.019 / 1.007). 1 GeV 문턱은 ≤ 0.004. 데이터의 q/g 비율은 재지 않았으므로 데이터에는 추론
- arXiv:2201.07800: 수치 비공개 (arXiv 소스, HEPData, INSPIRE, 코드 저장소, Zenodo 확인), 디지타이즈하지 않음. 글로 적힌 R_L² 기울기(우리 2.0–2.1)와 ~10⁻² 전이만 일치 확인. 그들의 jet pT² 정규화는 R_L < 0.01 에 +23%
- 응답 모형 의존성: SIM 에서 잰 간이 검출기 모형(효율 vs pT·이웃 거리·밀도, 잔차, fake, 보정)을 Pythia 8 (Monash, CR off, 각 16 × 50k) 에 적용. 체계 오차 작은 각도 2.2–5.0%, half-rise 최대 0.11 GeV, 비 0.017 (응답 통계 잡음 ±0.015/±0.023 안 — 분해되지 않음) → **0.868 ± 0.036 ± 0.040**. 처음 8 + 4 run 에서는 CR off 가 비를 −0.105 ± 0.045 옮겼으나 통계 요동이었다 (2026-12-21, run 을 16 + 16 으로 늘려 확인). 고정 스케일 회복 유지(고정 각도 1.92 와 19σ 이상), 1 에서 2.5σ 아래이고 생성기(0.917/0.889)와 0.9σ 안. Pythia 8 대비 작은 각도 17–21% 는 pT 구간별 2.0–2.5σ. 간이 모형은 bin 단위로 GEANT4 와 최대 17–25% 달라 GEANT4 대체는 아니다

E3C/E2C 타당성 점검 ✅ [e3c_feasibility.md](e3c_feasibility.md) (α_s 추출 아님, 이론 예측 없음):
- 정의: CMS 2402.13864 TeX 의 "n³ entries, E_iE_jE_k/E³", R_L = 세 쌍 거리 최댓값. 일치 지표 항 포함 — E2C 와 달리 (i,i,j) 항이 bin 안에 들어간다. `jeteec.e3c`, 테스트 6개 (전체 113 passed)
- 섭동 영역(R_L 0.05–0.4, charged pT > 1 GeV, ΣpT 정규화): 검출기 보정 E2C shape 12–30% → 비율 1.4–1.9%. **응답 모형 의존성 2.7–4.9% → ≤ 0.3%** (0.01–0.05 에서는 1.1–4.1% → 0.3–0.7%). 강입자화 20–23% → 1–2%
- 다만 α_s 를 담는 **기울기** d(E3C/E2C)/d ln R_L 은 검출기 보정이 기울기의 11–25%, 그 생성기 의존성이 0.7–3.1%, 강입자화가 bin 당 최대 15%
- jet pT 정규화(CMS 방식)로 하면 검출기 보정 9–15%, 응답 의존 2–3% → charged 측정에는 ΣpT 정규화가 유리. 이론이 그 정규화·track 으로 계산 가능한지가 교수님과 상의할 점
- 생성기: 기울기가 pT 와 함께 감소, 쿼크·글루온 jet 각각 안에서 15–16% (1-loop running 8.5% 보다 큼, 정성적 일치만). 데이터 최고 pT bin 기울기 0.206 ± 0.005 vs SIM-reco 0.186 (통계만, 추적 필요) → 18 파일에서 0.192 ± 0.002 (해소, 아래)
- 공개 EEC 라이브러리(pkomiske `eec` 0.2.0, Cython 재생성 후 빌드)와 교차 검증: N = 2, 3 모두 jet 단위 ≤ 7e-15, 합 ≤ 1.1e-13 로 일치. contact 항이 섭동 영역 비율의 25–45%, 빼면 기울기 25–36% 변화 → 이론 규약 일치 필수
- 통계 오차를 event 단위 bootstrap 으로 재계산 (기본값으로 변경): jet 단위와 오차 비 0.995 ± 0.007 (96 항목, 200 replica) → 같은 event 두 jet 의 상관은 무시 가능. 독립 Pythia 8 run 12개의 퍼짐으로 오차 검증 χ²/ndf 77/80. 이전의 "기울기 오차 최대 2배 과소평가" 우려는 철회 (2.4σ 는 4 bin 중 하나, 우연 확률 약 4%)
- **2D unfolding (E2C·E3C 각각, triplet 응답 새로 구현) 과 기울기 closure** ✅: SIM split closure 기울기 편향 < 0.0003 (< 0.2%). 다른 생성기 응답으로는 0.7–3.6% 남고 반복 수로 줄지 않음 → prior 가 아니라 응답의 생성기 의존성. 데이터 unfolded 기울기 0.1976 / 0.1857 / 0.1723 / 0.1745 (± 통계 0.001–0.005 ± 계통 0.003–0.006), bin-by-bin 과 0.0011 안에서 일치. 700–1000 GeV 는 Pythia 6 보다 0.024 높음 (3.0σ, 추적·JES·prior 계통 미포함)
- **unfolded 비율·기울기 계통 오차** ✅ (E2C 와 같은 출처·크기를 E2C·E3C 에 함께, dense-core 추적 변형 추가): 비율 값 0.2–0.3% (같은 출처로 E2C shape 1.9–2.5%). 기울기 0.1976 ± 0.0009 ± 0.0054 / 0.1857 ± 0.0015 ± 0.0043 / 0.1723 ± 0.0024 ± 0.0053 / 0.1745 ± 0.0052 ± 0.0077 (2.4–3.4%, 최고 bin 5.4%). 지배 항은 응답 모형, 다음 JES. Pythia 6 과 처음 세 bin 일치, 700–1000 은 2.5σ (3 파일; 18 파일에서 1.1σ). Pythia 8 은 처음 세 bin 에서 2.0–2.4σ 높음. prior 를 Pythia 8 원 truth 로 쓰면 첫 bin −0.011 이지만 jet pT 스펙트럼(300 GeV 생성 컷) 효과라 E2C 와 같은 정의(R_L 모양만)로 함
- 판단: 비율 값·기울기 모두 bin-by-bin 보정으로 충분 (2D unfolding 과 일치). 남은 것: 응답 모형 항 축소(다른 생성기), jet pT 스펙트럼 prior, 2011 고유 JES/JER
- **데이터 18 파일 전부** ✅ (2026-12-24, §6c, 1690984 jet): 3 파일 수치를 먼저 비트 단위로 재현. unfolded 기울기 0.1962 ± 0.0004 ± 0.0052 / 0.1877 ± 0.0005 ± 0.0037 / 0.1749 ± 0.0013 ± 0.0054 / 0.1581 ± 0.0026 ± 0.0064. **700–1000 GeV 의 Pythia 6 대비 2.5σ 는 1.1σ 로 사라짐.** 파일 0–2 와 3–17 이 그 bin 에서 2.9σ 차이 (공유 bootstrap, 4 bin χ² 11.0/4, 파일별 χ² 20.3/17, run 범위 동일) → 통계 요동이 가설. 데이터 통계는 더 이상 한계가 아니고 (기울기의 0.2–1.6%) 응답 모형이 계통 분산의 66–85%. E2C half-rise 비(700–1000/375–450)도 18 파일로 재계산: 0.887 ± 0.017 ± 0.024 (3 파일 0.868 ± 0.054, 1 아래 3.8σ; followups §3)
- **α_s 민감도, Pythia 8 템플릿** ✅ (§9): `TimeShower:alphaSvalue` (기본 0.1365, Monash 2013) × 0.8–1.2, 각 8 × 50k. d ln 기울기 / d ln α = 0.82–0.84 (선형). 데이터 유효값 0.1270 ± 0.0040 (3.2%, bin 별 2.6–5.7%) — **생성기 매개변수이지 α_s(m_Z) 가 아님**. 민감도의 약 3/4 은 강입자화 전(parton 수준)에 이미 있음 (비 0.76 ± 0.07). 비율 값은 약 0.133 을 가리켜 Pythia 8 이 값과 기울기를 한 결합상수로 맞추지 못함
- **보완 세 가지** ✅ (2026-12-24, [e3c_followups.md](e3c_followups.md); 범위와 판정 기준은 결과를 보기 전에 정함)
  - fit 범위 10개: "Pythia 8 이 데이터보다 높다" 는 9개에서 유지. **"Pythia 6 이 맞다" 는 아래쪽 끝을 0.063 이상으로 올리고 위쪽을 0.38 에 두면 깨짐** (최대 2.9σ). 위쪽을 CMS 방식(0.288)으로 낮추면 유지. 결합상수는 범위에 따라 0.1215–0.1301, 이동은 모두 1σ 이내
  - 값–기울기 결합상수 차이 0.0062 ± 0.0034 (1.8σ): 정한 기준(2σ)에 못 미침. 단 첫 bin 만 2.9σ, bin 간 상관 처리에 따라 달라짐. 값의 결합상수 의존성은 거의 전부 contact 항에서 옴. **Pythia 6 은 기울기는 맞지만 값은 2.2–2.3% 높음 (6.5–7.7σ)**
  - q/g: |η| < 0.5 와 1.0–1.9 의 쿼크 비율 차이 약 0.2. 응답 모형용 Pythia 8 을 8+4 → 24+24 회로 늘린 뒤(규칙은 실행 전 고정) 기울기 차이 **+0.0145 ± 0.0047 (3.1σ)**, 조성 예상 +0.022 / +0.019 와 2σ 안에서 일치. 증거는 대부분 첫 pT bin 에서 옴 (나머지 세 bin 은 1.2σ)
- **jet pT → ΣpT 정규화 환산** (2026-12-25, [e3c_followups.md](e3c_followups.md) D): 환산이 기울기를 약 80%, 모양만으로도 24% 키움. 첫 판정은 통계 부족으로 미결. 새 Pythia 8 62 run 으로 미리 정한 기준에 따라 재판정 (D7): **오차항을 붙이면 사용 가능**. 450 GeV 이상 가중 평균에서 Pythia 6–8 차이는 보이지 않고 95% 상한 1.0–1.8% (목표 2.6%). 결합상수 편향은 측정 오차 0.0040 보다 작음. **Herwig 7 (cluster hadronisation, 48 run, D9): 공식 판정은 미결.** 크기 포함은 약 2% 어긋남 (상한 3.0–3.5%; jet 별 ΣpT/pT 비율의 퍼짐이 Herwig 에서 더 큼). 모양만은 차이 안 보임 (상한 1.4–2.0%, 네 경우 중 셋 통과). 쓴다면 모양만 + 오차항 약 2%
- **jet 별 ΣpT/pT_jet 퍼짐, 데이터** (2026-12-27, [e3c_followups.md](e3c_followups.md) E): 크기 2% 차이를 데이터로 가리려 함 → **못 가림**. 정한 기준으로는 전체 분포를 설명하는 생성기가 없고 Herwig 가 불리. 하지만 사후 점검에서 이 결과는 분포의 양 끝에서 오고 (f > 0.9 는 세 생성기 모두 안 맞음), 가운데(0.2–0.88)만 보면 Herwig 가 가장 잘 맞음. unfolding 은 계통 오차 약 3% 라 구분 불가. 환산 권고(모양만 + 약 2%)는 그대로.
- **f > 0.9 의 데이터–SIM 차이** (2026-12-27, 같은 문서 F): 주원인은 jet 보정 계수(JEC). 데이터가 SIM 보다 1.2–1.6% 큼. 보정 전에는 f > 0.92 비율이 0.94–1.04 로 맞고 보정 후 0.55. JEC 가 같은 |η| < 0.25 에서는 0.91. 데이터 JEC 를 SIM 에 넣으면 0.80–0.84 (나머지는 미설명). pileup 과 jet 품질 선택은 원인이 아님. Pythia 6/8 은 전체 분포와 맞게 되지만 생성기 구분은 여전히 안 됨
- **JEC 차이의 기울기 영향** (2026-12-27, 같은 문서 G): 무시 가능. 현실적 경우 +0.12% (합산), 데이터의 추가 보정이 전부 틀린 최악의 경우도 bin 별 최대 0.9% 로 기존 계통 오차(2.0–4.0%) 안. 새 오차항 불필요

- **α_s(m_Z) 시험 추출** (2026-12-28, [alphas_extraction.md](alphas_extraction.md)): **값 없음, 눈가림 유지**. NLL 재합산을 논문 식으로 직접 구현해 검증 통과. 그러나 생성기 parton 수준의 모양 기울기가 NLL 보다 Pythia 8 +43%, Herwig 7 +10% 로 미리 정한 기준(17%)을 넘고, 다른 방법 세 가지도 실패. 측정값은 모양과 공분산 표로 정리됨 (모양 기울기 상대 오차 2–4%). 1 GeV 문턱의 영향은 +1.2–1.3% 로 작음

다음 할 일 (E3C): 제트 경계 matching 이나 NNLL 이 있는 계산. 이론 예측 조건 상의 (7 TeV, R = 0.5, charged, ΣpT 정규화, contact 항, pT 구간; 근거: 기울기 2–4% ≈ 생성기 결합상수 약 3%). 응답 모형 항 축소 (Herwig/Sherpa + 간이 모형). 다른 샤워·tune 의 α_s 템플릿.

다음 할 일: 데이터에서 q/g 비율을 재는 방법(예: 전방/중앙 jet 비교) 또는 q/g 분리 관측량. Herwig 등 다른 생성기 + 간이 모형으로 응답 envelope 넓히기. jet pT 스펙트럼까지 unfolding 해서 jet 당 절대 정규화. 큰 각도 data/Pythia 6 잔여(1.10–1.16)의 원인.

판단 근거와 진행 기록은 Notion 연구 허브에 남긴다 ([WORKFLOW.md](WORKFLOW.md) §4).
이 문서는 "무엇을, 어떤 순서로, 무엇이 되면 끝인가" 만 적는다.

---

## A. 먼저 보완할 부분 (실데이터 전에)

실데이터로 넘어가면 버그의 원인이 코드인지 데이터인지 구분하기 어려워진다.
아래는 지금 고치는 편이 훨씬 싸다.

| # | 문제 | 왜 중요한가 | 완료 기준 |
|---|---|---|---|
| A1 | **자동 테스트가 없다** (`tests/` 없음) | EEC 정규화 = 1, fastjet 필드 함정 가드 같은 핵심 불변량이 스크립트 출력으로만 확인된다. 깨져도 아무도 모른다 | `pytest` 로 정규화, `four()` 가드, ΔR wrap, 빈 입력 에러를 검사. toy 생성기 기반이라 수 초 안에 끝남 |
| A2 | **CI 가 없다** | A1 을 사람이 기억해서 돌려야 한다 | GitHub Actions 에서 push 마다 `pytest` + `tier_analyses.py` 소규모 실행 |
| A3 | **`environment.lock.yml` 이 없다** | 재현성 규칙(README)에 커밋하라고 적혀 있지만 실제로는 없다. fastjet/awkward 버전 차이는 결과를 조용히 바꿀 수 있다 | 실제 사용 환경에서 export 후 커밋 |
| A4 | **Pythia 검증 결과가 기록돼 있지 않다** | README 의 "Quick start 1번은 반드시 통과" 가 아직 증명되지 않았다. 모든 수치가 toy 출신 | `validate_eec_pythia.py` 실행 결과(정규화, ⟨n_const⟩, EEC 그림)를 seed 와 함께 `docs/` 에 기록, `data/README.md` sample register 에 등록 |
| A5 | **`eec()` 가 통계 오차를 반환하지 않는다** | 오차 없는 EEC 는 데이터·이론과 비교할 수 없다. 같은 jet 안의 쌍은 서로 상관되므로 단순 √N 은 틀린다 | jet 단위 bootstrap 또는 jet별 히스토그램의 분산으로 오차 계산 |
| A6 | **EEC 가 jet pT 구간별로 나뉘지 않는다** | 이 프로젝트의 핵심 물리(turnover 위치가 Λ_QCD/pT 로 움직임)는 pT 구간별 EEC 가 있어야 보인다. 지금은 모든 jet 평균 하나 | `eec()` 에 pT bin 인자 추가, `R_L·pT` 로 그렸을 때 turnover 가 겹치는지 확인 |
| A7 | **정규화 규약이 문헌과 다르다** | 여기서는 `Σ pT_const` 로 나누고 CMS ([arXiv:2402.13864](https://arxiv.org/abs/2402.13864)) 는 jet pT 기준이다. 숫자를 직접 비교하면 어긋난다 | 두 규약을 옵션으로 제공하고, 비교 시 어느 쪽을 썼는지 명시 |
| A8 | **쌍 계산이 O(N²) 메모리** | `ak.argcombinations` 는 모든 쌍을 메모리에 만든다. 고 pT jet(수십~100 개 constituent) × 수백만 jet 이면 터진다. `numba` 는 환경에 있지만 쓰이지 않는다 | 파일 단위 chunk 처리 + 필요 시 numba 루프로 히스토그램에 직접 누적 |

권장 순서: **A1 → A4 → A5/A6 → A2/A3 → A7/A8.**
A1 이 있어야 A5~A8 을 고칠 때 기존 결과가 깨지지 않았음을 보장할 수 있다.

---

## B. 다음 단계 (단계별)

각 단계는 이전 단계가 known-good 일 때만 시작한다.

### 단계 1 — Pythia 로 물리 기준선 만들기
- A4 완료. Pythia truth 에서 pT 구간별 EEC 를 그리고 세 영역(free hadron / turnover / scaling)이 보이는지 확인
- 강입자화 on/off (`HadronLevel:all = off`) 비교 → turnover 가 강입자화에서 온다는 것을 직접 확인
- 쿼크 jet vs 글루온 jet EEC 비교 (Pythia 파톤 정보로 태깅)
- **완료 기준:** turnover 위치가 대략 1/pT 로 움직이는 그림 1장

### 단계 2 — 첫 실데이터: NanoAOD (constituent 불필요)
- CMS 2016 NanoAOD 한 run 으로 inclusive jet 스펙트럼, R₃₂
- 여기서 배우는 것: golden JSON(lumi mask), trigger 선택과 turn-on, JEC 가 이미 적용됐는지 확인
- 첫 샘플을 `data/README.md` sample register 에 record ID 와 함께 등록
- **완료 기준:** toy 에서 돌린 NanoAOD 분석과 같은 코드가 실데이터에서 돌아간다

### 단계 3 — 첫 실데이터 EEC
두 경로 중 하나를 고른다 (결정 기록을 Notion 에 남길 것).

- **경로 (a) CMS 2011A MOD 데이터셋 — 존재와 공개 여부 확인됨 (2026-11-05).**
  CMS 2011A Jet primary dataset 의 AOD 를 MIT 그룹이 PFCandidate 포함 HDF5 로 재처리한 공개본.
  `energyflow` 로 CMSSW 없이 읽는다.

  | 항목 | 내용 | 확인 경로 |
  |---|---|---|
  | 데이터 | Zenodo [10.5281/zenodo.3340205](https://doi.org/10.5281/zenodo.3340205), CC BY 4.0, 2019-08 공개 | 웹 검색 |
  | 내용 | 1,785,625 jets, Jet300 trigger, 이벤트의 leading 2 jet, **anti-kT R = 0.5**, 보정 후 **pT > 375 GeV**, PFCandidate 포함 | 웹 검색 |
  | MC | Pythia 6 + CMS 검출기 시뮬레이션(SIM)과 generator-level(GEN), 생성 pT 구간 8개 (170 GeV ~ ∞) | `energyflow` 소스 |
  | 로더 | `energyflow` 1.4.0 `energyflow.datasets.mod.load(collection="CMS2011AJets", dataset="cms")` | `energyflow` 소스 |
  | 파일 | 로더 기준 18개, 파일당 약 111 MB → 전체 약 2 GB | 로더 소스 + 웹 검색 (파일 수 미검증) |

  ✅ **2026-11-05 다운로드하고 열어 봄** (파일 3개, md5 검사 통과). 열 이름과 PFC 열 순서
  `(pt, y, phi, m, pid, vertex)` 가 코드 가정과 같았고, 파일당 jet 100000개, 이벤트당 jet 1~2개.
  18개 전부 받았을 때의 파일 수는 아직 확인하지 않았다.

  분석상 주의:
  - **R = 0.5, pT > 375 GeV 로 고정**이다. 지금 Pythia 기준선(R = 0.4, pT 100–500)과 겹치지 않는다.
    데이터와 비교할 Pythia 기준선을 같은 조건으로 다시 만들어야 한다.
  - Run 1 (7 TeV) 데이터다. CMS αs 측정(Run 2, 13 TeV)과 직접 비교 대상이 아니다.
  - SIM/GEN 쌍이 함께 있으므로 **검출기 보정(unfolding) 연습까지 이 데이터셋 하나로** 가능하다.
- **경로 (b) MiniAOD → PFNano (CMSSW Docker 1회).** Run 2, 높은 통계, CMS αs 측정과 같은 조건.
  작업량은 크지만 최종 목적지.

**완료 기준:** 실데이터 EEC 정규화 = 1, 그리고 공개된 결과(경로 a: 2201.07800, 경로 b: HEPData)와 형태 비교
(2026-11-05: 정규화 = 1 은 충족. 2026-12: 2201.07800 은 unfolding 되지 않은 검출기 수준 결과이고 수치가 공개되지 않아서, 같은 선택의 우리 곡선과 본문에 글로 적힌 특징만 비교했다 — [mod_unfolding_followups.md](mod_unfolding_followups.md). 이전 판의 "그쪽은 unfolding 된 결과" 는 틀린 기재였다.)

### 단계 4 — 측정다운 측정
- ~~검출기 효과 보정: Pythia + 검출기 시뮬레이션(또는 공개 MC)으로 unfolding~~ ✅ MOD SIM (Pythia 6) 으로 charged EEC, [mod_unfolding_results.md](mod_unfolding_results.md)
- 체계 오차: JES/JER, 트래킹 효율(charged-only EEC) ✅ (크기는 2011 고유값 아님). pileup 변동 미평가
- E3C/E2C 비율로 αs 추출 시도 (CMS 결과 재현이 목표)
  - 타당성 점검 ✅ [e3c_feasibility.md](e3c_feasibility.md): 비율이 응답 모형 의존성을 2.7–4.9% → ≤ 0.3% 로 줄임. 이론 예측과 unfolding 이 남음

### 단계 5 — 딥러닝
- 먼저 NanoAOD jet-level feature 로 quark/gluon 분류 (워크플로우 연습)
- 그다음 constituent 기반 EFN/PFN (`energyflow`), 입력에 EEC 를 넣었을 때와 비교

---

## C. 바로 다음 한 주에 할 일

1. ~~`tests/test_eec.py`, `tests/test_jets.py` 작성 (A1)~~ ✅
2. ~~`validate_eec_pythia.py` 실행하고 결과 기록 (A4)~~ ✅
3. ~~CMS 2011A MOD 데이터셋 접근 가능 여부 확인 (단계 3a)~~ ✅ 공개 확인
4. ~~MOD 파일 받아 첫 실데이터 EEC~~ ✅ 파일 3개, [mod_data_results.md](mod_data_results.md)
5. ~~MOD SIM 샘플로 같은 분석 (검출기 효과 분리)~~ ✅ 파일 27개, [mod_sim_results.md](mod_sim_results.md)
6. ~~SIM reco/gen 쌍으로 unfolding~~ ✅ charged pT > 1 GeV, [mod_unfolding_results.md](mod_unfolding_results.md)
