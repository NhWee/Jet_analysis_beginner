# 따라 하기 가이드 — 설치부터 Pythia 검증, 실데이터까지

*[English version: GUIDE.en.md](GUIDE.en.md)*

이 문서만 보고 처음 보는 사람이 **같은 숫자와 같은 그림**을 재현할 수 있게 쓴 안내서다.
명령마다 세 가지를 적었다.

- **무엇을 하나**: 스크립트 안에서 실제로 일어나는 과정
- **출력 읽는 법**: 실제로 돌렸을 때 나온 출력과 각 줄의 의미
- **통과 기준**: 무엇이 나와야 다음 단계로 가도 되는가

아래 출력은 모두 2026-11-05 에 **새로 clone 한 저장소 + 빈 가상환경**에서 실제로 돌린 결과를
그대로 옮긴 것이다. seed 가 같으면 숫자가 소수점까지 같아야 한다. 다르면 무언가 바뀐 것이다.

> 물리 배경(jet, EEC, 데이터 티어)은 [README](../README.md) 에, 결과 수치의 정본은
> [tier_analyses_results.md](tier_analyses_results.md) 와
> [pythia_validation_results.md](pythia_validation_results.md) 에 있다.

---

## 전체 흐름

```mermaid
flowchart LR
    S0["0. 설치"] --> S1["1. 테스트<br/>(1초)"]
    S1 --> S2["2. jet 눈으로 보기<br/>노트북"]
    S2 --> S3["3. 데이터 티어 비교<br/>tier_demo"]
    S3 --> S4["4. 티어별 분석<br/>tier_analyses"]
    S4 --> S5["5. Pythia 검증<br/>R=0.4"]
    S5 --> S6["6. MOD 조건 기준선<br/>R=0.5"]
    S6 --> S7["7. 실데이터 EEC<br/>CMS 2011A"]
    S7 --> S8["8. 검출기 보정<br/>SIM + unfolding"]
```

1–4 단계는 **흉내낸 데이터(toy)** 로 코드와 개념을 익히는 단계다. 5–6 단계는 **진짜 물리
모델(Pythia 8)** 로 파이프라인이 맞는지 증명한다. 7 단계에서 처음으로 **실제 충돌 데이터**를
쓰고, 8 단계에서 검출기 효과를 보정해 입자 수준 결과를 만든다. 앞 단계가 통과하지 않으면 다음 단계의 이상한 결과가 코드 탓인지 데이터 탓인지
구분할 수 없으므로 **순서를 건너뛰지 않는다.**

| 단계 | 명령 | 시간 (1코어) | 네트워크 |
|---|---|---|---|
| 0 | `pip install -r requirements.txt` | 20초 | PyPI |
| 1 | `python -m pytest -q tests` | 2초 | 불필요 |
| 2 | `make_sample.py` → 노트북 | 1초 + 노트북 3초 | 불필요 |
| 3 | `tier_demo.py` | 2초 | 불필요 |
| 4 | `tier_analyses.py` | 6초 | 불필요 |
| 5 | `validate_eec_pythia.py` | 15초 (2k) ~ 2분 (10k + 비교) | 불필요 |
| 6 | `validate_eec_pythia.py --preset mod2011` | 6분 | 불필요 |
| 7 | `analyze_mod.py` | 파일당 다운로드 약 45초 + 분석 약 1분 | **zenodo.org** |
| 8 | `download_mod.py` → `validate_eec_pythia.py` ×4 → `unfold_mod.py` | 다운로드 약 22분 (6 GB) + Pythia 20분 + 처리 약 25분 (2코어) | **zenodo.org** |

---

## 0. 설치

### 방법 A — pip (검증됨, 가장 간단)

Python 3.13 에서 확인했다.

```bash
git clone https://github.com/NhWee/Jet_analysis_beginner.git
```

```bash
cd Jet_analysis_beginner
```

```bash
python -m venv .venv
```

```bash
source .venv/bin/activate
```

Windows PowerShell 에서는 `.venv\Scripts\Activate.ps1` 이다.

```bash
pip install -r requirements.txt
```

**무엇을 하나.** `requirements.txt` 에 적힌 정확한 버전을 설치한다. 버전을 고정하는 이유는
fastjet 이나 awkward 버전이 바뀌면 결과가 **오류 없이 조용히** 달라질 수 있기 때문이다.

| 패키지 | 이 프로젝트에서 하는 일 |
|---|---|
| `numpy`, `scipy` | 수치 계산 |
| `awkward` | 이벤트마다 입자 수가 다른 "들쭉날쭉한" 배열 |
| `vector` | 4-벡터 (pT, η, φ, 질량) 연산 |
| `fastjet` | jet 클러스터링 (anti-kT) |
| `uproot` | ROOT 파일 읽기/쓰기, ROOT 설치 없이 |
| `matplotlib`, `mplhep` | 그림, 실험 스타일 |
| `pythia8mc` | Pythia 8 이벤트 생성기 (PyPI 판) |
| `energyflow`, `h5py` | CMS 2011A MOD 데이터 읽기 |
| `pytest` | 테스트 |

**확인:**

```bash
python -c "import awkward, fastjet, vector, uproot, energyflow, pythia8mc; print('ok')"
```

`ok` 가 나오면 된다.

### 방법 B — conda (전체 환경: PyTorch, coffea, JupyterLab 포함)

```bash
mamba env create -f environment.yml
```

```bash
conda activate jet-eec
```

**버전까지 똑같이 맞추려면** (linux-64 전용) `environment.yml` 대신 `environment.lock.yml` 을 쓴다:

```bash
mamba env create -f environment.lock.yml
```

**확인:**

```bash
python -c "import awkward, fastjet, vector, uproot, energyflow, pythia8mc, torch, coffea; print('ok')"
```

**검증.** 2026-11-05 에 micromamba 2.10.0 으로 `environment.yml` 을 만들고 1–6단계를
돌렸다. 테스트, 모든 스크립트, 노트북이 통과했고, `tier_analyses.py` 와 Pythia 검증 출력은
pip 경로와 **diff 상 완전히 같았다** (2000 이벤트, 10000 이벤트 + hadronisation 비교, `--preset mod2011` 40000 이벤트 모두. 2000 이벤트 실행은 `environment.lock.yml` 로 새로 만든 환경에서도 같다).

검증하면서 고친 것 두 가지 (같은 함정에 빠지지 않도록 적어 둔다):

- **Python 3.13 을 쓴다.** 3.11 에서는 `energyflow` 가 끌어오는 `wasserstein` 의 미리 빌드된
  wheel 이 numpy < 2 를 요구한다. 그래서 pip 단계가 conda 의 numpy 를 1.26 으로 내리고
  `import pandas` 가 깨진다. 환경 생성 자체는 오류 없이 "성공"으로 끝나서 쓰기 전까지 모른다.
- **Pythia 는 conda-forge 가 아니라 PyPI 의 `pythia8mc` 를 쓴다.** conda-forge 판(8.312)은 PyPI 판
  (8.318)과 버전이 달라서 같은 seed 로도 다른 이벤트를 만든다 (2000 이벤트에서 jet 1828 vs
  1785). 그러면 아래 재현 확인표의 숫자가 맞지 않는다.

`conda activate jet-eec` 를 빠뜨리지 말 것. 활성화하지 않고 경로만 잡으면 패키지가 쓰는 환경
변수가 설정되지 않는다.

### 방법 C — Docker

```bash
docker build -t jet-eec .
```

```bash
docker run -it --rm -p 8888:8888 -v "$PWD":/work jet-eec
```

---

## 1. 테스트 — 코드가 망가지지 않았나

```bash
python -m pytest -q tests
```

**무엇을 하나.** 32개의 작은 검사를 돌린다. 데이터나 Pythia 없이 toy 생성기와 손으로 만든
입자 몇 개만 쓴다. 이 프로젝트에서 "절대 깨지면 안 되는 성질"을 지킨다.

| 파일 | 검사하는 것 |
|---|---|
| `tests/test_eec.py` | EEC 가중치 합 = 정확히 1, 손으로 계산한 2입자 jet 값, φ 가 ±π 를 넘을 때의 각도 계산, 나눠 계산해도 결과 동일, 통계 오차 정의, pT 구간 나누기, jet 가중치 |
| `tests/test_jets.py` | **fastjet 함정 재발 방지**: 메모리에 연속이 아닌 배열(재선택한 constituent)을 다시 클러스터링해도 closure 가 맞아야 함, 추가 필드는 jet 을 바꾸지 않고 constituent 까지 전달됨, constituent 합 = jet, pT 순서, 컷 적용, 가장 센 N개 jet 선택 |
| `tests/test_mod.py` | MOD 형식 입자 → 파이프라인 형식 변환: pileup 제거(CHS), charged 선택, pid 로 입자 빼기, rapidity → pseudorapidity |

**출력:**

```
................................                                         [100%]
32 passed in 2.43s
```

**통과 기준:** `32 passed`. 하나라도 `F` 가 나오면 **다음 단계로 가지 않는다.**

---

## 2. jet 을 눈으로 보기 — 연습용 ROOT 파일과 노트북

### 2-1. 연습용 파일 만들기

```bash
python src/make_sample.py
```

**무엇을 하나.** `src/toy_generator.py` 로 이벤트 200개를 만들어 실제 실험 데이터와 같은
형식(이벤트마다 입자 목록이 든 ROOT TTree)으로 저장한다. **실제 충돌 데이터가 아니다.**

**출력:**

```
이벤트 200개 생성 중 (seed=12345) ...
저장: data/raw/sample_events.root  (356 kB)
이벤트당 평균 입자 수: 77
```

### 2-2. 파일 안 들여다보기

```bash
python src/inspect_file.py data/raw/sample_events.root --grep pt
```

**무엇을 하나.** ROOT 파일에 어떤 변수(branch)가 있는지 보여준다. 실험마다, 릴리스마다 변수
이름이 다르므로 **새 데이터를 받으면 분석 전에 항상 이것부터** 돌린다. URL 도 직접 연다.

**출력:**

```
=== TTree: Events;1 ===
  이벤트 수: 200
  'pt' 를 포함하는 변수: 1개

    Particle_pt  std::vector<double>
```

`std::vector<double>` 는 "이벤트마다 길이가 다른 숫자 목록"이라는 뜻이다.

### 2-3. 노트북

```bash
pip install jupyterlab
```

```bash
jupyter lab notebooks/01_what_is_a_jet.ipynb
```

**무엇을 하나.** 한 이벤트의 입자를 η–φ 평면에 찍어 **뭉쳐 있는 것**을 눈으로 보고, 그것을
anti-kT 알고리즘으로 찾아내 jet 을 만든 다음, jet 하나를 열어 constituent 를 확인한다.
`make_sample.py` 를 먼저 돌려야 한다. 처음부터 끝까지 오류 없이 실행되는 것을 확인했다.

---

## 3. 데이터 티어 비교 — "어떤 데이터가 필요한가"

```bash
python src/tier_demo.py --n-events 400 --seed 12345
```

**무엇을 하나.**

1. 같은 toy 이벤트를 CMS 데이터 형식 셋을 흉내낸 ROOT 파일 셋으로 저장한다
   (`data/interim/tier_demo/`).
   - NanoAOD: jet 4-벡터만
   - PFNano: + jet 안의 입자
   - AOD: 이벤트의 모든 입자, jet 은 없음 — 직접 클러스터링
2. 각 파일로 분석 5가지를 시도해서 **무엇이 되고 무엇이 안 되는지** 표로 보여준다.

같은 이벤트인데 저장된 정보만 다르다. 그래서 정보가 줄면 무엇을 잃는지가 구체적으로 보인다.

**출력 (일부):**

```
Capability matrix
                            NanoAOD     PFNano      AOD
  Jet pT spectrum           YES         YES         YES
  Dijet mass                YES         YES         YES
  Constituent multiplicity  NO          YES         YES
  EEC                       NO          YES         YES
  Recluster at R=0.8        NO          NO          YES
```

**읽는 법.** 이 프로젝트의 목표인 EEC 는 **jet 안의 입자가 있어야** 계산된다. 그래서
NanoAOD 로는 불가능하다. 다른 반경(R=0.8)으로 다시 묶으려면 jet 밖의 입자까지 필요하다.
그래서 PFNano 로도 안 되고 AOD(또는 MiniAOD)가 필요하다.

---

## 4. 티어별 분석 — 각 형식으로 할 수 있는 실제 분석

```bash
python src/tier_analyses.py --n-events 2000 --seed 12345
```

**무엇을 하나.** toy 이벤트 2000개를 만들고, 각 티어가 허용하는 분석을 하나씩 끝까지 돌린다.

| 티어 | 스크립트가 하는 일 |
|---|---|
| NanoAOD | jet pT 스펙트럼에 거듭제곱 함수를 fit, 두 jet 의 rapidity 차이로 χ 분포, 3-jet/2-jet 비율 R₃₂ |
| PFNano | 파편화 함수 D(z), constituent 수, girth, pTD, **EEC** |
| MiniAOD | `compress()`: pT 0.3 GeV 문턱 + 각도를 10⁻³ 단위로 반올림 (MiniAOD 압축 흉내). R = 0.2–1.0 스캔, trimming(작은 subjet 제거), charged 입자만으로 EEC |
| AOD | `apply_tracking()`: charged 입자를 5–10% 버리거나(추적 효율) 각도를 2 mrad 흔들어(분해능) EEC 가 얼마나 변하는지 → 체계 오차 |

**출력 (일부):**

```
=== NanoAOD :: jet kinematics only ===
  jets                    : 3237
  spectrum index n        : 4.85   (dN/dpT ~ pT^-n; input was 5.0)
  R32 = N3/N2             : 0.151   (alpha_s-sensitive in real data)

=== PFNano :: jets + in-jet constituents ===
  <n_constituents>        : 14.8
  EEC normalisation       : 1.000000  (must be 1.0)
```

**읽는 법.**
- `spectrum index n = 4.85 (input was 5.0)`: 생성할 때 5.0 을 넣었는데 4.85 가 나왔다. 버그가
  아니다. jet 은 재구성된 것이라 pT 문턱 근처에서 넘나들고(migration) 검출 범위 컷이 모양을
  깎는다. 실데이터에서는 unfolding 이 이것을 보정한다.
- `EEC normalisation : 1.000000`: **가장 중요한 숫자.** 아래 5단계 설명 참고.

**통과 기준:** 숫자가 [tier_analyses_results.md](tier_analyses_results.md) 와 소수점까지 같다.
그림은 `results/figures/tier_*.png` 에 다시 쓰인다.

---

## 5. Pythia 검증 — 파이프라인이 옳은가 (실데이터 전 필수)

```bash
python src/validate_eec_pythia.py --n-events 2000 --seed 12345
```

여기서부터는 toy 가 아니라 **Pythia 8** 이다. 실제 QCD 행렬 원소, 파톤 샤워, 강입자화 모델을
가진 생성기라서 처음으로 물리적으로 의미 있는 모양이 나온다.

### 스크립트 안에서 일어나는 일

```mermaid
flowchart TD
    A["[1] Pythia 8 이벤트 생성<br/>HardQCD, 13 TeV, pTHat > 100 GeV"]
    B["최종 상태 입자만 남김<br/>보이는 입자, |η| < 4, pT > 0.2 GeV"]
    C["[2] clusterable(): 메모리에 연속인 복사본 (ak.to_packed)<br/>(fastjet 함정 방지)"]
    D["fastjet anti-kT R = 0.4<br/>jet pT > 100 GeV, |η| < 2"]
    E["[3] jet 마다 모든 입자 쌍 (i, j)<br/>ΔR = √(Δη² + Δφ²)<br/>가중치 = pT_i · pT_j / (Σ pT)²"]
    F["정규화 검사: jet 마다 가중치 합 = 1 ?"]
    G["ΔR 을 log 간격 50개 bin 에 가중치로 채움<br/>jet 별 히스토그램의 평균 = EEC<br/>jet 별 히스토그램의 표준오차 = 오차"]
    H["[4] jet pT 구간별로 반복<br/>R_L 과 R_L·pT 두 축으로 그림"]
    A --> B --> C --> D --> E --> F --> G --> H
```

**각 단계가 왜 그렇게 되어 있나.**

- **`clusterable()` 로 배열을 다시 포장하는 이유.** fastjet 3.5.1.4 이하는 sublist 가 메모리에
  연속으로 놓이지 않은 배열(fastjet 이 돌려준 constituent 를 고르거나 재배열한 것)을 잘못 읽어
  **오류 없이 틀린 jet** 을 낸다. 처음엔 `charge` 같은 추가 필드 탓으로 알고 `four()` 로 필드를
  줄였는데, 실제로는 다시 묶으면서 연속 복사본이 생겨서 고쳐진 것이었다 (README "Known trap").
  지금은 `jeteec.jets` 의 모든 fastjet 호출이 `ak.to_packed` 를 거치고, 추가 필드는 그대로
  constituent 까지 전달된다. `tests/test_jets.py` 가 재발을 막는다.
- **정규화가 정확히 1 인 이유.** 자기 자신과의 쌍(i = j)까지 포함해 모든 쌍을 더하면
  (Σ pTᵢ)² / (Σ pTₖ)² = 1 이다. 물리와 무관한 산수다. 그래서 1 이 아니면 **물리를 보기 전에**
  입자 목록이나 가중치가 틀렸다는 뜻이다.
- **오차를 jet 단위로 계산하는 이유.** 같은 jet 안의 쌍들은 서로 독립이 아니다(입자 하나가
  여러 쌍에 들어간다). 그래서 쌍 단위로 √N 을 쓰면 오차가 과소평가된다. jet 마다 히스토그램을
  만들고 jet 들 사이의 흩어짐으로 오차를 잡는다.
- **R_L·pT 축으로도 그리는 이유.** 강입자화가 시작되는 각도는 R_L ~ Λ_QCD / pT 다. 그래서
  R_L·pT 로 그리면 pT 가 달라도 그 지점이 한 자리에 겹쳐야 한다.

### 출력 읽는 법

```
      config: ecm=13000 R=0.4 jet pT>100 |eta|<2.0 leading=all pTHatMin=100 bias_pow=0.0
[1/4] generating 2000 Pythia events (seed=12345) ...
      2000 events, <multiplicity> = 269.2
[2/4] clustering jets ...
      1785 jets (effective 1785), <pT> = 139.2 GeV, <n_const> = 26.8
[3/4] computing EEC ...
      normalisation = 1.000000 (expect 1.0)
      EEC peak at R_L = 0.102
      figure -> results/figures/eec_pythia_validation.png
      table  -> results/tables/eec_pythia.npz
[4/4] EEC in jet-pT slices ...
      pT slice [GeV]   jets  (eff)   peak R_L   peak R_L*<pT> [GeV]   median rel. err
        100-150      1330   1330      0.102           12.3              6.5%
        150-200       318    318      0.051            8.6             11.8%
        200-300       117    117      0.045           10.5             17.4%
        300-500        18     18      0.017            6.1             33.6%
      figure -> results/figures/eec_pythia_pt_slices.png

RESULT: PASS
```

| 줄 | 의미 |
|---|---|
| `<multiplicity> = 269.2` | 이벤트당 최종 상태 입자 수. 대부분은 jet 밖의 부드러운 입자 |
| `1785 jets (effective 1785)` | 컷을 통과한 jet 수. 괄호 안은 가중치를 고려한 유효 개수(여기선 가중치가 없어 같음) |
| `<n_const> = 26.8` | jet 하나에 든 평균 입자 수 |
| `normalisation = 1.000000` | **통과 기준.** 1 이 아니면 FAIL |
| `peak R_L` | EEC 가 가장 높은 각도. pT 가 올라갈수록 작아져야 한다 |
| `peak R_L*<pT>` | 위 값에 평균 pT 를 곱한 것. pT 구간이 달라도 비슷해야 한다 |
| `median rel. err` | 상대 통계 오차의 중앙값. jet 수가 적은 구간일수록 크다 |
| `results/tables/*.npz` | 다음 단계(실데이터 비교)에서 읽는 숫자 표. 커밋하지 않는다 |

**통과 기준:** `RESULT: PASS` (정규화 = 1.000000). 2000 이벤트로는 높은 pT 구간의 jet 이
적어서(18개) 오차가 크다. 결과 문서의 수치는 10000 이벤트로 만든 것이다.

### 강입자화를 끄고 비교하기

```bash
python src/validate_eec_pythia.py --n-events 10000 --seed 12345 --compare-hadronisation
```

**무엇을 하나.** 같은 seed 로 `HadronLevel:all = off` 상태의 이벤트를 한 번 더 만든다. 이때
jet 은 강입자가 아니라 쿼크·글루온으로 이루어진다. 두 EEC 의 **모양**을 비교해서 작은 각도의
가중치가 어디서 오는지 직접 확인한다. 약 2분 걸린다.

```
      binned EEC area (1 - self-pairs - out of range): hadron 0.876, parton 0.621
      shape ratio parton/hadron, 0.1 < R_L < R : 1.19  (perturbative region)
      shape ratio parton/hadron, R_L < 0.01    : 0.28  (hadronisation region)
```

**읽는 법.** R_L < 0.01 에서 parton 쪽 모양이 hadron 쪽의 0.28배다. 작은 각도 쪽 EEC 는
강입자화가 만든다는 뜻이다.

> ⚠️ **두 곡선을 그대로 나누면 안 된다.** EEC 는 ΔR = 0 의 자기 쌍까지 합쳐 1 이고, 자기 쌍은
> bin 밖이라 안 보인다. parton jet 은 입자 수가 적어(~8개) 자기 쌍 몫(Σz²)이 크고, 그만큼
> 보이는 bin 이 전부 낮아진다(`binned EEC area` 0.62 vs 0.88). 그래서 스크립트는 공통 범위로
> 다시 정규화한 **모양**을 비교한다. 입자 수가 다른 샘플끼리 비교할 때는 항상 같다:
> charged-only vs 전체, data vs MC.

---

## 6. MOD 데이터셋 조건의 Pythia 기준선

```bash
python src/validate_eec_pythia.py --preset mod2011 --n-events 40000 --seed 12345 --compare-hadronisation
```

**무엇을 하나.** 7단계의 실데이터와 **같은 조건**으로 Pythia 기준선을 만든다. `--preset mod2011`
이 아래 설정을 한꺼번에 정한다.

| 설정 | 값 | 이유 |
|---|---|---|
| 충돌 에너지 | 7 TeV | 2011년 LHC |
| jet | anti-kT **R = 0.5** | MOD 데이터에 저장된 jet |
| 선택 | 이벤트당 **가장 센 jet 2개**를 먼저 고르고, 그다음 pT > 375 GeV, \|η\| < 1.9 | MOD 데이터셋과 원 논문(arXiv:1908.08542)의 방식 |
| 생성기 하한 | pTHat > 150 GeV + **편향 생성** | 아래 설명 |
| pT 구간 | 375 / 450 / 550 / 700 / 1000 GeV | |

**왜 pTHat 하한을 375 가 아니라 150 으로 두나.** R = 0.5 jet 은 주변 복사를 흡수해서 원래 충돌의
pT(pTHat)보다 세게 나오는 경우가 많다. 직접 확인해 보니 pT > 375 GeV jet 의 **8.5% 가
pTHat < 300** 에서 왔다. 이 jet 들은 복사가 많은 jet 이라 빼면 EEC 모양이 달라진다. 그런데
하한을 낮추면 대부분의 이벤트가 375 GeV 근처에도 못 간다. 그래서 Pythia 의
`bias2Selection` 으로 높은 pTHat 를 더 자주 만들고, 그 대가로 **이벤트마다 가중치**를 붙여
보정한다. 출력의 `effective` 가 가중치를 고려한 유효 jet 수다.

**출력 (일부):**

```
      config: ecm=7000 R=0.5 jet pT>375 |eta|<1.9 leading=2 pTHatMin=150 bias_pow=4.0
      14785 jets (effective 5840), <pT> = 447.7 GeV, <n_const> = 42.1
      normalisation = 1.000000 (expect 1.0)
      pT slice [GeV]   jets  (eff)   peak R_L   peak R_L*<pT> [GeV]   median rel. err
        375-450      5193   3010      0.019            7.9              2.7%
        450-550      4191   2526      0.015            7.2              3.0%
        550-700      3002   1757      0.015            8.9              3.4%
        700-1000     1902   1340      0.010            7.6              4.4%
```

**통과 기준:** `RESULT: PASS`. 그림 `results/figures/eec_pythia_pt_slices_mod2011.png` 오른쪽
패널에서 네 곡선의 왼쪽(작은 각도) 부분이 한 곡선으로 겹쳐야 한다. 이 실행에서 만든 표
`results/tables/eec_pythia_mod2011.npz` 를 7단계가 읽는다. **7단계 전에 반드시 이 단계를 돌린다.**

---

## 7. 첫 실데이터 EEC — CMS 2011A Open Data

> **결과:** 파일 3개(284059 jet)로 돌린 전체 결과와 해석은 [mod_data_results.md](mod_data_results.md)
> 에 있다. 아래 출력은 파일 1개 실행이다.

```bash
python src/analyze_mod.py --n-files 1
```

**데이터.** CMS 2011A Jet primary dataset 을 MIT 그룹이 jet 과 그 안의 입자(PF candidate)만
뽑아 HDF5 로 재처리한 공개본이다.
[Zenodo 10.5281/zenodo.3340205](https://doi.org/10.5281/zenodo.3340205), CC BY 4.0. jet
1,785,625개, 파일 18개(각 약 111 MB). CMSSW 없이 `energyflow` 로 읽는다.

**무엇을 하나.**

1. `energyflow` 가 Zenodo 에서 파일 1개를 `data/raw/mod/` 로 받고 **md5 로 무결성을 검사**한다.
   다음부터는 받은 파일을 다시 쓴다.
2. 원 논문과 같은 선택: JEC(jet 에너지 보정) 적용 pT > 375 GeV, |η| < 1.9, jet 품질 medium 이상.
3. 입자 정리:
   - **CHS**: pileup vertex(같은 교차에서 겹친 다른 충돌)에서 온 charged 입자를 뺀다.
   - **rapidity → pseudorapidity**: MOD 는 rapidity(y)로 저장하는데, 이 파이프라인과 Pythia
     기준선은 pseudorapidity(η)를 쓴다. 질량이 있는 입자는 둘이 달라서 섞이면 작은 각도의
     거리가 어긋난다. 그래서 변환한다.
4. 5단계와 **같은 함수**로 정규화 검사, pT 구간별 EEC, charged 입자만의 EEC 를 계산한다.
5. 6단계 Pythia 표와 모양을 비교하고, 영역별 data/Pythia 비를 출력한다.

**출력 (파일 1개, 첫 실행은 다운로드 포함 약 2분):**

```
[1/4] loading MOD data ...
Downloading CMS_Jet300_pT375-infGeV_0_compressed.h5 from https://zenodo.org/record/3340205/files/...
      94567 jets after selection: corr_jet_pts > 375 & abs_jet_eta < 1.9 & quality >= 2
      <corrected pT> = 448.3 GeV, weights: min 7.82e-06 max 7.82e-06 (n_eff 94567)
      npv: mean 6.0  (pileup; CHS removes charged PU)
[2/4] building constituents (CHS) ...
      <n_const> all = 38.6, charged = 18.9
[3/4] EEC ...
      normalisation = 1.000000 (expect 1.0)
      pT slice [GeV]   jets   peak R_L   turnover R_L (x<pT> GeV)   half-rise R_L (x<pT> GeV)   median rel. err
        375-450      62390      0.269      0.034 ( 13.7)            0.0073 ( 2.98)            0.7%
        450-550      23080      0.309      0.026 ( 12.6)            0.0066 ( 3.20)            1.2%
        550-700       7352      0.269      0.022 ( 13.5)            0.0063 ( 3.78)            2.1%
        700-1000      1653      0.030      0.030 ( 23.1)            0.0058 ( 4.51)            4.6%
      figure -> results/figures/eec_mod2011_data_pt_slices.png
[4/4] comparison with the Pythia 8 baseline ...
      data shape vs all PFCs:          R_L < 0.01   0.01 < R_L < 0.1   0.1 < R_L < 0.5
      charged PFCs only                      0.74         1.10         0.93
      without neutral hadrons                1.11         1.03         0.95
      data / Pythia shape, R_L < 0.01       : 0.58
      data / Pythia shape, 0.01 < R_L < 0.1 : 0.91
      data / Pythia shape, 0.1 < R_L < 0.5  : 1.32
      EEC peak R_L: data 0.269, Pythia 0.019
      half-rise R_L: data 0.0070, Pythia 0.0061
      half-rise R_L*<pT> [GeV] by slice:   data   Pythia
          375-450                          2.98    2.79
          450-550                          3.20    2.66
          550-700                          3.78    2.61
          700-1000                         4.51    2.54
      turnover R_L (R_L < 0.1): data 0.026, Pythia 0.019
      figure -> results/figures/eec_mod2011_data_vs_pythia.png

RESULT: PASS
```

| 줄 | 의미 |
|---|---|
| `94567 jets after selection` | 파일 하나의 jet 100000개 중 컷 통과. 품질 컷(`quality >= 2`, medium)은 pT·η 컷을 통과한 97614개 중 3047개(3.1%)를 뺀다. 값은 `ds.qualitys` (0–3) 에 있다. `ds.quality` 는 열 번호(5)라서 값으로 읽으면 안 된다 |
| `weights: min = max` | 이 샘플 안에서 jet 가중치가 모두 같다. 그래서 유효 jet 수 = jet 수 |
| `<n_const> all = 38.6, charged = 18.9` | CHS 후 jet 당 PF 입자 수. Pythia truth 는 42.1 |
| `normalisation = 1.000000` | **통과 기준** |
| `peak R_L` | 전체 최댓값. 데이터는 R_L 0.02~0.4 가 거의 평평하고 0.3 근처에 두 번째 극대가 있어서, 여기서는 강입자화와 무관한 큰 각도가 잡힌다 |
| `turnover R_L` | R_L < 0.1 안의 최댓값. 극대가 넓어서 파일 수에 따라 한 bin 씩 움직인다 |
| `half-rise R_L` | 작은 각도 쪽이 turnover 값의 절반에 닿는 R_L. **scaling 을 볼 때는 이 값을 쓴다.** 괄호 안이 ×⟨pT⟩ |
| `data shape vs all PFCs` | charged 만, 또는 중성 강입자(pid 130)를 뺐을 때 모양이 영역별로 몇 배인가. 큰 각도 극대가 중성 강입자에서 온다는 것을 보여 준다 |
| `data / Pythia shape` | 영역별 모양 비. 공통 범위로 정규화한 모양끼리 나눈다(5단계 경고) |
| `half-rise R_L*<pT> by slice` | Pythia 는 구간 사이 거의 일정(2.8→2.5), 데이터는 커진다(3.0→4.5) |

**결과물:** `results/figures/eec_mod2011_data_pt_slices.png`,
`results/figures/eec_mod2011_data_vs_pythia.png`.

**통과 기준:** `normalisation = 1.000000`. 실데이터에서도 1 이 아니면 입자 변환이 틀린 것이다.

**해석할 때 주의.** 이것은 **검출기 수준 데이터와 생성기 수준 MC 의 비교**다. unfolding 도
체계 오차도 없다. 작은 각도의 차이(0.58배)는 검출기 분해능과 재구성 문턱 때문에 생길 수 있다.
큰 각도의 차이(1.32배)는 중성 강입자 PF 입자가 만든다. 둘 다 원인을 정하지 않았다. 측정이
아니라 첫 확인이다. 데이터와 같은 수준의 비교는 MOD 의 SIM(Pythia 6 + CMS 검출기 시뮬레이션)
샘플로 해야 한다.

**파일을 직접 받은 경우:**

```bash
python src/analyze_mod.py --files data/raw/mod/datasets/CMS2011AJets/CMS_Jet300_pT375-infGeV/CMS_Jet300_pT375-infGeV_0_compressed.h5
```

---

## 8. 검출기 보정 — 입자 수준 결과 (unfolding)

7 단계의 차이는 대부분 검출기 효과다 ([mod_sim_results.md](mod_sim_results.md)). MOD 에는 같은
jet 의 검출기 수준 입자(`pfcs`)와 생성기 수준 입자(`gens`)를 함께 담은 **SIM** 샘플(Pythia 6 +
CMS GEANT4 시뮬레이션)이 있어서, 그 쌍으로 응답을 만들어 데이터를 입자 수준으로 되돌린다.

```bash
python src/download_mod.py CMS:3 SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 \
    SIM1400:2 SIM1800:2                                       # 30 파일, 약 6 GB, md5 검사
for s in 12345 12346 12347 12348; do                          # Pythia 8, charged pT > 1 GeV
  python src/validate_eec_pythia.py --preset mod2011 --n-events 50000 --seed $s \
      --charged-only --const-pt-min 1 --tag mod2011_ch1_s$s
done
python src/unfold_mod.py --files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 \
    SIM1400:2 SIM1800:2 --data-files 3 --workers 2
```

(Pythia 를 200k 이벤트 한 번에 돌리면 메모리 15 GB 에서 죽는다. 그래서 50k 씩 4번 돌려 평균한다.)

### 무엇을 하나

1. **관측량**: charged 입자(pT > 1 GeV) 의 EEC. 시뮬레이션이 charged 쪽을 더 잘 재현하고, 같은
   데이터를 분석한 arXiv:2201.07800 도 이 정의를 쓴다.
2. **입자 매칭**: 같은 전하, ΔR < 0.05, pT 가 가장 가까운 reco 입자 (CMS arXiv:2402.13864 규칙).
   EEC 는 jet 하나에 쌍이 수백 개인 **쌍 가중** 관측량이라 "사건 하나 = 응답 한 칸" 이 아니다.
   두 입자가 모두 매칭된 gen 쌍의 reco 상(像)으로 응답을 채운다.
3. **응답**: (jet pT 구간 × R_L) 2D. reco jet pT 와 gen jet pT 가 다르므로 pT 이동도 응답에 들어간다.
4. **D'Agostini 반복**: 연속 반복 사이 χ² 의 p 값이 0.05 를 넘으면 멈춘다 (CMS 규칙, 여기서 n = 2).
5. **검증**: SIM 을 두 반쪽으로 나눠 한쪽 응답으로 다른 쪽을 보정 (closure, 무작위 분할 30회),
   Pythia 8 모양으로 재가중한 가짜 데이터 보정 (stress test).
6. **체계 오차**: prior, 추적 효율, JES, JER, 응답 통계, 375 GeV 아래로 빠진 jet, 반복 수.

### 출력 읽는 법

| 줄 | 뜻 |
|---|---|
| `matched gen particles 0.822` | charged gen 입자 중 매칭된 비율 (CMS 논문은 80–84%) |
| `gen pair weight in matched pairs per gen bin` | 높은 pT 의 작은 각도에서 0.4 까지 떨어진다. 그만큼 보정이 크다 |
| `iterations: chosen n = 2` | 정지 규칙이 고른 반복 수와 χ² |
| `closure (... 30 random half splits)` | 평균이 0 에 가까워야 통과. ± 는 분할 한 번의 퍼짐 |
| `stress test` | prior 와 다른 참값을 얼마나 되찾는가. 남은 편향은 체계 오차로 들어간다 |
| `half-rise R_L*<pT>` | **핵심 숫자.** pT 구간 사이 거의 일정하면 입자 수준에서 R_L·pT scaling |

**결과물:** `results/figures/eec_mod2011_unfolded_charged.png`, `..._unfolded_halfrise.png`,
`..._unfolding_validation.png`, `..._unfolding_uncertainties.png`, 숫자는
`results/tables/mod_unfolding_summary.json`. 해석은 [mod_unfolding_results.md](mod_unfolding_results.md).

**통과 기준:** closure 평균 편향 ≤ 0.2%, half-rise 2.84 / 2.79 / 2.75 / 2.47 GeV.

**해석할 때 주의.** 검출기 시뮬레이션된 생성기가 Pythia 6 하나뿐이라 **응답의 모형 의존성**은
아래 8-1 의 간이 검출기 모형으로만 추정한다 (두 번째 완전 시뮬레이션이 아니다). JES ±3%, JER +10% 는
2011 고유 CMS 값이 아니다. 결과는 jet 당 정규화가 아니라 pT 구간별 단위 면적 모양이다.

### 8-1. 후속: half-rise 가 줄어드는 이유, arXiv:2201.07800 조건, 응답 모형

```bash
python src/sim_particles.py --files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 \
    SIM1400:2 SIM1800:2 --workers 2                      # SIM jet 별 charged 입자
for i in 0 1 2 3 4 5 6 7; do s=$((220000 + 100 * i))     # parton 태그가 있는 Pythia 8 jet
  python src/pythia_jets.py --n-events 50000 --seed $s --tag nominal_s$s; done
for i in 0 1 2 3; do s=$((320000 + 100 * i))
  python src/pythia_jets.py --n-events 50000 --seed $s --tag croff_s$s \
      --set "ColourReconnection:reconnect = off"; done
# 응답 모형 항 전용 추가 통계 (s23*, s33*; E3C 문서는 s22*, s32* 만 쓴다)
for i in $(seq 0 7); do s=$((230000 + 100 * i))
  python src/pythia_jets.py --n-events 50000 --seed $s --tag nominal_s$s; done
for i in $(seq 0 11); do s=$((330000 + 100 * i))
  python src/pythia_jets.py --n-events 50000 --seed $s --tag croff_s$s \
      --set "ColourReconnection:reconnect = off"; done
python src/halfrise_study.py --pythia data/interim/pythia_jets/nominal_s22*.npz \
    --sim-files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 SIM1400:2 SIM1800:2
python src/compare_2201_07800.py --data-files 3
python src/response_model.py --files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 \
    SIM1400:2 SIM1800:2 --p8 data/interim/pythia_jets/nominal_s2[23]*.npz \
    --p8cr data/interim/pythia_jets/croff_s3[23]*.npz --workers 2   # 약 1.5 시간
```

무엇을 보여 주나 ([mod_unfolding_followups.md](mod_unfolding_followups.md)):
- **half-rise 가 pT 에 따라 줄어드는 것은 쿼크/글루온 비율 때문이다.** 글루온 jet 의 half-rise 가
  쿼크 jet 의 약 2배이고, 글루온 비율이 pT 와 함께 줄어든다. 비율을 고정하면 두 생성기 모두 비가
  약 1 이 된다. 1 GeV 입자 문턱은 상관없다 (≤ 0.004).
- **arXiv:2201.07800 은 수치를 공개하지 않았다.** 본문에 글로 적힌 것(전이 아래 R_L², 전이
  ~10⁻²)만 비교할 수 있다. 그들의 정규화(jet pT²)는 우리 것보다 R_L < 0.01 에 23% 많은 가중치를
  준다. 정규화가 다른 모양끼리 비교하지 말 것.
- **응답 모형:** 효율 × 분해능 × fake 모형을 SIM 에서 재고, 같은 방식으로 다시 재면 SIM 이 나오도록
  보정한다. 영역 평균으로 GEANT4 를 2–8% 안에서 재현한다. Pythia 8 (설정마다 16 × 50k) 에 적용하면
  작은 각도 2.2–5.0%, half-rise 비 0.017 의 체계 오차가 나오고, 비는 0.868 ± 0.036 ± 0.040 이 된다.
  처음 4 × 50k 로는 CR off 항이 0.105 였다 — 통계 요동이었다. 응답 잡음이 항만큼 크면 통계부터 늘린다.

**남길 교훈:** 매칭을 거쳐 잰 양(효율, 잔차)은 참값이 아니다. 그것을 적용한 모형을 다시 같은
방식으로 재면 매칭의 부산물을 두 번 센다. 매개변수 모형은 자기 출력을 같은 방식으로 재서 확인한다.

---

## 재현 확인표

seed 12345 로 돌렸을 때 반드시 같아야 하는 숫자다. 하나라도 다르면 환경이나 코드가 바뀐 것이다.

| 단계 | 명령 | 확인할 숫자 |
|---|---|---|
| 1 | `pytest -q tests` | `125 passed` |
| 4 | `tier_analyses.py --n-events 2000` | jets 3237, n 4.85, R₃₂ 0.151, ⟨n_const⟩ 14.8, trimming −18.8% |
| 5 | `validate_eec_pythia.py --n-events 2000` | 1785 jets, ⟨pT⟩ 139.2, ⟨n_const⟩ 26.8, peak 0.102 |
| 5 | `... --n-events 10000 --compare-hadronisation` | 9129 jets, 모양 비 1.19 / 0.28 |
| 6 | `--preset mod2011 --n-events 40000` | 14785 jets (effective 5840), ⟨pT⟩ 447.7 |
| 7 | `analyze_mod.py --n-files 1` (6단계 표 필요) | 94567 jets, ⟨pT⟩ 448.3, ⟨n_const⟩ 38.6, data/Pythia 0.58 / 0.91 / 1.32 |
| 8 | `unfold_mod.py` (8단계 입력, seed 2026) | SIM 2587771 jets, n = 2, half-rise 2.844 / 2.785 / 2.749 / 2.468 GeV |
| 전부 | | `normalisation = 1.000000` |

---

## 자주 막히는 곳

| 증상 | 원인 | 해결 |
|---|---|---|
| `ModuleNotFoundError: No module named 'uproot'` (또는 다른 패키지) | 가상환경이 활성화되지 않았거나 설치 누락 | `source .venv/bin/activate` 후 `pip install -r requirements.txt` |
| `No module named 'pythia8'` | PyPI 판 이름은 `pythia8mc` | 스크립트가 자동으로 둘 다 시도한다. 직접 import 할 때만 주의 |
| `Pythia initialisation failed` (앞에 `unmatched version numbers` / `unknown key`) | Pythia 가 XML 데이터 파일을 못 찾음. conda-forge 판은 환경을 **활성화**해야 `PYTHIA8DATA` 가 설정된다 | `conda activate jet-eec`, 또는 `PYTHIA8DATA=<prefix>/share/Pythia8/xmldoc` |
| conda 환경에서 Pythia 숫자가 확인표와 다름 | conda-forge 판 `pythia8` 이 설치됨 (버전 다름) | 현재 `environment.yml` 로 환경을 다시 만든다 (PyPI `pythia8mc==8.318.3`) |
| conda 환경에서 `import pandas` 실패 | Python 3.11 환경 (numpy 다운그레이드) | 현재 `environment.yml` (Python 3.13) 로 다시 만든다 |
| 노트북에서 `존재함: False` | 연습용 파일이 없음 | `python src/make_sample.py` 먼저 |
| `analyze_mod.py` 가 다운로드에서 멈추거나 403 | 네트워크가 zenodo.org 를 막음 | 클라우드 환경이면 Allowed domains 에 `zenodo.org` 추가. **같은 세션에서 바로 적용된다**: `curl -sS -o /dev/null -w '%{http_code}\n' https://zenodo.org/api/records/3340205` 가 200 이면 다시 실행. 그래도 403 이면 새 세션. 또는 브라우저로 받아 `--files` |
| 7단계가 "no Pythia table" | 6단계를 안 돌림 (표는 커밋되지 않음) | 6단계 먼저 |
| 실행 후 `git status` 에 `results/figures/*.png` 가 수정됨 | 그림을 다시 그리면서 바이트가 조금 달라짐 | 숫자가 같으면 정상. `git checkout results/figures` 로 되돌린다 |
| 다른 컴퓨터에서 숫자가 미세하게 다름 | 패키지 버전 차이 | `requirements.txt` 의 정확한 버전 사용 |
| 직접 짠 코드에서 jet 이 이상함 | 메모리에 연속이 아닌 배열을 fastjet 에 넘김 (fastjet ≤ 3.5.1.4) | `jeteec.jets.clusterable()` 을 거쳐 넘기거나 `jeteec.jets.cluster` / `subjets` 를 쓴다. fastjet ≥ 3.5.1.5 |

---

## 다음에 읽을 것

- [README](../README.md): 물리 배경(EEC 정의, 각도 영역의 의미)과 데이터 티어
- [ROADMAP.md](ROADMAP.md): 지금 어디까지 왔고 다음에 무엇을 하나
- [WORKFLOW.md](WORKFLOW.md): 커밋 규칙, GitHub 와 Notion 에 무엇을 기록하나
- `src/jeteec/eec.py` 맨 위 주석: EEC 정규화·쌍 세기 규약. 논문 숫자와 비교하기 전에 필독
