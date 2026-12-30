# braggfit-gui 창 설계 (초안)

그림은 `tests/it` 그림 시험(53개 통과)으로 그린 것이고
저장소 밖에 둔다. 그림 이름은 그 화면 그림의 파일 이름이다.

원칙: 쓰는 사람은 FullProf와 GSAS-II에서 온다. 작업 순서, 이름, 그림 읽는 법은 두 프로그램에 맞추고,
화면 배치는 우리 것으로 한다. 목표가 부딪치면 이것이 먼저다.

정해진 것: 왼쪽 단계 목록 배치, 단추·제목은 영어. 마우스 설명은 English(처음 값) / 한국어 설정.

## 1. 지금의 창

상단 줄(Open, Import, Export, Refine), 상태 줄, 가운데 그림, 그리고 탭 7개
(Parameters, Model, Result, History, Sequence, Search, AI).

### 걸리는 곳

| 걸리는 것 | 그림 | 코드 |
|---|---|---|
| 패턴과 CIF만으로는 시작할 수 없다. 입력 파일(.toml)이나 PCR이 있어야 하고, "CIF as a phase"는 패턴이 이미 있을 때만 켜진다 | empty-parameters, empty-model | window/mod.rs:497, 502, 662 |
| 단계별 정련은 .toml에 적은 경우에만 "Steps"가 생긴다 | two-parameters | window/mod.rs:558 |
| 변수가 한 표에 평평하게 있다. 배경, 영점, 격자, 폭, 원자가 섞여 있고 상이 많으면 수백 줄이다. 묶음 동작은 "Refine shown"뿐이다 | two-parameters, long | window/parameters.rs:24-87 |
| 탭 7개가 같은 무게다. 전문가용 Search와 AI가 매일 쓰는 것과 나란히 있다 | two-search, two-ai | window/mod.rs:113 |
| Model 탭이 모두 펼쳐진 긴 스크롤 하나다. TOF·에너지·목록용 버튼이 늘 보인다 | two-model, magnetic-moments | window/model.rs:316 |
| χ²가 29875여도 상태 줄은 "✔ converged"다. χ²가 1에서 먼지 알려 주지 않는다. 글자도 x²처럼 보인다 | two-result | summary.rs:34 |
| 가루 패턴의 Bragg R이 없다. 상관은 변수 옆 글로만 있다 | two-result | window/result.rs:50 |
| 상태 줄은 첫 문제 하나만 110자로 자른다. 표의 거절 사유도 잘린다 | error, conflict | window/mod.rs:602 |
| 실행취소 단추가 없다. History에서 줄을 고르고 "Go back to it"이다. 비교는 변수 목록뿐이고 곡선을 겹쳐 볼 수 없다 | two-history | window/history.rs:82-99 |
| 연속 패턴은 파일 번호에 대한 값 하나만 그린다. 파일 줄을 눌러도 그 피팅이 안 열린다 | sequence | window/sequence.rs:129-239 |
| 단축키는 Ctrl+S뿐이다 | | window/mod.rs:1099 |

잘 되어 있어 남길 것: 관측 점·계산 선·차이·반사 위치 그림(WinPLOTR 관행과 같다), 제외 영역 끌기,
예전 스냅샷을 볼 때의 경고, 저장 안 함 확인, PCR 가져오기 노트, 상분율 표, "어디가 안 맞는지" 목록.

## 2. 사용자와 주 경로

- **4B** (모세관): mythen-reduce의 `.xye` 여러 개, 때로 연속 측정. 파장이 파일에 없다.
- **9B** (평판): 병합한 큰 패턴 하나, 스텝 스캔.
- **FullProf 사용자 / GSAS-II 사용자**: 아래 표와 6절.
- 자성, 단결정, TOF, 에너지 분산, 구조 탐색은 전문가용이다. 지우지 않고 한 단계 뒤에 둔다.

| 경로 | 새 창에서의 단계 |
|---|---|
| 첫 피팅 | ① New refinement ② 패턴 고르기, 장비(4B/9B) 고르기, 파장 확인, CIF 고르기 ③ Ctrl+R (scale+배경) |
| 순서대로 정련 | 왼쪽 단계를 위에서 아래로. 단계를 켜고 Ctrl+R |
| 판정 | 상태 띠(Converged, Rwp, Chi2, Bragg R, 문제 수) → 그림의 차이곡선 → Result |
| 연속 | 파일 여러 개 열기 → 첫 파일을 맞춤 → Series → Refine all → 줄을 눌러 확인 |
| PCR | Import ▸ FullProf PCR → 패턴 파일 지정 → 노트 확인 |
| 되돌리기·비교 | Ctrl+Z / History에서 둘을 골라 겹쳐 보기 |
| 내보내기 | Export ▸ Report, Curves, CIF, Plot image |

## 3. FullProf·GSAS-II 사용자가 하던 일

| 하던 일 | FullProf | GSAS-II | 우리 창에서 |
|---|---|---|---|
| 데이터+구조 불러오기 | EdPCR에서 PCR 작성, `.dat` | Import ▸ Powder Data(+ `.instprm`), Import ▸ Phase | New refinement 한 화면 |
| 무엇을 정련할지 켜기 | codeword (0 = 고정) | 항목별 Refine? 체크 | 변수마다 체크, 단계 머리 체크 |
| 정련 실행 | FP 실행, `.pcr` 갱신 | Calculate ▸ Refine, "Load new result?" | Refine 단추 / Ctrl+R. 결과는 바로 반영, Ctrl+Z로 되돌림 |
| 순서 | scale→zero→배경→격자→위치→DW→폭→비대칭 | scale+배경 3개에서 시작해 늘려 감 | 왼쪽 단계 목록 |
| 영점·시료 위치 | Zero, SyCos, SySin | Instrument ▸ Zero, Sample ▸ displacement | 단계 Zero |
| 배경 | 다항식 계수 / 점 | Background 항목 | 단계 Scale, bkg |
| 폭 | U V W X Y, `.irf` | Instrument Parameters | 단계 Widths |
| 원자 | x y z Biso Occ | Atoms ▸ refine 열 (X, U, F) | 단계 Atoms |
| 구간 제외 | Excluded regions | Limits / excluded | 그림에서 Exclude 후 끌기 |
| 판정 | WinPLOTR, Chi2, Bragg R, 상관행렬 | 그림, Rwp, GOF, Covariance | 상태 띠 + Result |
| 상 추가·상분율 | Phase 추가, 출력의 Fract | Import ▸ Phase, 상분율 | 단계 목록의 + Phase, Result의 상분율 |
| 연속 | 순차 모드 | Sequential refine | Series |
| 내보내기 | `.prf .sum .out`, CIF | `.lst`, 그래프, CIF | Export |

### 이름·단위·관행의 차이

화면 이름은 두 프로그램에서 쓰는 영어 그대로 쓰고, 마우스를 올리면 한 줄 설명과 다른 프로그램의 이름이
나온다. 검색(Ctrl+K)은 어느 이름으로도 찾는다(예: "biso" → Uiso 줄).

| 화면 이름 | 설명에 적을 것 | 검색어 |
|---|---|---|
| Uiso / Biso | Biso = 8π²·Uiso. 전환하면 값·esd·한계가 같이 바뀐다. 저장은 Uiso | biso, uiso, DW, thermal |
| U V W | 가우스 **분산** deg². FullProf 값(FWHM²) ÷ 8 ln2. GSAS-II 값(centideg²) ÷ 10⁴ | u v w, gaussian |
| X Y | 로렌츠 FWHM deg. X는 1/cosθ, Y는 tanθ (GSAS-II와 같고 **FullProf와 반대**). GSAS-II 값 ÷ 100 | x y, lorentz, size, strain |
| Zero | 2θ 영점 (deg). 부호는 PCR 가져오기 수치 대조로 확인해 적는다 | zero |
| Displacement, Transparency | 시료 위치. FullProf의 SyCos/SySin에 해당. 반지름(radius_mm)이 필요 | sycos, sysin, sample shift |
| S_L, H_L | 축 발산. FullProf S_L/D_L, GSAS-II SH/L(하나의 값) | SH/L, D_L, asymmetry |
| Occ | 점유율 0–1. FullProf는 점유율×자리 다중도 비례값 | occ, frac |
| Chi2 (GOF²) | GSAS-II GOF = √Chi2 | chi2, chi, gof |
| Rwp Rp Rexp, Bragg R | Bragg R은 반사 적분세기 기준 | rbragg, R_B |
| refine 체크 | FullProf codeword 0/≠0. 같은 codeword는 "= tie" 식 | codeword, tie, constraint |

상단에 **표기 전환** `BraggFit / FullProf / GSAS-II`를 둔다. Uiso↔Biso, U V W 값, X Y의 이름과 값을
그 프로그램의 것으로 보여 주고 그대로 입력받는다. 저장, `.toml`, AI는 BraggFit 표기 하나다. 전환한 상태는
폭 패널 머리에 늘 적는다(예: "FullProf notation"). Occ는 환산하지 않고 설명만 둔다.
PCR(있음)과 `.instprm`(없음, 7절 6단계) 가져오기도 환산한다.

## 4. 제안

### 배치 (권장)

늘 보이는 것: 상단 줄, 상태 띠, 그림, 왼쪽 **단계 목록**, 오른쪽 **고른 단계의 변수**.
한 단계 뒤: 모든 변수 표, 판정, 기록, 연속, 전문가 도구, AI 연결.

```
[New][Open▾][Import▾][Export▾]  ↶ ↷  [Refine Ctrl+R]   [Find Ctrl+K]  Notation▾  Tools▾  AI ●
Converged · Rwp 8.4% · Chi2 2.1 · Bragg R 4.0% · ⚠ 2 problems ▸
┌ Steps ─────────────┬──────────── plot ──────────────┬ Widths & shape ─────────┐
│ 1 Data          ✓  │  ·  obs    ─ calc              │ ☑ U  0.00012(3)         │
│ 2 Phases        ✓  │        /\                      │ ☑ V -0.00008(2)         │
│ 3 Scale, bkg    ☑  │  ____/  \____/\_____          │ ☑ W  0.00005(1)         │
│ 4 Zero          ☑  │  | |   ||   |    Bragg ticks   │ ☐ X  0                  │
│ 5 Cell          ☑  │  ~~~~^v~~~~~~~~~ difference    │ ☑ Y  0.021(1)           │
│ 6 Widths        ◧  │                                │ Asymmetry ☐ S_L ☐ H_L   │
│ 7 Atoms         ☐  │  [pattern▾] [Full view]        │ [Refine all] [Fix all]  │
│ More (있을 때)     │  [Exclude] [Background points] │                         │
│ + Phase            │                                │                         │
│ All parameters     │                                │                         │
├────────────────────┴────────────────────────────────┴─────────────────────────┤
│ [Result] [History] [Series]                                     (접힘/펼침)   │
└───────────────────────────────────────────────────────────────────────────────┘
```

- 단계의 체크: ☑ 모두 정련, ◧ 일부, ☐ 고정. 체크는 그 묶음에서 보통 정련하는 것만 켠다
  (폭에서는 W→U,V는 사용자가 고른다). 순서를 강제하지 않는다. 자동으로 다음 단계를 켜지 않는다.
- More는 앞의 어느 단계에도 들지 않는 변수(모멘트, 강체, 흡수 보정 등)가 있을 때만 나온다. 변수를
  단계에 나누는 규칙의 주인은 braggfit::project 하나다(창과 AI가 같은 답을 낸다).
- Background points: 그림을 눌러 점을 놓고 끌어 옮긴다. 엔진의 점 배경(`SetBackground`의 Points)을 쓴다.
- Export ▸ Plot image: PNG, BMP, SVG, EPS, PS(아래 "그림 저장").
- 단계 3은 배경 항 수도 바꾼다. 단계 1은 파장, 장비, 구간, 가중. 단계 2는 CIF, 원자 목록, 공간군.
- 최소 크기 960×600에서는 오른쪽 패널을 접을 수 있게 하고, 아래 서랍은 접힌 채 시작한다.

### New refinement

```
┌ New refinement ────────────────────────────────────────┐
│ Pattern     [ lab6_001.xye, …  ] [Choose]              │
│ Instrument  ( ) 4B capillary ( ) 9B flat plate         │
│             ( ) From file… (.instprm, .irf) ( ) Manual │
│ Wavelength  [ 1.5405 ] Å    (.xye에는 파장이 없음)     │
│ Structure   [ LaB6.cif ] [+ CIF]                       │
│                                  [Cancel] [Create]     │
└────────────────────────────────────────────────────────┘
```

장비 선택은 기하, 모세관 반지름, 축 발산, 편광, 데이터 적분 방식(sampling)을 채운다. 파장은 지난번 값을
제안하고 사용자가 확인한다. 만들면 scale과 배경만 켜진다. 내용은 `.toml` 입력과 같고 같은 읽기 코드를 쓴다.

### Result

```
┌ Result ─────────────────────────────────────────────────────────┐
│ Rwp 8.40  Rp 6.1  Rexp 5.8  Chi2 2.10                          │
│ Phase       Bragg R   wt %                                      │
│ LaB6        3.9       97.8(4)                                   │
│ Problems  ⚠ large correlation: zero ↔ displacement   [Show]     │
│           ⚠ at its bound: B/uiso = 0                 [Show]     │
│ Worst regions  30.38° (obs above calc) [Zoom]  43.51° [Zoom]    │
└─────────────────────────────────────────────────────────────────┘
```

### Series

```
┌ Series ─────────────────────────────────────────────────────┐
│ 12 files  Start from (previous▾)  [Refine all]  [Save table] │
│ File        State          Rwp   Chi2   a(LaB6)             │
│ run_001     Converged      8.4   2.1    4.15692(3)  ← plot  │
│ run_007     Not converged                                   │
│ Value [a(LaB6)▾]  x axis (file number / pasted values▾)     │
└─────────────────────────────────────────────────────────────┘
```

그림 위에는 고른 값의 요약(최저, 최고, 가중 평균, 기울기와 각각의 Chi2)을 한 줄로 쓴다. Save table은 끝난 뒤에만 눌린다.

4B `.xye`에는 온도 같은 머리말이 없으므로 가로축 값은 붙여넣게 한다.

### 오류, "Converged", "Not converged"

"Converged"는 계산이 끝났다는 뜻일 뿐이다. 그래서 **초록색과 ✔를 쓰지 않고** 보통 글자색으로 쓴다.
좋고 나쁨은 옆의 말이 따로 한다. 위에서부터 처음 맞는 줄 하나를 쓴다.

| 조건 | 상태 띠 | 색 |
|---|---|---|
| 정련 중 | Refining… (iteration n) [Cancel] | 보통 |
| 수렴 안 됨 | Not converged: 이유 — result not applied | 빨강 |
| 설명 안 되는 잔차 > 50%(지금의 `UNEXPLAINED`) | Converged, but not a solution: peaks do not match | 빨강 |
| 한계에 걸림, 큰 상관, 경고가 있음 | Converged · ⚠ n problems | 주황 |
| Chi2 > 2 | Converged · misfit above counting noise (Chi2 n) | 알림색(파랑) |
| Chi2 < 0.5 | Converged · misfit below noise; check the σ column | 알림색 |
| 그 밖 | Converged | 보통 |

- Chi2만 큰 것은 "틀림"이 아니고 문제 수에도 넣지 않는다. 계수가 많으면 Rexp가 아주 작아져 모델의
  작은 결함도 Chi2를 키운다. 마우스 설명에 이렇게 적고 "차이곡선과 Worst regions를 보라"고 한다.
- 2와 0.5는 말을 고르는 기준일 뿐이고 결과를 거절하지 않는다.
- 가중이 계수 통계가 아니면(unit 등) Chi2는 잡음과 비교할 수 없으므로 "Chi2 n/a (relative weights)"로 쓴다.
- 같은 판정 말을 MCP의 `get_result`도 쓴다(판정의 주인은 창 밖에 하나).
- "⚠ n problems"를 누르면 전부 보인다. 각 줄은 해당 변수나 그림 위치로 간다. 자르지 않는다.
- 수렴 안 되면: Show the rejected curve(지금 있음)와 Fix the last freed parameters 단추.
- 입력 거절은 그 칸 바로 아래에 전체 문장으로. 실행 중이라 못 바꾸는 칸은 흐리게 하고 이유를 적는다.

### 키보드

| 키 | 동작 |
|---|---|
| Ctrl+N / O / S | New refinement / Open / Save |
| Ctrl+R, Esc | 정련 / 취소 |
| Ctrl+Z, Ctrl+Shift+Z | 되돌리기, 다시 |
| Ctrl+K | 변수·명령 찾기 |
| Ctrl+1…7 | 단계 고르기 |
| Ctrl+J | 아래 서랍 여닫기 |
| Home | 그림 전체 보기 |

글자를 입력하는 칸에서는 Ctrl+Z가 글자 되돌리기다.

### 창에서 쓰는 이름

단추, 제목, 변수, 지표, 파일 형식 이름은 영어(New, Open, Refine, Scale, Zero, Uiso, Rwp, Chi2, CIF, PCR).
마우스 설명은 설정에서 English(처음 값) / 한국어를 고른다. `LaB6/B/x` 같은 내부 이름은 화면에서
"LaB6 ▸ B ▸ x"로 보이고, 원래 이름은 설명에 둔다(입력 파일과 AI가 쓴다).

### 그림 저장

`Export ▸ Plot image…`는 지금 보는 패턴·범위·눈금을 PNG, BMP, SVG, EPS, PS로 쓴다. 그리는 코드는 MCP의 `plot`과
하나(`braggfit::mcp`의 plot.rs를 함께 씀)라서 창과 AI의 그림이 같다. rsplot의 SVG는 PNG를 감싼 것뿐이어서
확대하면 깨진다. 벡터 SVG는 이 공용 그리기에 SVG 출력을 더해 만든다.

## 5. 창과 AI(MCP)

### 규칙

- 새 기능은 먼저 **braggfit::project의 명령이나 공용 읽기 코드**로 만들고, 창과 MCP가 그것을 부른다. 창에만
  있는 기능은 화면 표시뿐이다(표기 전환, 설명 언어, 확대, 접기).
- 변수를 단계(scale, zero, cell, widths, atoms …)에 나누는 주인은 braggfit-gui 밖(braggfit::project) 하나다.
- 표기 전환은 표시만 한다. MCP는 늘 BraggFit 이름과 단위로 말하고 답에 그렇다고 적는다
  (`list_parameters`, `get_result`, `compare`에 단위 한 줄: U V W는 가우스 분산 deg², X(1/cosθ)
  Y(tanθ)는 로렌츠 FWHM deg, uiso Å²).
- 상태 소유자는 지금처럼 braggfit::project 하나다.

### 대조표

`base_revision`이 필요한 도구는 지금과 같다. **없음**이 새로 만들 것이다.

| 창에서 하는 일 | MCP 도구 | 상태 |
|---|---|---|
| 패턴+CIF+장비값으로 시작 (New refinement) | — | **없음**: `new_project`. `open_project`는 `.json`/`.toml`만 받고 AI는 파일을 쓸 수 없다 |
| 프로젝트·입력 파일 열기 | `open_project` | 있음 (아래 "AI가 하면 안 되는 것") |
| 패턴 바꾸기, 구간 min/max | `load_data` | 있음 |
| CIF 상 추가, PCR 가져오기 | `import_model` | 있음 |
| `.instprm` 가져오기 | — | **없음** (창에도 없음): 공용 읽기 → `new_project`, `import_model` |
| 파장, 방사선, 축 발산, 반지름, sampling, 제외 구간, 가중, 해상도 | `set_model` | 있음 |
| 배경 항, 점 배경, 측정 배경 | `set_model` | 있음 (창의 점 찍기만 새로) |
| 대칭, 산란 인자, 자기·변조 구조, 구속, 강체 | `set_model`, `representations`, `geometry`, `polyhedra`, `bond_valences`, `valence_map`, `layers` | 있음 |
| 변수 값, 고정, 정련, 식 | `list_parameters`, `set_parameters` | 있음 |
| 단계별 보기·켜기·끄기 | — | **없음**: 두 도구에 `group` 인자 |
| 정련, 진행, 취소 | `refine`, `job_status`, `cancel` | 있음. 사람이 시작한 작업의 번호를 AI가 알 길은 **없음** → `view_state` |
| 판정: 문제, R, 상관 쌍, 중량%, 안 맞는 구간 | `get_result` | 있음 |
| Bragg R, R(F), 핵 R, 자기 R, 순수 자기 R, 상별 세기 몫, 적분강도 목록의 종류별 R, 그 밖의 통계 | `get_result` | 있음 (Result, More statistics) |
| 상태 띠의 판정 말 | `get_result`의 `problems` | Chi2 문구는 **없음** |
| 범위를 정해 그림 보기 | `plot` | 있음 |
| 두 스냅샷 곡선 겹치기 | `compare`는 변수·모델·R만 | **없음**: `plot`에 `against` |
| 그림 파일 저장 | `plot`은 그림을 돌려줄 뿐 | **없음**: `export`에 `plot` 종류 |
| 기록, 비교, 되돌리기 | `list_snapshots`, `compare`, `revert` | 있음. 한 번에 만든 여러 스냅샷을 한 걸음으로 묶는 것은 **없음** |
| 연속 정련, 표 저장 | `run_sequence`, `job_status` | 있음 |
| 연속의 한 파일 열기(곡선·결과) | — | **없음**: `plot`, `get_result`에 `file` |
| 연속의 가로축 값 | — | **없음**: `run_sequence`에 파일별 값, 표에도 씀 |
| 탐색, 해 가져오기 | `search`, `take_solution` | 있음 |
| 단결정 세기 병합, Laue 등급, 소멸로 본 공간군 | `reduce_crystal_data` | 있음 (프로젝트가 없어도 됨) |
| 역격자 평면 그림 | `reciprocal_plane` | 있음 (프로젝트가 없어도 됨) |
| 쌍정 법칙 찾기 | `twin_laws` | 있음 (프로젝트가 없어도 됨) |
| 계산기: d·2θ·Q, 각도, 축 변환, 거리, 밀도, 흡수, 구조 인자, 공간군의 대칭 | `calculator` | 있음 (프로젝트가 없어도 됨) |
| CIF, 데이터, 곡선, 보고서, 프로젝트 저장 | `export` | 있음 (이 서버가 만들지 않은 파일은 덮어쓰지 않음) |

### 나란히 일하기

```
AI ● refining (job 4)                      [Stop] [Read only ☐]
AI changed 3 parameters since your last action   [Show] [Undo AI changes]
```

- **지금 하는 일:** 서버가 도구 호출(이름, 대상)과 작업을 창에 알린다. 상단 "AI ●"에 한 줄, 누르면
  최근 목록. 읽기 호출은 프로젝트를 바꾸지 않으므로 기록이 아니라 이 목록에만 남는다.
- **바꾼 것:** 사람이 마지막으로 손댄 스냅샷과 비교해 바뀐 변수에 "AI" 표시를 하고 위의 띠를 띄운다.
- **되돌리기:** 지금 `set_parameters` 한 번은 변경 하나마다 스냅샷을 만든다("Refine all"도 마찬가지).
  명령 묶음 하나를 **한 걸음**으로 적게 하고 Undo/Redo를 braggfit::project 명령으로 만든다. "Undo AI
  changes"는 마지막 사람 걸음으로 `Restore`한다. AI 작업이 도는 중이면 먼저 Stop.
- **AI가 사람이 보는 것을 알기:** 읽기 전용 `view_state` — 고른 단계, 패턴, 각도 범위, 고른 변수, 표기,
  돌고 있는 작업 번호. 화면 없는 `braggfit mcp`에서는 "창 없음".
- **AI가 가리키기:** `point_at`(변수 이름이나 패턴+각도 범위, 짧은 말). 창이 그 줄이나 구간을 강조하고
  "AI: …"를 붙인다. 화면을 억지로 옮기지 않고 [Go there]를 둔다. 프로젝트는 바뀌지 않는다.
- 보는 곳과 가리킨 곳은 braggfit::project가 갖되 기록·저장에 넣지 않는 상태로 둔다(명령 `Focus`, `Point`).
- **AI가 하면 안 되는 것:** 지금 `open_project`는 `base_revision`만 맞으면 프로젝트를 **기록까지 통째로**
  바꾼다. 되돌릴 수 없고 저장 안 한 작업이 사라진다. 창 안의 서버에서는 저장 안 한 프로젝트가 있으면
  거절하고, 창에 "AI wants to open …" [Allow] [Deny]를 띄운다.

### AI 변경을 붙잡아 두고 승인할 수 있어야 하나

권장: **기본은 바로 반영**, 대신 "Read only" 스위치를 둔다. 변경 하나하나를 승인하는 대기열은 만들지
않는다.

- 바로 반영해도 되는 까닭: 모든 변경이 기록에 남고 한 걸음에 되돌아간다. 수렴 못 한 정련은 반영되지
  않는다. 사람이 바꾼 뒤의 AI 변경은 거절된다. 장비를 움직이는 도구는 없다.
- 대기열의 값: AI는 바꾸고 → 정련하고 → 보고 → 다시 바꾼다. 붙잡힌 변경의 결과를 보려면 프로젝트
  사본(제안 가지)이 따로 필요하고, 걸음마다 사람이 눌러야 한다.
- Read only에서는 변경 도구가 거절되고 AI는 읽기, `plot`, `point_at`으로 권고한다.

## 6. 따라 걷기

F = FullProf 사용자, G = GSAS-II 사용자. "걸림"은 제안대로 만들어도 남는 것이다.

| 작업 | F가 누르는 순서 | G가 누르는 순서 | 걸림 |
|---|---|---|---|
| 첫 피팅 | New → 패턴·장비·파장·CIF → Create → Refine | 같음 (장비는 From file… `.instprm`) | F: `.dat` 형식 중 읽지 못하는 것이 있을 수 있다(형식별 확인 안 함) |
| PCR에서 시작 | Import ▸ PCR → 데이터 지정 → 노트 확인 → Refine | (해당 없음) | 옮기지 못한 항목은 노트를 읽어야 안다 |
| 변수 켜기 | codeword를 찾다가 체크를 봄. Ctrl+K "codeword" | 단계 → 체크 | F: 곱 a≠±1인 codeword 묶음은 "= tie" 식으로 직접 써야 한다 |
| 순서 정련 | 단계 3→4→5→6→7, 각각 체크 후 Ctrl+R | 같음 | 없음 |
| 배경 | 단계 3 → 항 수, 또는 Background points | 같음 | 다항식 계수 값은 다른 프로그램과 다를 수 있다 |
| 폭 | 단계 6 → U V W, X Y | 같음 | 표기를 바꾸지 않고 옛 값을 치면 틀린다(X·Y 반대, U V W 크기 다름) |
| 원자 | 표기 FullProf → 단계 7 → 체크 | 단계 7 → Uiso | F: Occ 값의 뜻이 다르다 |
| 구간 제외 | 그림 Exclude → 끌기, 또는 단계 1에 숫자 | 같음 | 없음 |
| 판정 | 상태 띠 → Result | 같음 | 상관행렬은 Result의 Correlations에 그림과 큰 쌍으로, 전체는 Export |
| 되돌리기 | Ctrl+Z | 같음 | 없음 |
| 비교 | History → 둘 고르기 → Overlay | 같음 | 없음 |
| 불순물 상 | + Phase → CIF → Result의 wt % | 같음 | 없음 |
| 연속 | 첫 파일 맞춤 → Series → 파일 고르기 → Refine all | 같음 | G: 파일마다 다른 변수를 켜는 표는 없다 |
| 전자·핵 밀도 | Result의 Density → 지도 종류(관측·계산·차이·Patterson, 자기 구조가 있으면 모멘트와 그 방향도) → Calculate map → 봉우리 목록; Plane에 h k l과 높이 → Draw plane → 등고선 단면 | 같음 | 3차원 등치면은 없다. 지도 파일(Export ▸ Density)을 다른 프로그램에서 연다 |
| 모의 데이터 | Tools ▸ Simulated data → 시드, 최대 계수, 간격 → Write data (데이터 없는 모델이면 간격이 필요) | 같음 | 없음 |
| 내보내기 | Export ▸ CIF/Archive/Curves/Reflections/Density/Report/Plot image | 같음 | F: `.prf` 형식은 없다 |

## 7. 순서

각 단계 뒤에 창은 그대로 쓸 수 있다. 공통 확인: 그림 시험 통과, 새 화면 그림을 사람이 본다. 새 기능이
있는 단계는 **같은 단계에서 MCP 도구도** 만들고, 창과 도구가 같은 답을 내는 시험을 둔다.

| # | 내용 (MCP) | 확인 |
|---|---|---|
| 1 | 상태 띠의 판정 말(`get_result`), 문제 전부 펼침. 명령 묶음=한 걸음, Undo/Redo 명령, 단추·단축키. AI의 `open_project` 막기 | 조건표의 줄마다 한 예; `set_parameters` 3개 변경이 Undo 한 번에 돌아감; 저장 안 한 프로젝트에 AI 열기 거절 |
| 2 | 탭 7개 → Parameters, Model, Result, History + Tools(Series, Search, AI) | 기존 시험이 새 경로로 통과 |
| 3 | 왼쪽 단계 목록, 단계별 변수 표, All parameters (`group` 인자) | 모든 변수가 정확히 한 단계에 속하는 시험; 창 목록 = 도구 목록 |
| 4 | 마우스 설명(English/한국어), 표기 전환, Ctrl+K 별명 검색 (답에 단위 한 줄) | "biso"→uiso 줄; 세 표기 왕복 값 동일, PCR 환산과 일치; 표기를 바꿔도 도구 답은 같음 |
| 5 | New refinement와 4B/9B 장비값 (`new_project`) | 같은 내용의 `.toml`과 같은 첫 Rwp; 도구로 만든 것도 같음 |
| 6 | `.instprm` 읽기(공개 형식 설명만 보고) (`new_project`, `import_model`) | 환산값을 손계산과 비교 |
| 7 | Model 탭 내용을 단계 1·2로. TOF·에너지·목록·자성은 해당 데이터일 때나 Tools에서만 | 각 전문가 기능의 기존 시험 통과 |
| 8 | AI와 나란히: 하는 일 표시, "AI" 표시와 되돌리기, Read only, `view_state`, `point_at` | 가리켜도 스냅샷 번호가 그대로; Read only에서 변경 도구 전부 거절 |
| 9 | 점 배경 찍기; 그림 저장 PNG, 벡터 SVG (`export` `plot`) | 찍은 점 = 저장된 점; 창과 도구의 PNG가 같음 |
| 10 | Result: Bragg R(엔진), 문제에서 변수·위치로 이동 (`get_result`) | Bragg R을 손계산 작은 예와 비교 |
| 11 | 두 스냅샷 곡선 겹치기 (`plot` `against`) | 두 곡선이 그려진 그림 |
| 12 | Series: 줄 눌러 열기, 가로축 값 (`plot`·`get_result` `file`) | 7번째 파일의 곡선이 그 파일 값의 계산과 같음 |

### 남는 코드

- braggfit::project, session.rs(Action 통로), desk.rs(칸 확정·거절), table.rs의 표와 remarks, picture.rs·그림,
  server.rs, search·sequence 화면: 그대로.
- window/mod.rs: 상단 줄, 상태 띠, 배치를 고친다.
- parameters.rs: 표는 남고 단계 거르기를 더한다. model.rs: 절 단위로 나눠 옮긴다.
- 새로 필요한 것(창 밖): 5절 대조표의 **없음** 전부. 연속의 파일별 곡선을 지금 구조에서 얻을 수
  있는지는 확인하지 않았다.

## 8. 사용자가 정할 것

1. AI 변경: 바로 반영 + Read only 스위치(권장) / 변경마다 승인.
2. 4B·9B 장비값(반지름, 축 발산, 편광, sampling, 흔히 쓰는 파장)을 누가 주는가. 없으면 5단계는 From
   file…과 Manual만 된다.

## 자료 (공개 문서만)

- FullProf 매뉴얼 (PSI), https://fullprof.readthedocs.io , https://topas.webspace.durham.ac.uk 튜토리얼
- GSAS-II 튜토리얼·도움말, https://advancedphotonsource.github.io/GSAS-II-tutorials

GSAS-II의 폭 단위(centidegree)는 튜토리얼 값과 논문에 기대며 6단계 전에 도움말로 다시 확인한다.
두 프로그램의 되돌리기 동작은 확인하지 못했다. 소스 코드는 읽지 않았다.
