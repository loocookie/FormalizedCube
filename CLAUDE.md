# FormalizedCube — 4D twisty puzzle jumbling 연구

n차원 twisty puzzle(특히 4D cell-turning)에서 jumbling을 정의하고 찾는 프로젝트.
Claude chat에서 진행한 논의와 구현을 이어받는 노트.

## 작업 규칙
- 수학 용어 중 고등학교 이후 수준은 영어로 쓴다 (예: stabilizer, coset, stratification).
- 증명/공식을 설명할 때는 왜 필요한지와 어떤 흐름에서 나왔는지를 같이 설명한다.
- 직접 요청하지 않은 문제는 풀이를 먼저 주지 않는다.
- 판정은 exact arithmetic으로 한다 (int, Fraction, sympy, QQ(t)). float는 후보 탐색에만 쓴다. 예외: 시뮬레이터의 열림 판정 (`sphere_fast.py`, 넓이, exact와 대조함).

## 용어 (사용자 결정)
- **jumbling 퍼즐** = 유한한 unbandaging (조각 split)으로 doctrinaire해질 수 없는 퍼즐. 유한하게 끝나면 **bandage**다.
  - 충분조건 (bandage): grip normal들을 가능한 모든 stop으로 돌려서 모은 집합이 유한하게 닫히고 c도 보존되면, 그 초평면 전부로 자른 퍼즐이 doctrinaire다.
  - 충분조건 (jumbling): 위수가 무한한 stop R이 있고 블록을 가르는 cut 중 R이 고정하지 않는 것이 있으면, 그 cut의 궤도가 무한해서 R에 invariant한 유한한 cut 집합이 없다.
    예: Helicopter Cube의 cos 1/3 (π의 유리수배가 아님).
- **막는 stop** = 돌린 뒤 일부 grip이 막히는 stop. 이것만으로는 jumbling인지 bandage인지 알 수 없다.
  전에는 이것을 모두 jumbling이라고 불렀다. 코드의 이름 (`T.jumble`, `scr-jumble`, `jumble_candidates.py` 등)과 "rigid jumbling 후보", "jumbling 위치"는 이 뜻이다.

## 확정된 모델 결정
- **Grip:** 공간에 고정된 목록. grip (m, c) = 반공간 {m·x >= c} 하나. normal은 unit이 아니어도 되고, rational로 쓰는 걸 권장.
  - jumbling 중 우연히 생긴 다른 방향의 분리 초평면은 grip으로 인정하지 않는다. "자유 grip" 모델은 보류.
- **내부 조각은 판정에 참여하지 않는다 (core).** 바깥면(스티커)이 하나도 없는 조각은 실물 퍼즐의 내부 구조에 해당하므로,
  내부 조각 때문에 막히는 grip이 있다면 모델이 잘못된 것이다. `Piece.core = True`로 표시하고 열림/stop 판정에서 뺀다.
  core 조각은 grip과 함께 돌고, 겉면 계산에서 공간을 채우는 용도로만 남긴다 (안 그러면 껍질의 안쪽 면이 겉면으로 잡힌다).
  - 근거 (16-cell d=1/3, 조각 609 = 껍질 464 + core 145): solved, 막는 stop 두 종류 뒤에서 열린 grip과 available_turns가 전체 모델과 같았다.
    모든 stop을 작은 rational 회전(Cayley, ε = ±1/997, 4방향)으로 틀었을 때 맞물린 grip이 다시 막혔다 (solved 28928건, 막는 stop 뒤 9600건, 예외 0).
    맞물림 없는 일반 위치 80개에서도 열린 grip 집합이 같았다. 증명은 아니고 표본 확인.
  - available_turns의 완전성 논증은 원래 "움직이는 블록의 합집합이 convex"에 기댔다. core를 빼면 블록이 껍질이라
    실제 전제는 "맞물린 초평면의 양쪽 조각이 facet을 맞댄다"이다 (사용자 논증: 껍질 조각은 cut의 양쪽에 항상 있으므로 어느 쪽으로 틀어도 막힌다).
- **실제 퍼즐은 구 모델로 간다 (polytope 모델은 연구용으로 유지).** 퍼즐 = S^3를 grip 초평면으로 자른 것.
  grip 영역 {m·x >= c} ∩ S^3가 Stab(m)-invariant라서 어떤 회전 뒤에도 겉면이 S^3 그대로다 (shape-shifting, 드러난 내부 면 없음).
  화면은 stereographic projection (항상 injective라 겹침 없음), 무한점이 든 grip cap의 조각은 숨긴다. projection 중심은 고정 (grip마다 시점을 돌리지 않음, 일반 4D 시뮬레이터처럼).
  - 겉면 모델: 조각 = 배열의 cell ∩ S^3 (스티커). 내부 구조는 아무것도 막지 않는다. 끊어진 스티커는 각각 조각이어야 하지만 실제로는 거의 없을 것이라 보고 한 조각으로 둔다 (확인 안 함).
  - 색: 다면체 cell을 S^3로 radial projection한 것 (가장 가까운 grip normal의 Voronoi, 경계는 원점을 지나는 초평면). 한 조각이 여러 색을 가질 수 있고 판정에는 참여하지 않는다.
  - 열림 판정: 스티커가 초평면 양쪽에 다 있으면 막힘. exact (sphere.py). 넓이 합 = 8πρ² 판정도 맞지만 넓이가 transcendental이라 (작은 원호의 ∫κ_g = φ cos β 항) float 필터로만 쓸 수 있다.
    "facet 수가 유한하니 오차 하한이 있다"는 맞지만 하한은 부분합 차이(subset-sum)라 최소 facet 넓이가 아니다.
    시뮬레이터는 넓이 판정을 쓴다 (`sphere_fast.py`, 상대 허용오차 1e-7). exact 판정과의 일치는 `exp_sphere_fast.py`로 확인한다.
- **Slice와 deep cut은 다루지 않는다.** grip은 공간에 고정이고, 퍼즐 전체 회전은 움직임이 아니다.
- **회전:** grip을 돌리는 R은 m을 고정하는 아무 rotation (4D cell이면 SO(3) 전체).
- **State:** 조각별 누적 rotation `orient`. grip이 공간에 고정이라 state 비교 (`key`, `same_state`)는 전체 회전으로 quotient하지 않는다.
  단 solved 판정은 전체 회전을 허용한다 (구 16-cell d = 1/2에는 고정된 조각이 없다, `exp_solved.py` 항목).
- **열림 판정:** grip 초평면 m·x = c가 어떤 조각의 interior도 지나지 않음. 조각이 convex이므로 꼭짓점 값 m·x - c의 부호가 섞이는지로 판정. R이 m을 고정하므로 시작 순간에 열려 있으면 회전 전체가 가능하다.
- **Stop:** rigid stop만 허용한다 (열린 cut들의 공통 stabilizer가 trivial이어서 R이 유일하게 정해지는 위치).
  - semi-rigid(circle 위 stop을 거쳐 rigid에 도달)는 보류. 없을 거라고 추측하지만 증명되지 않았다.

## 이론 요약
- 법선 n인 cell을 R로 돌렸을 때 cut m'이 grip m의 cut과 초평면으로서 일치하려면 Rm' = m, c' = c여야 한다.
  R이 n을 고정하므로 cos(n, m') = cos(n, m)이 필요하다 (slab 안에서 cut의 "기울기"가 n·m이므로 offset과 연결됨).
- 같은 cos level끼리 n^⊥로 projection하면 S^{D-2} 위의 label 붙은 점 집합이 된다. D=4이면 독립인 2점 대응으로 R이 결정되고,
  cell의 symmetry가 아니면 rigid jumbling 후보다. D=3이면 1점 대응으로 충분하다 (3D에서는 자동으로 rigid).
- n차원에서 cut 하나만 맞을 때 jumbling 위치 집합은 SO(n-2)의 coset들이다. 차원은 (n-2)(n-3)/2이므로 4D에서는 circle.
- isolation 원리: jumbling 위치 = 열린 움직임 집합이 근처 어떤 위치와도 다른 위치. 3D에서는 cut 하나, 4D에서는 독립인 cut 2개가 필요하다.

## 파일
- `cube.py` — exact 모델.
  - `Piece`: H-representation `cut` (v·x <= d), 꼭짓점, incidence `inc`, `orient`.
    `split(m, c)`는 incremental하게 자른다 (꼭짓점 + 가로지르는 모서리의 교점).
  - `Puzzle(pieces, grips)`: `open_grips`, `turn`, `turned`, `copy`, `key`, `same_state`, `is_solved`, `open_hyperplanes`(진단용).
  - `Puzzle.available_turns(m, c)`: grip에서 지금 가능한 rigid stop 전체 → `Turn(R, open_grips, aligned)` 리스트 (identity 제외, 차원 일반).
    돌리기 전 블록을 가르는 초평면 (v, d)와 grip (u, c_u)를 R v = λu, λ = d/c_u로 D-2쌍 짝짓고,
    Gram 일치 확인 뒤 R = [A' | cross(A')]·[A | cross(A)]^{-1}. cross가 polynomial이라 sqrt가 없고 det R = +1.
    rigid 판정은 rank(m, aligned grip들) >= D-1. aligned = 열렸는데 움직인 블록이 그 초평면 양쪽에 있는 grip.
    블록이 한쪽에 있으면서 꼭짓점 접촉으로만 열리는 경우는 모델 밖이라 찾지 않는다.
  - helper: `det`, `rank`, `cross`(generalized), `inverse`, `gram`.
  - `Puzzle.turn_sources(m, c)`: 후보 고르기 재료 (moving, fixed, src, tgt). core 조각은 빠진다. pole view도 이걸 쓴다.
  - `Piece.core`, `Puzzle.blockers()`: core는 `is_open`과 `turn_sources`에서 빠지고, `grip_pieces`(같이 도는 조각)에는 들어간다.
  - `facet_list(p)`: 조각의 facet 목록 (cut index, 꼭짓점 index), 조각에 캐시 (회전해도 안 바뀜).
  - `surface_patches(puzzle, internal)`: 회전으로 드러난 내부 면 (exact). 같은 초평면(pole v/d로 식별)에서 반대쪽 facet과
    꼭짓점 집합이 같으면 가려진 것. 짝 없는 facet만 초평면 위 3D 좌표로 옮겨 반대쪽 facet들과 차집합 (`split` 반복, bbox 필터).
    검증: 16-cell 90° 막는 stop 뒤 patch 104개, 모두 n·x = 2/3 위, 부피 합 2.469136 = 2(vol S - vol(S∩-S)) (단면과 중심 반전으로 따로 계산).
    약 0.9초.
  - 속도 (16-cell d=1/3에서 grip당 0.43초 → 0.11초, solved의 가장 무거운 grip도 0.13초. 결과는 최적화 전과 완전히 같음을 확인):
    - `Piece.side`: 좌표가 전부 rational이면 정수화한 꼭짓점(`_int_verts`, turn 때 무효화)으로 판정. 초평면 정수화는 `_int_scaled_cached`.
    - 후보 R 중복: R을 찾으면 그 R이 만족하는 (source, target) 짝 조합을 `covered`에 넣고, 이후 조합은 집합 조회로 건너뛴다.
    - 검사: `_FloatChecker`가 조각 대신 grip normal을 R^T u로 돌려서 numpy float로 한꺼번에 계산한다.
      |t| > EPS(1e-9)는 float 부호를 믿고, |t| <= EPS는 exact로 확인한다 (stop에서는 꼭짓점이 평면 위에 정확히 놓이므로 필요).
      t = 정수 / (L·r·s)라서 0이 아니면 |t| >= 1/(maxL·r·s)이다. 이 하한이 4·EPS보다 크면 |t| <= EPS는 exact로도 0이므로 확인을 생략한다.
      좌표 크기가 적당하다(float 오차 << EPS)는 가정이 있다. numpy가 없거나 좌표가 sympy면 순수 exact 경로를 쓴다 (결과 동일 확인).
    - `hyperplanes()`: rational이면 Fraction tuple을 hash해서 중복 확인.
  - builder: `hypercube_puzzle(n, dim)`, `cut_polytope(dim, outer, planes, grips)`, `helicopter_cube()`.
- `param.py` — 1-parameter symbolic 분석. t = √(AB)·tan(θ/2)로 잡아서 좌표가 QQ(t)의 element가 된다.
  t축을 critical point로 나눈 cell(점/구간)마다 exact 판정. `run`, `open_grip_table`, `jumbling_points`.
  - 주의: `jumbling_points`의 `exclude_t`는 회전 평면의 scale에 맞게 넘겨야 한다 (모서리 180° 회전이면 `(0,)`).
- `jumble_candidates.py` — 정다면체/정다포체의 rigid jumbling 후보를 float로 탐색. depth별 d filter(LP).
  - 600-cell은 `python jumble_candidates.py 600` (느림).
- `exp_3x4.py` — 3^4에서 θ 회전 뒤 grid 움직임 탐색. 인자 `[depth] [start] [end]`.
- `exp_heli.py` — Helicopter Cube 검증.
- `exp_16cell.py` — 16-cell 90° 막는 stop exact 확인. 인자 `[depth 분자] [depth 분모]`.
- `sim_poly.py` — 이전 polytope 시뮬레이터 API (참고용, 화면은 더 이상 안 씀). `Sim(num, den)`: `init_json`, `state_json`(조각별 orient + patches), `select`, `apply`, `undo`, `reset`.
  이때의 화면: 겉면만 (스티커 + 회전으로 드러난 내부 면) 4D perspective projection. 조각을 덩어리로 그리면 w 깊이가 다른 조각끼리 겹친다.
  스티커만 그리면 막는 stop 뒤에 구멍처럼 보인다: 단면 P∩H가 T_d 대칭뿐이라 막는 stop (O \ A₄ = 반사 × 중심 반전)이 단면을 뒤집고 H 위의 내부 면이 드러난다.
- `build_puzzle.py` — 퍼즐 정의 `puzzles/<id>.json` (법선 + 깊이) → 시뮬레이터용 퍼즐 파일 `web/puzzles/<id>.json` + 목록 `web/puzzles/index.json`.
  `python build_puzzle.py 16-cell 24-cell`. 새 퍼즐 = 정의 파일을 쓰고 이것만 돌리면 화면의 퍼즐 고르기에 나온다. 4D 만. 좌표에 √k 나 field 를 쓸 수 있다 (`field.py`).
  - 원칙 (사용자 확인): 퍼즐마다 다른 것은 모두 퍼즐 파일에 있고, `sim.py`와 `web/app.js`는 파일만 읽는다. 웹에서 바로 만들기는 하지 않는다 (만드는 데 오래 걸림).
  - 정의: `normals`, `d` (cap 각반지름의 cos), `d2` (= d², "1/12" → d = √3/6), `c` (m·x >= c) 중 하나 필수. 값 하나 또는 grip 별 목록. `colors`, `names`, `title` 선택.
    이름이 없으면 1~n, 색이 없으면 `auto_colors` (exp_colors 의 거리로 서로 먼 n 색, 같은 조각에 나오는 색끼리 멀게, 첫 grip 은 흰색).
    특수한 좌표 목록은 만들어 두지 않고 모두 입력받는다 (사용자 결정).
  - `splits` (선택): 조각을 더 쪼개기 `[{piece: [grip 이름들], normal, d}]`. piece = 정확히 그 grip 들에만 든 조각, 그 조각만 이 초평면으로 자른다. 배치의 rotation 으로 옮긴 것도 모두 자름 (`split_pieces`).
    grip 이 늘지 않는다.
  - `loops` (splits 가 있으면 만들 때 자동, `find_loops`): 맞춘 모양으로 돌아오면서 쪼갠 짝의 상대 위치를 바꾸는 수순. 모양의 BFS 에서 같은 모양에 두 길로 닿으면 하나 가고 하나 거꾸로.
    가능한 stop 은 모양에만 달려 있어서, 모양이 맞춘 모양이면 언제든 stop 계산 없이 이어 붙일 수 있다 (전체 회전으로 옮긴 것, 거꾸로 한 것도). 저장 전에 exact 로 다시 돌려 확인.
    쪼갠 짝의 종류가 모두 떨어지고 합동인 조각끼리 모두 자리를 바꿀 수 있으면 멈춘다.
  - 무리수 깊이: c_i = d_i|m_i| 가 무리수면 구를 키운다 (반지름² r2 = 1/c_0², 법선끼리 c 의 비는 rational 이어야 함). `FastSphere.r2`, 넓이와 화면 데이터는 단위 구 기준.
    확인: 16-cell √3/6 (560), √7/14 (720), 24-cell √2/4 (2304), 법선 길이가 다른 16-cell d2 = 1/4 (216) 에서 넓이 판정 vs exact 566 상태 불일치 0. 기존 두 파일은 완전히 같음.
  - 색 영역: 점 x 의 색 = (m·x)/c 가 최대인 grip (다면체 {m·x <= c} 의 radial projection, 깊이가 같으면 Voronoi, 벽은 늘 rational).
  - symmetry: 배치를 보존하는 rotation (`rotations`) 중 grip 을 고정하고 solved 의 `available_turns` 에도 있는 것 = 모양 보존 stop (scramble 용).
    solved 의 stop 이 모두 여기 들면 `blocking` = false (doctrinaire): scramble 버튼은 하나만, 모양 보존 회전만 한다.
  - 슬라이더의 범위와 처음 값 (`render.sliders`, 사용자 결정: 만들 때 늘 계산해서 파일에 저장, 화면은 읽기만):
    - 틈: `gap_limit` = 조각 틈 g 와 색 틈 g/2 를 같이 줄 때 첫 스티커가 사라지는 g. 스티커 종류 (경계 법선의 Gram) 마다 조건을 옮긴 영역이 비는지 bisection.
      16-cell 5.26°, 24-cell 4.26°, rectified 5-cell dual 11.12°. `gap_slider`: 끝 = 4/7 배, 처음 값 = 그 절반 (16-cell 에서 전에 정한 3°/1.5° 가 나오는 비율): 3°/1.5°, 2.4°/1.2°, 6.4°/3.2°.
      색 틈의 끝은 조각 틈의 절반, 처음 값 0.
    - 숨김 각도 (`hide_start`): 10° 로 뒤 cell 의 스티커가 반 이상 숨으면 10°, 아니면 뒤 cell 이 모두 숨는 가장 작은 각도 (1° 단위 올림, 틈은 처음 값).
      원점에 둘 cell 마다 보고 (rotation 으로 겹치는 것은 하나만) 가장 큰 값: 10°, 32°, 58°. JS 의 `maxDotOnRegion` 으로 따로 계산한 것과 같음 (31.20°, 57.84°).
      범위는 늘 0~180° (사용자 요청), 대신 눈금을 퍼즐에 맞춘다 (`setHideScale`): 처음 각도가 늘 슬라이더의 약 40% 자리.
  - 확인: 16-cell 은 이전 데이터와 같음 (넓이 데이터 전체, 스티커 320개의 조건, 모양 보존 회전, 무작위 120 상태의 solved, 화면의 꼭짓점·삼각형·숨긴 수, 이전 저장 상태 불러오기).
    24-cell d = 1/2: 조각 648, 스티커 1344, rotation 576, grip 마다 stop 23개 모두 모양 보존. 넓이 판정 vs exact 76 상태 불일치 0. 만들기 15초, 728KB.
    그 밖에 만들고 섞고 되돌려 solved 까지 확인 (파일은 안 남김): rectified tesseract 의 dual c = 5/4 (32 grip, jumbling), 깊이가 서로 다른 tesseract, 법선 길이 √2 인 24-cell.
- `field.py` — number field 의 exact 수 (좌표가 rational 이 아닐 때만). 연산은 sympy 의 ANP (사용자 제안: 이미 있는 것을 쓰기), 직접 만든 것은 부호와 입출력뿐.
  - sympy 의 `<`, `>` 는 실수의 순서가 아니다 (3 − √5 > 0 이 False). 근의 근삿값으로 부호를 정하고, 상쇄되면 정밀도를 올린다. rational 인 결과는 늘 Fraction 으로 바꿔서 `Num` 은 0 이 아니고, 그래서 반드시 끝난다.
  - 원칙 (사용자): 특수한 수는 만드는 쪽에서 입력하고 시뮬레이터는 파일만 읽는다. 정의에 "√5", "(1+√5)/2" 처럼 적으면 field 는 알아서 만들어진다 (√2 와 √5 를 같이 써도 됨, 4차).
    √ 로 못 쓰는 수는 `field: [{name, poly, near}]` (minimal polynomial 과 어느 실근인지) 로 입력한다. 연산을 코드로 받지는 않는다 (브라우저에서 퍼즐 파일의 코드를 실행하게 되므로).
  - 퍼즐 파일의 `fast.field = {mod, near}`, 수 = 계수들의 문자열 ("4/3 2"). 이것이 있는 퍼즐만 브라우저가 sympy, gmpy2 를 받는다.
  - 확인: Q(√5), Q(√2, √5), Q(2cos 40°) 에서 무작위 연산 9000개씩을 80자리 값과 비교 (값, 부호, 대소, ==, hash, 되읽기), 틀린 것 0.
- `web/depth.html` — 깊이 고르기 (`?puzzle=<id>`, 시뮬레이터 Puzzle 패널의 "Compare cut depths"). 축 (퍼즐 고르기 또는 직접 입력, √ 식 가능) → sweet spot 목록과 크기 곡선, 슬라이더로 면 하나의 모양을 바로 본다.
  4D 만. 법선 옆 다섯째 수 = 면까지의 거리 (안 적으면 모두 같음): 깊이가 이 비를 따르고 (d_i = d·k_i, 표시하는 d 는 첫 grip), 색 = (m̂·x)/k 가 최대인 grip. 계산은 float (후보 탐색). "Copy definition" = `build_puzzle.py` 가 읽는 정의 (d2 는 exact 분수, 법선의 √ 는 적은 그대로).
  - `web/depth-core.js` (DOM 없음, node 에서도 돎): critical d (법선 4개 이하의 Gram, 대칭 대표만), 면 하나의 스티커 (Voronoi cell 을 cut 으로 split), 조각 수, 가장 작은 조각의 inradius
    (조건을 ρ 만큼 옮긴 영역이 비지 않는 가장 큰 ρ, bisection). `web/depth-worker.js` = 곡선과 sweet spot (critical d 는 그 값과 ±2e-4, 구간마다 표본 + golden section). 면 하나의 스티커가 260개를 넘는 깊이부터는 안 본다.
  - sweet spot = 크기 곡선의 봉우리. 고립된 것 (0차원 flat, 그 값에서만 좋음) 은 세로선을 같이 그린다. 끌 때 critical d 6px 안이면 거기에 붙는다 (화살표 키는 안 붙음).
  - `puzzles/axes.json` = 퍼즐로 만들지 않은 축의 목록 (이 페이지에만 나옴). rectified 5-cell: 5-cell 꼭짓점 v 의 −v 5개 (팔면체, 거리 2, O1~O5) 와 v 5개 (사면체, 거리 3, T1~T5).
    사용자가 원한 것은 카탈란인 dual (`rectified-5-cell-dual`: 법선 v_i + v_j 10개, 이름 = ij, 면이 모두 같은 triangular bipyramid). 위의 것은 면이 두 종류인 uniform 쪽이다.
    깊이를 모두 같게 하면 bitruncated 5-cell 이 된다. d 별 조각 수를 S³ 표본 150만 점으로 센 것과 대조: 8개 중 7개 같고, 0.4 는 160 vs 157 (최소 크기 0.51° 라 표본이 놓친 것으로 봄).
    좌표에 √5 가 필요해서 (5-cell 은 Q⁴ 에 못 넣는다: 꼭짓점 4개의 Gram det = 5³·scale⁴ 이 제곱수가 아님) `field.py` 가 필요하다.
  - 대조: 위의 exact 조각 수 (16-cell 8개, 24-cell 4개, rectified tesseract 의 dual 2개) 와 critical d 7개, 최소 inradius 모두 일치. 축 120개 (120-cell) 는 약 11초, 슬라이더 한 번에 약 30ms (24-cell).
- `web/mesh.js` — 스티커 면의 메시 (`faceMesh`, `faceNormals`). app.js 와 depth.js 가 같이 쓴다.
- `sim.py` — 시뮬레이터용 Python API (구 모델). 브라우저는 `Sim.from_json`으로 불러오기만 한다. 특정 퍼즐에 대한 것은 없다.
- `web/index.html`, `web/app.js` — 시뮬레이터 화면 (three.js + Pyodide, CDN). `../cube.py`, `../sim.py`를 fetch해서 Pyodide에 넣는다.
  - 디자인 "관측 기구": 무대 #1d2436, 패널 차트 종이 #e9edf1, 먹 #1e2a3f, 황동 #a88236, 글꼴 IBM Plex Sans 하나. 화면 문구는 영어. 페이지 제목은 "Face turning 16-cell" (사용자 결정). 버튼과 도움말에서는 jumbling 대신 blocking / block some grips 라고 쓴다 (사용자 결정, 코드 이름은 그대로).
    다이얼 = 잡은 grip의 블록을 그린 공 + 금색 점 (축 끝점). pole 점/고리, 0~180° 눈금, Stops 표는 패널이 난잡해서 뺐다.
    배치 (사용자 결정, 디자인 점검): 다이얼 (`#dialbox`, "Turn" 제목 + ?)은 사이드바가 아니라 본체 오른쪽 아래에 떠 있고 grip을 잡았을 때만 보인다 (`buildDial`에서 hidden).
    사이드바 = Puzzle (Undo, Reset puzzle, Scramble 둘, 2열) → Grip → View (Reset view만 남김). 1440×900에서 스크롤 없음.
    본체 캔버스는 `#stage`에 absolute로 붙인다 (흐름에 두면 이전 크기 캔버스가 칸을 밀어서 창을 줄여도 안 줄었다). 다른 겹침 요소는 z-index 1, 로딩은 3.
    1024×768에서는 다이얼이 퍼즐 오른쪽 아래를 꽤 가린다 (미해결).
    공: 움직이는 조각의 스티커를 −m̂에서 stereographic projection (cap → 원점 중심 공, 반지름 ρ/(1+d)를 BALL_R로).
    m̂·x가 Stab(m)에서 불변이라 grip 회전이 공의 3D 회전 R3 = B R Bᵀ 그대로다. 공 겉면 = cut 구면 위의 스티커 면 (cap 경계에 걸친 색들).
    (선택한 grip을 본체 중앙에 두는 것과 같은 그림인데, 본체에서는 이웃 색 껍질이 중앙을 감싸서 다이얼에 따로 그린다.)
    그리기 (`buildBall`, 사용자 지적: 본체보다 거칠었음): 본체와 같은 shader (`onGPU`) 에 시점 행렬 [B; m̂] 만 다르게 준다. 전에는 JS 가 위치를 계산하고 삼각형마다 평평한 normal 을 썼다.
    세밀함은 본체의 단계 (본체 화면에서의 크기로 정함) 와 따로: 화면 모서리 길이가 `DIAL_EDGE` 이하인 첫 단계 (지금 세 퍼즐은 모두 0.16). 스티커를 6% 줄여 띄우던 것은 뺐다 (틈은 본체와 같음).
    만들기 1~6ms (삼각형 1.9만~2.7만), 틈을 바꾼 뒤 20ms.
    방향 맞추기 (`alignedBasis`): 다이얼 기저 = V4 Q 의 처음 세 행. Q = m̂ 을 화면 중심 c = V4[3] 으로 보내는 span(m̂, c) 평면 안의 최소 4D 회전
    (Q = I − (a+b)(a+b)ᵀ/(1+a·b) + 2baᵀ). 본체와의 차이는 boost(회전 없는 Möbius)뿐이라고 보고 측정했다: 본체 상의 공 중심을 구 맞추기로 잡고
    cap 안 점 4000개의 중심 방향을 Kabsch로 비교 → 남은 회전 0~3.5° (이전 Python 기저는 50~170°). 단 무한점 cell의 이웃 4개는 cap이 무한점에 닿아
    본체에서 공이 아니라 비교 불가 (화면으로는 잘 맞음, 사용자 확인).
    cap이 무한점을 품으면 (c·m̂ < −d) Q는 m̂ 을 무한점 −c 로 보낸다: 그 시점에서는 본체 상 = Bx/(1 − m̂·x), 다이얼 = Bx/(1 + m̂·x)로
    방향이 같아서 S² 로의 radial projection(색 배치)이 정확히 일치한다 (m̂ = −c 일 때 정확, 근처에서는 boost만큼 차이).
    c 쪽 규칙은 m̂ = −c 에서 평면이 안 정해지고 근처에서 크게 튀었다. 남은 불연속: cap 경계가 무한점을 지나는 순간 두 규칙이 바뀐다. 시점이 바뀌면 (`realignDial`, 휠/회전 중 제외) 다시 만든다.
    다이얼 카메라 = 본체 카메라에서 본체 속 공 중심을 보는 방향 (`mainBallCenter`: 경계 구면의 상 중심 n'/(d+n₄), n = V4 m̂), 같은 up, 조명은 카메라에 붙임.
    회전 애니메이션: 축 하나 위의 각도만 tween (90°에 약 300ms, reduced motion이면 생략). 처음 (0°에서) 은 (−180°, 180°]로 짧은 쪽,
    같은 축에서 항목을 옮기거나 취소할 때는 지금 보이는 각도에서 가장 가까운 같은 각도 mod 360 (`nearDeg`): 90 → 180 → 270 이 순서대로 돈다
    (전에는 270 = −90 이라 180 에서 270° 거꾸로 돌았다, 사용자 지적). 놓으면 어느 쪽이든 같은 exact R.
    공(ballGroup quaternion)과 본체(preview = Bᵀ R3(a, φ) B + mmᵀ/|m|²)에 같은 회전. 휠 항목에 올리면 그쪽으로 돌고, 놓으면 끝까지 돈 뒤 exact 적용.
    라벨은 대문자/가운뎃점 없이 문장형.
    사용법 설명은 화면에 늘 띄우지 않고 ? 도움말로 (사용자 결정): 본체 왼쪽 아래, Turn/Grip/View 제목 옆. 올리거나 포커스하면 뜬다 (CSS만, aria-describedby).
    패널 도움말은 제목 줄 전체 폭으로 펼친다 (패널 밖으로 잘리지 않게). "Holding grip ++++" 줄은 뺐다 (눌린 grip 버튼이 같은 정보).
    상태 문구도 뺐다 (사용자 결정): 휠 결과 안내 ("Release to turn …", 열리는 grip 수), "N pieces turn with this grip", 막힌 grip 알림.
    막는 stop 여부는 휠의 금색 테두리로만 보인다. 막힌 grip은 스티커를 눌러도 잡지 않는다. 계산 중 안내 줄 ("Finding stops …")도 뺐다: 계산 중에는 마우스 커서만 progress 로 바뀐다.
  - 본체 = S^3의 stereographic projection. view 좌표 w = +1 (처음엔 cell ++++ 중심)이 원점, 극 w = −1.
    극이 든 색(극에 가장 가까운 grip normal의 orthant)에 지금 들어가 있는 스티커만 숨긴다 (조각 단위로 숨기면 이웃 색까지 빠져 구멍이 남).
    View 패널의 "Cell at the origin" 버튼 = grip 마다 하나 (사용자 결정: 전의 "Cell at the back" 보다 직관적. 화면 가운데에 둘 cell 을 고르고, 무한점은 그 반대쪽 −m̂) (cell 이름 ++++ 등, 색 견본에서 바꿈: 숨김 기준은 색이 아니라 위치라서, 섞이면 색 견본이 틀린 정보가 된다).
    무한점 쪽에 있는 스티커는 색과 상관없이 숨긴다 (사용자 확인). 누르면 V4[3] = m̂ (그 cell 중심이 원점)으로, 나머지 행은 지금 시점에서 Gram-Schmidt해서
    옮긴다: 극 방향 a → b 를 span(a, b) 평면 회전으로 (정반대면 화면 세로 행 쪽 평면으로 넘김, 전에는 행 보간이 0을 지나 순간 이동), 남은 차이는 마지막 축을 고정하는 3D 회전이라 quaternion slerp, 380~600ms (각도에 비례), ease-in-out. 카메라는 건드리지 않는다.
    카메라 거리는 처음 한 번만 그림 전체에 맞추고 (`camDist0`), 그 뒤로는 자동으로 바꾸지 않는다 (사용자 결정: 시점 바꾸기, 숨김 각도 등). 예외: 창 크기가 바뀌면 (`resize`) 화면 비율에 맞는 처음 거리의 비 (`fitDist`, 세로·가로 시야 중 좁은 쪽)만큼 카메라 거리와 camDist0을 곱한다 (휠 확대 정도는 유지). Reset view만 카메라를 정면 + 처음 거리로 (420ms slerp). 지금 원점에 가장 가까운 cell이 눌린 견본으로 표시된다 (Shift 드래그 뒤에도 갱신).
    숨김 (사용자 확정): 스티커의 어느 부분이라도 무한점에서 n° 안이면 숨김 (투영하면 무한대로 뻗음) + 색 체크리스트에서 끈 색. 반투명 흐리기는 없앴다 (사용자 결정).
    n = View 패널 슬라이더 "Hide near infinity" 0~180° (16-cell 기본 10°, 사용자 요청으로 끝까지: 크게 하면 바깥 조각이 빠지면서 안쪽이 보인다).
    저장된 상태가 없을 때의 처음 값은 퍼즐 파일에서 읽는다 (`hide_start`, build_puzzle.py 항목). 저장은 각도로 한다 (`hide`; 전의 `s3` 는 옛 눈금의 자리로 읽음).
    잘게 잘린 퍼즐은 10° 로는 남은 뒤 cell 조각이 그림을 다 덮었다.
    눈금은 log 비슷하게 (사용자 요청): 슬라이더 u ∈ [0, 1] (값 0~1000) → θ = a((180/a + 1)^u − 1) (`hideOf`). a 는 처음 각도가 u = ln 6 / ln 91 에 오게 정한다 (10° 이면 a = 2).
    슬라이더 셋 모두 오른쪽에 값 표시 (`<output>`, `showSliderValues`, 10° 미만은 소수 한 자리).
    측정 (맞춘 상태, 뒤 cell ----, 틈 1.5): 0° → 0개, 2.9° → 6, 10° → 14, 17° → 14, 45° → 54, 180° → 320. 판정은 메시 꼭짓점이 아니라 그려지는 영역 전체 (틈 준 조건 `ocons`):
    `facet.js` `maxDotOnRegion(oc, p)` = S³ ∩ {w·x <= e} 위 p·x 의 최댓값. 최대점에서 등호인 조건 집합 A (|A| = 0~3) 마다 작은 구 S³ ∩ {W_A x = e_A} 위의
    stationary point (중심에서 p 를 projection 한 방향의 ±) 를 후보로, 나머지 조건을 만족하는 것 중 최대. 무한점을 품으면 1이라 각도와 상관없이 숨음. 스티커당 약 60µs.
    d = 1/2 에서는 cut 4개가 S³ 위 한 점에서 만나서 (0차원 flat) 영역이 한 점으로만 닿는 곳이 있어 (넓이 0) 엉뚱하게 가깝다고 나왔다.
    판정할 때 모든 조건을 1e-6 rad 안쪽으로 옮겨서 (d 를 critical 값에서 비킨 것과 같음) 해결. (1차 근사 cone 판정은 수치 오차에 민감해서 버림.)
    확인 (node, S³ 균일 샘플 40만 + 계산한 점 근처 국소 샘플): 계산이 샘플보다 멀다고 한 경우 0. 틈 > 0 (1.5/0, 1.5/0.5, 0.5/0) 에서는 샘플이 2° 넘게 먼 경우가
    모두 계산한 점 0.5° 안에 영역이 있었다 (샘플이 가는 부분을 놓친 것). 틈 0 에서만 70/2140 건이 0.5° 안에 영역이 안 보였는데 대부분 2~5° 안에서 나옴 (서로 접한 cut 구면의 cusp).
    측정 (맞춘 상태, 뒤 cell ----): 틈 0 이면 0°에서도 14개 숨김 (뒤 cell 중심 = 스티커 14개가 만나는 점), 틈 1.5° 면 0~1° 에서 0개, 3° 6개, 5° 이상 14개.
    카메라 맞추기의 반지름은 보이는 스티커의 꼭짓점만으로 JS 에서 한 번 계산한다 (`drawnRadius`).
    (이전) 뒤 cell 자리 흐리기 (orthant 꼭짓점 비율 f, alpha 1 − f(1 − 0.08))와 무한점 근접 흐리기 (10°→0, 15°→1 smoothstep)를 썼는데,
    막는 stop 뒤 반투명끼리 겹친 모습이 이상해서 (깊이 먼저 쓰기로 앞 껍질이 뒤를 가림 → 삼각형 정렬로 고쳐도) 버렸다. 그보다 전의 "뒤 cell 색은 어디서나 숨김"은 그 색이 안쪽으로 들어오면 구멍이 생겨서 버렸다.
    GPU: 회전, 투영, normal 은 vertex shader (`onGPU`, 재질의 onBeforeCompile). 꼭짓점마다 처음 4D 좌표 x4, 4D normal n4, (조각, 스티커) 번호를 메시가 바뀔 때만 올리고,
    프레임마다는 조각별 행렬 V4·preview·orient (`pieceTex`)만 보낸다. 색과 불투명도 = `stickerTex`, 숨김과 그룹 = index (바뀔 때만).
    normal: 면이 초평면 n̂·x = d 위에 있으므로 S³ 안의 normal = n̂ − (n̂·x)x, 화면에서는 미분 n' − y n_w (등각이라 정확히 수직). 삼각형 감긴 방향을 여기에 맞춘다 (`faceNormals`).
    숨김 판정 (`nearInfinity`): 영역을 품는 cap 으로 먼저 거르고 남은 것만 `maxDotOnRegion`, 무한점이 그대로면 지난 값. 매번 정확히 계산한 것과 76800건 대조, 다름 0.
    이전 (JS 가 꼭짓점을 매 프레임 다시 씀) 과 비교: 조명을 normal 과 무관하게 하면 픽셀 평균 차이 <= 0.001/255 (시점, 회전 중, hover). 조명은 조금 더 매끈하다 (삼각분할 줄무늬가 없어짐).
    시간 (Intel Arc 140T): 다시 그리기 JS 52ms → 0.4ms, 한 프레임 63ms → 5ms, 실제 화면에서 144Hz 그대로 (간격 최대 7.4ms).
    시점만 바뀔 때 다이얼 공은 다시 만들지 않고 돌린다 (`turnBall`, 기저가 B₀ → B 면 회전 B B₀ᵀ).
    그리기 그룹: 그룹 0 불투명 / 1 잡기·hover 로 흐려진 반투명 (alpha ≥ 0.12, 깊이 먼저 쓰기: 앞 껍질만 보임) / 2 아주 흐림 (그냥 섞기: 막처럼 뒤를 가리지 않게).
    회전 미리보기의 마지막 R = exact R (오차 0) 확인. `window.__hidden` = 숨긴 스티커 수 (확인용).
    스티커 경계 면은 chart loop를 THREE.ShapeUtils로 삼각분할하고, 4D 길이 0.16보다 긴 모서리를 같은 중점으로 쪼개며 구면 위로 올린다 (틈 없음).
    세밀함은 스티커마다 다르다 (사용자 요청: 크게 보이는 조각은 세밀하게, 작은 조각은 거칠게). 단계 LM = 0.32/0.16/0.08/0.04 (모서리 상한),
    경계 샘플 간격도 비례 (0.16 ↔ π/20). stereographic 배율이 1/(1 − p·x) 라 화면 모서리 길이 ≈ LM·f, f = 스티커 (단계 0 메시) 꼭짓점 배율의 80번째 백분위.
    삼각형 예산 145000 (균일 0.16 일 때 145384 와 같게) 안에서 모두 단계 0 에서 시작해 LM·f 가 가장 큰 스티커부터 한 단계씩 올린다 (`chooseLevels`).
    숨긴 스티커는 단계 0. 단계별 메시는 처음 좌표로 만들어 스티커마다 캐시 (틈을 바꾸면 비움). 다시 고르기는 멈춰 있을 때만
    (`relevel`: setState, 시점 이동 끝, Shift 드래그 끝, 숨김 각도 슬라이더 놓을 때; 회전·scramble 중에는 안 함).
    처음 시도 (가장 가까운 점의 배율로 목표 길이 0.24 맞추기, 단계 0.02 까지) 는 한쪽 끝만 무한점에 가까운 큰 스티커가 통째로 세밀해져 삼각형 138만 개, 4.8~12초.
    측정 (맞춘 상태, 뒤 cell ----): 단계별 스티커 수 약 [190, 95, 34, 1], 삼각형 13~15만, 처음 고르기 1.5초 (메시 생성), 캐시가 찬 뒤 시점 바꾸기 0.2~0.4초,
    meshBad 0. (삼각형 예산은 JS 로 그리던 때 정한 값이라 이제 늘릴 여유가 있다, 안 해 봄.) 캐시 상태에 따라 (실제 수 vs 어림) 같은 시점에서도 단계가 조금 다를 수 있다.
    normal은 같은 면 안에서 꼭짓점별 평균 (면 사이 모서리는 유지). 로딩 때 면마다 메시 넓이와 Python 넓이를 비교해 5% 넘게 다르면 `window.__meshBad`에 넣는다 (현재 0).
    틈 = S³ 위 측지 offset, 화면에서 계산 (`web/facet.js` = facet_region 의 JS 판 + offsetCons + stickerFaces). 데이터의 스티커마다 `cons`
    (스티커 다면체의 실제 facet 조건 [w0..w3, e, 색경계?]; 군더더기 조건은 offset 뒤에도 군더더기라 뺌). 슬라이더 (범위는 퍼즐마다, 여기 수는 16-cell) Gap between pieces 0~3°
    (기본 1.5), Gap between colors 0~1.5° (기본 0, 사용자 지정), 경계 한쪽당. 바꾸면 면 → 메시 → 버퍼를 다시 만든다 (`regap`). 끄는 동안 (input)은
    거칠게 (경계 샘플 π/8, 모서리 상한 0.45, 약 140ms, 넓이 확인 생략), 놓으면 (change) 정밀하게 (π/20, 0.16, 250~380ms, 그중 면 계산 66ms). JS 판 대조 (node, 틈 0/0, 1.5/0.5, 3/1의 스티커 960개): 면 수 3648 모두 같음, 넓이 차 최대 2e-15.
    극 S 를 고를 때 동점이면 float 순서로 다른 조건이 뽑혀 chart loop 좌표가 달라지는 면이 있다 (같은 영역). meshBad 0 (네 가지 틈).
    cons 에는 실제 facet 에 더해 스티커 영역에 모서리/꼭짓점으로만 닿는 grip cut 과 orthant 벽도 들어 있다 (7번째 값 = 1, `build_puzzle.sticker_cons`, 닿음은 exact:
    q ∩ H 가 q 의 face 이고 그 face 에서 min |x|² <= 1 <= max |x|²). 시작 상자 면은 뺀다 (구에 한 점으로만 닿고 이웃 없음).
    이유 (사용자 발견): 색 틈 > 조각 틈이면 색 벽에 모서리로만 닿는 스티커가 조각 틈만큼만 물러나 삐죽 나왔다 ("군더더기 조건은 offset 뒤에도 군더더기"는
    틈이 하나일 때만 맞다). 이런 조건은 자기 틈이 facet 틈의 최솟값 이하이면 군더더기라 (남은 점은 스티커 밖까지 그 최솟값 이상 떨어져 있음) `activeCons` 가 뺀다
    → 색 틈 <= 조각 틈 (기본 1.5/0 포함) 에서는 계산과 결과가 이전과 같다 (node 대조: 0/0, 1.5/0, 1.5/0.5 면 수 1216 같음, 넓이 차 < 2e-15).
    0.3/1.5: 면 1216 → 1600, 색 벽까지 최소 거리 (S³ 300만 점 표본) 이전 0.54° (1.5° 안의 점 8523개) → 1.5000° (0개). 면 계산 약 2.3배 (색 틈이 클 때만). 데이터 9초.
    숨김 판정 (`st.ocons`)에는 이 조건들을 넣지 않는다 (실제 facet 만 offset, 판정이 아주 조금 보수적). 넣었더니 조건 수가 평균 4.2 → 7~9.5 개가 되어
    maxDotOnRegion (부분집합 수가 조건 수의 세제곱으로 늚) 이 프레임당 15ms → 50~170ms, grip 드래그 미리보기 프레임이 거의 안 나왔다 (사용자 발견).
    숨긴 수는 그대로 (기본 틈, 2.9°/10°/45° → 6/14/54).
    조건 v·x <= e 는 v̂ 에서 각 β 밖이라는 뜻이고 offset 하면 cos(β+ε) 가 된다 (여전히 초평면). 교집합의 offset = 각 offset 의 교집합
    (바깥까지 거리 = 최솟값)이라 조건마다 따로 옮기면 정확하다. e = 0 (orthant 벽)은 색 틈, 나머지는 조각 틈. 회전과 commute 하므로 한 번만 계산.
    offset 뒤에는 접촉이 generic 해져서 `true_facets` 대신 모든 조건을 후보로 쓴다. 1.5°/0.5°: 스티커 320개 모두 남음, 면 수 1216 그대로,
    겉넓이 61~79%, meshBad 0, build 7.8초.
  - 파일: `../cube.py`, `../sphere.py`, `../sphere_fast.py`, `../sim.py`, `puzzles/<id>.json`을 fetch한다 (`DATA_FILE`, `?puzzle=<id>`, 기본 16-cell).
  - 퍼즐 고르기 = Puzzle 제목 줄 오른쪽의 목록 (바꾸면 `?puzzle=` 로 다시 불러옴, 상태는 퍼즐마다 저장). grip 이 많으면 버튼과 색 견본을 6칸, 8칸으로 (`fitPageToPuzzle`).
    처음 시점 (`frontView`) = 첫 grip 이 화면 가운데.
    로컬에서 고친 뒤에는 브라우저가 이전 `app.js` 를 캐시에서 쓸 수 있다 (강제 새로 고침).
  로컬 실행: 프로젝트 루트에서 `python -m http.server 8765` 후 http://localhost:8765/web/ (`.claude/launch.json`의 `puzzle-web`).
  - 조작 (축 + 각도 휠, 자유 드래그는 폐기 — 가능한 회전이 직관적으로 안 보였음): grip 버튼이나 grip 중심 점으로 grip 선택.
    stop R_k를 m^⊥ (다이얼 3D, R3 = B R Bᵀ)에서 축 a + 각 θ로 나누고 같은 축끼리 묶는다 (축 방향은 첫 nonzero 성분이 양수가 되게, 각도를 맞춰 뒤집음).
    잡은 grip 놓기: 눌린 grip 버튼을 다시 누르거나 Esc (`releaseGrip`).
    grip을 잡으면 본체에서 나머지 조각을 거의 투명하게 그린다 (GHOST = 0.025, depthWrite 없음; 4.5% 는 수십 겹이 쌓여 가운데가 뿌옇게 보여서 낮춤 (사용자 결정). 비교용 `window.__setGhost`). 삼각형을 도는 조각 먼저/나머지 뒤로 써서
    geometry group 두 개 (재질 배열). 클릭은 불투명한 스티커가 맞으면 그것을 먼저 고른다.
    잡은 상태 hover (관계 보기): 잡은 블록만 = 불투명, 둘 다 = 불투명 + 흰색 쪽 35% (`BRIGHT`, 다이얼 공에도), hover 블록만 = 0.3, 나머지 0.045.
    잡은 동안은 막힌 grip도 미리보기 (블록 = 스티커 중심이 cap 안인 조각, 걸친 조각은 근사).
    색 체크리스트 (본체 오른쪽 위, 사이드바는 스크롤이 생겨서 본체에 둠): 견본 16개 4×4 (grip 버튼과 같은 순서, 이름은 title),
    누르면 그 색 (원래 cell, 섞여도 따라감) 숨김/보임, Alt+클릭 = 그 색만, All = 전부 켜기, None = 전부 끄기 (토글 하나 대신 둘로 나눔, 이미 그 상태면 비활성). 숨김은 rebuild 의 hide 에 합침. 다이얼 공에는 적용 안 함.
    본체 화면의 스티커 hover 미리보기와 스티커 클릭으로 잡기는 뺐다 (사용자 결정: 마우스 움직일 때 거슬림). 미리보기는 grip 버튼이나 grip 중심 점에 올릴 때만.
    잡기 전 hover 미리보기 (이제 grip 버튼에서만): 스티커(클릭하면 잡힐 grip = 가장 깊이 들어간 grip)나 grip 버튼에 올리면 그 블록만 불투명, 나머지는 불투명도 0.3 (`HOVER_GHOST`).
    블록은 JS에서 계산 (스티커 중심을 orient로 돌려 m·x > c, Python 호출 없음). 잡기 전에는 막힌 grip 미리보기 없음. hover 중 클릭은 가장 앞 스티커 기준.
    반투명 순서 문제: 반투명 부분의 깊이만 먼저 쓰고 (`depthMesh`, colorWrite 없음, renderOrder 1) 같은 깊이에만 색을 섞는다 →
    픽셀마다 가장 앞의 반투명 껍질 하나만 보이고 그 뒤의 불투명 블록은 비친다 (깊이 기록 없이 섞으면 그린 순서대로 뒤죽박죽).
    (보류) 같은 grip을 잡은 동안 기준 위치 고정 (stop 절대 위치 집합은 그 grip만 돌리는 동안 불변이라 가능): 다른 축 위치로 갈 때
    실제 회전축이 고른 점과 달라 헷갈려서 하지 않기로 함 (사용자 결정). 공의 방향을 본체와 맞추는 것은 아래 방향 맞추기로 다시 시도함.
    축 양 끝점을 점으로 표시 (모양 구분은 없앴다, 각도는 휠에서 보임). 공과 같이 돌고, 뒤쪽 끝점은 흐리고 못 누름, 올리면 커짐.
    끝점을 누르면 그 자리에 휠: 항목 = 그 축의 stop, 위치 = 그 끝점에서 봤을 때 반시계 θ (−a 끝점이면 360 − θ). 막는 stop은 금색 테두리.
    끌면 가장 가까운 방향의 항목이 골라지고 본체와 다이얼에 미리보기, 놓으면 Python이 exact R 적용, 가운데서 놓으면 취소.
    글자 선택과 끌어 옮기기는 막는다 (사용자 결정): 선택된 것이 있으면 다이얼을 끌 때 브라우저가 drag and drop 을 시작해 pointercancel 로 회전이 끊겼다. 끊기면 취소로 처리 (`endWheel`). 입력칸과 오류 문구만 선택 가능.
    4D 전용 (Stab(m) = SO(3)). 3D면 축이 m 하나, 5D 이상은 축 + 각도로 표현 안 됨.
  - grip 중심 표시 (사용자 결정, `buildMarks`/`updateMarks`): m̂ 의 stereographic projection 자리에 중립색 점 + 이름.
    강조는 grip 버튼과 같은 규칙: 열린 점에 올리면 황동색 테두리 (점과 이름표), 잡으면 황동색 점 + 연한 금색 이름. 둘 다 가려져도 흐려지지 않고 크기는 그대로.
    cell 의 목표 색이 정해져 있지 않아서 색은 안 쓴다. 열린 grip = 채운 점, 막힌 grip = 빈 고리. 화면 크기 일정 (sprite, sizeAttenuation 없음).
    가려진 부분은 흐리게 비친다 (깊이 검사 없이 0.65 로 한 번 + 깊이 검사하고 1 로 한 번). 무한점에서 20° 안이면 안 그린다 (뒤 cell 은 늘 안 보임).
    View 의 체크박스 "Show grip centers" (기본 켬, 상태 저장에 포함). 화면에서 3px 안에 겹치면 하나만 그린다: 잡은 grip, 없으면 앞쪽 (정면 시점의 가운데: +++− 앞, ++++ 와 −−−+ 는 뒤).
  - 본체에서 grip 고르기 (사용자 결정, `markAt`/`hoverMark`/`clickMark`): 중심 점에서 화면 12px 안일 때만 (이름표는 제외, 겹치면 가장 가까운 점). 스티커에는 반응하지 않는다.
    올리면 0.1초 뒤 미리보기 (grip 버튼과 같음) + 손가락 커서, 누르면 잡고 잡은 점을 다시 누르면 놓는다. 4px 넘게 끌면 시점 회전.
    막힌 grip 은 못 누르고, 미리보기는 다른 grip 을 잡은 동안만. "Show grip centers" 를 끄면 같이 꺼진다.
  - Shift+드래그: 4D 시점 회전 (view 좌표 x-w, y-w 평면).
  - 상태 저장 (사용자 요청, localStorage key `fc16-state-v1:<퍼즐 id>`, 16-cell 만 이전 이름 `sphere_1_2.json`): 퍼즐 = undo history (`Sim.save_json`/`load_json`, R 은 Fraction 문자열,
    불러올 때 회전 행렬인지 exact 확인 뒤 처음부터 다시 돌림, 10수에 0.16초), 시점 = V4, 카메라 (방향, 중심, 처음 거리에 대한 비), 슬라이더 셋, 색 체크리스트.
    저장 = 바뀐 뒤 0.4초 (rebuild, setState, OrbitControls end) + pagehide/숨김. 불러오기 실패면 버리고 처음 상태. Undo 묶음도 그대로 돌아온다.
    확인: 막는 stop 6수 (9/16 열림) 뒤 다시 불러와 같음, Undo 동작, 카메라 방향/거리 같음.
  - Scramble (Puzzle 패널 버튼 둘, 사용자 결정): 둘 다 reset 후 시작, 애니메이션 없이 마지막 상태만 그린다. 누른 버튼 아래 진행 막대 (`--p`), 다시 누르면 멈춤.
    scramble 묶음은 `Sim.history[0]` (`Sim.scr`) 이고 Undo 로 되돌리지 않는다. 패널 순서: Scramble (한 줄) → Scramble without blocking (한 줄) → Undo | Reset puzzle.
    - 모양 보존 회전 200수 (`scramble_plain`, 50수씩 호출): 퍼즐 파일의 `symmetry`. 16-cell 에서는 부호 붙은 짝수 순열 D P D (D = diag(sign m), A₄ 의 11개).
      배열 전체의 symmetry 라 stop 계산이 필요 없다. 확인: 16 grip 모두에서 이 11개 = solved의 available_turns 중 모양을 보존하는 것 (exact R 집합 일치).
    - 쪼갠 조각이 있는 퍼즐 (파일의 `loops`) 은 Scramble 만 그 뒤에 모양이 돌아오는 수순 100번 (`scramble_loops`). without blocking 은 모양 보존 회전만이라 쪼갠 짝이 안 떨어진다 (사용자 결정).
      여러 수를 한꺼번에 돌릴 때는 `FastSphere.turn_all` (6수씩 합성을 먼저 구함, 하나씩 돌린 것과 orient 완전히 같음, 약 3배 빠름).
    - Scramble = 그 뒤 아무 stop 20수 (`scramble_any`: 열린 grip (직전 grip 제외) 하나의 available_turns 중 무작위, 막는 stop 만 고르지 않음, 사용자 결정).
      시간: CPython 0.14초 + 1.3초, 브라우저 4.7초. without blocking 은 0.8초.
    - 관찰: 섞을수록 열린 grip 이 줄어든다 (20수 뒤 7~9개).
  - 초기화 확인 창 (사용자 결정, `confirmLoss`, `<dialog id="confirm">`): Scramble 둘과 Reset puzzle 은 되돌릴 수 없어서 먼저 묻는다.
    돌린 수가 있거나 타이머가 가는 중이고 아직 안 맞췄을 때만. 맞춘 뒤나 scramble 직후 (첫 회전 전) 에는 묻지 않는다. 기본 포커스 = Keep going, Esc = 취소 (잡은 grip 은 유지). 타이머는 창이 떠 있는 동안에도 간다.
  - 좁은 화면 안내 (사용자 결정, `askSmallScreen`): 휴대폰 (터치 + 화면 짧은 변 < 600px) 은 Pyodide 를 받기 전에 전체 화면 `#gate` ("Continue anyway").
    가로로 돌리라고는 하지 않는다 (높이 약 400px 이라 다이얼이 거의 다 차지함). 폭 860px 이하 (세로로 쌓이는 배치) 에서는 위쪽 띠 `#narrow`:
    세로로 든 터치 기기는 "Turn your device sideways", 나머지는 "Make the window wider" (media query 만, 넓어지면 저절로 사라짐).
    Continue/Dismiss 를 누르면 localStorage `fc16-small-screen-ok` 로 기억한다.
  - 왼쪽 위 표시 (사용자 결정): "N of 16 grips open" 은 뺐다 (막힌 grip 버튼이 같은 정보). scramble 전에는 회전 수만 크게 (+ Solved),
    scramble 뒤에는 큰 글씨 = 타이머, 작은 글씨 = 회전 수. 타이머: ready (0:00.0 흐림) → 첫 회전 (`applyTurn`) 에서 시작 → 맞추면 멈춤 (황동색, "N turns, solved").
    Undo 해도 시간은 계속, Reset puzzle 은 끔. 저장/불러오기에 포함 (로딩하는 동안과 꺼진 동안은 세지 않음).
    회전 수 (`Sim._turn_count`): scramble 제외, 같은 grip 을 연달아 돌린 것은 한 회전 (R 이 m 을 고정하므로 도는 동안 cut 이 열려 있어 합성 R₂R₁ 이
    처음 위치에서 한 번에 가능한 stop 이다; HTM 의 R R = R2), 합성이 identity 면 0. Undo 는 기록에서 빼므로 수도 줄어든다. 기록 (history) 은 멈춘 단위 그대로.
- `sphere.py` — 구 모델. `SpherePiece`(solid cell P를 들고 다니고 `side()`만 스티커 기준으로 바꿈 → `Puzzle`의 is_open, turn_sources, available_turns가 그대로 동작),
  `meets_open_ball`(Wolfe min-norm-point, exact), `has_sticker`(min_Q|x|² < 1 < max_Q|x|²), `sphere_puzzle(dim, grips)`(상자 [-1,1]^D에서 시작, 스티커 없는 cell 버림),
  `sixteen_cell_sphere(d)`(m = (±1)^4, c = 2d, d = cap 각반지름의 cos). `_FloatChecker`는 구 조각이면 쓰지 않는다.
  `sixteen_cell_sphere_sq(d2)`: d가 무리수여도 d²가 rational이면 exact (c = 2, 구 반지름² = 1/d², `SpherePiece.r2`). FastSphere/sim은 아직 단위 구만.
- `exp_sphere16.py` — 구 16-cell의 d별 조각 수와 grip (1,1,1,1)의 stop 수. 인자 d 값들.
- `exp_sweet.py` — critical d (exact)와 구간별 최소 조각 크기. `Sampler`(S^3 고정 표본, d마다 θ 재사용), `min_size`(inradius, SLSQP로 다듬음).
- `exp_critical.py` — critical d마다 exact 퍼즐 (조각 수, stop, 막는 stop 뒤 열림)과 d×0.99, d, d×1.01의 최소 inradius.
- `sphere_fast.py` — 넓이 판정과 그리기 데이터 (float).
  - `facet_region(v, d, cons, loops)`: 초평면 위 (P ∩ H) ∩ S^3 영역. 다른 cut은 H 안 2-sphere 위의 cap 조건 → 경계 원을 잘라 남은 호들.
    넓이 = ρ² ∮ (X Y' − Y X') / (ρ(ρ+Z)) dt (영역 밖 점 S를 −Z 극으로, (1 − cos θ) dφ의 Stokes, Gauss-Legendre 12점).
    (u1, u2, N)은 오른손 좌표계여야 한다. 단위 테스트: cap, 1/4 구, 작은 구 위 cap 모두 해석값과 1e-15 수준 일치.
    loops=True면 S에서의 stereographic chart 좌표 loop와 chart→4D 복원 정보 (o, U1, U2, N0)도 준다.
    경계 호가 하나도 없으면 구 전체 또는 공집합인데, 실제로 구를 가르는 조건이 하나라도 남아 있으면 공집합이다
    (d = 1/2에서 facet이 구면과 점 3개에서만 닿는 조각이 있어, 전에는 구 전체로 세서 grip 넓이 합이 2.5배가 됐다).
    주의: 조각의 실제 facet에만 쓴다 (`true_facets(p)` = `facet_list`). split이 덧붙인 cut 중 꼭짓점/모서리/2-face에서만 닿는 평면은
    두께 0인 영역이라 엉뚱한 호와 음수 넓이가 나왔다 (렌더링의 떠 있는 sheet와 울퉁불퉁함의 원인). H 안에서 같은 원이 되는 조건은 하나만 남긴다.
  - `FastSphere`: 조각별 orient (exact)와 facet (처음 pole p0 = v/d, side, 넓이). grip 열림 = pole이 grip pole과 같은 facet 넓이 합 = 8πρ².
    조각이 grip 쪽인지는 스티커 안의 점 `sticker_anchor`로 (float). `available_turns`는 cube와 같은 짝짓기 (조건: q·p = q·q_u, |p| = |q_u|), 검사만 넓이.
    검사는 초평면 단위 (`_turn_checker`): 안 움직이는 facet 의 grip 별 넓이 합과, 움직이는 facet 을 같은 초평면끼리 합친 넓이를 한 번만 계산하고
    후보마다 초평면 몇십 개만 grip 과 비교한다 (조각 수와 무관). Gram 일치는 exact 내적 표로 먼저 거르고, 검사를 통과한 후보만 exact R 을 만든다.
    이전 코드와 같은 상태 109개에서 결과 (R, 열린 grip, aligned, 순서) 가 완전히 같음. 평균 시간 (동시에 여러 개 돌림): 16-cell d = 1/2 0.18 → 0.05초,
    24-cell d = 0.35 (조각 2304) 1.55 → 0.21초, rectified tesseract 의 dual d = 0.433 (3616) 약 33 → 1.4초 (최대 2.9초).
    `from_puzzle`, `to_data`/`from_data` (JSON).
- `exp_sphere_fast.py` — 넓이 판정 vs exact 판정 대조 (무작위로 돌리며 열린 grip과 stop 전체 비교).
  결과: d = 3/5, 1/3 각각 9개 상태, 대조 27건, 불일치 0.
- `exp_solved.py` — `Sim.solved` 검증.
  - 구 16-cell d = 1/2 에는 고정된 조각이 없다 (모든 조각이 grip 2~4개에 들어감, 사용자 지적). grip 은 공간에 고정이지만 cell 의 "목표 색"은 정해져 있지 않다.
  - solved = 회전 G 하나가 있어서 지금 겉모습 = G · (처음 겉모습). 같은 겉모습의 1색 조각끼리 바뀐 것도 solved (전의 `FastSphere.is_solved` 는 orient 가 전부 identity 여야 했다).
    G 의 후보: 겉모습이 드문 조각 하나 (ref) 를 골라, ref 와 겉모습이 회전 H 로 겹치는 조각 j 마다 G = O_j H (`_iso`, 16-cell 은 2색 조각이라 3개. 4색 조각은 경계 normal 이 rank 3 이라 안 씀). 비교는 Fraction 으로 exact, 한 번에 약 5ms.
  - 확인: 전체 회전 192개 모두 solved, 같은 겉모습 조각 교환 50개 solved, 한 조각만 다른 반례 297개와 solved 에서 한 수 184개는 not solved.
  - 도달 가능성 (모양 보존 회전만, randomized Schreier-Sims): 전체 회전 192개 중 96개는 도달함이 확실. 나머지 96개는 같은 겉모습 조각 둘을 바꾸는 것까지 허용해도 안 나옴 (위수가 무작위 하한이라 불가능의 증명은 아님). 막는 stop 을 거치는 경우는 확인 안 함.
- `classify.py` — 법선만으로 doctrinaire / bandaged / jumbling 판정 (구 모델, 차원 무관, exact, 수는 Q(√k)). `python classify.py [이름 일부]`, `list`. 직접 넣기: `classify(N)` (법선 길이가 모두 같고 깊이 d 공통).
  - 조각을 만들지 않는다: cut u가 cap v에 켜짐 ⇔ cos(u, v) > 2d² − 1, R 뒤 u가 열림 ⇔ R⁻¹u도 cut. d 구간마다 한 번 판정.
  - G_v = v의 rigid stop들이 만드는 group. G_v가 무한하면 jumbling, 유한하면 G_v로 옮긴 cut을 모두 추가하고 반복 (사용자 결정: 곱까지 추가, 추가한 것은 cut일 뿐 grip이 아님).
    3D는 SO(2)가 commutative라 R 하나씩만 봐도 되지만, 4D부터는 finite order끼리의 곱이 infinite order일 수 있다.
  - 위수: characteristic polynomial 계수가 algebraic integer ⇔ finite order (Kronecker). G_v 계산은 항상 끝난다 (Burnside-Schur).
  - jumbling은 한 cap 안의 원래 cut만으로 판정한다. 초평면 전체로 한 closure가 끝나지 않으면 "undecided" (실제로 필요한 cut은 초평면의 일부라서).
  - 검증: 기존 조각 모델의 `available_turns`와 R 집합 일치 (Helicopter 5개, rectified tesseract의 dual d = 0.433 에서 263개, truncated 16-cell의 dual d = 0.447 에서 439개).
- `exp_doctrinaire.py` — 구 16-cell이 bandaged 24-cell 퍼즐이라는 exact 확인 (normal 닫힘, split한 퍼즐의 stop, 조각이 갈라지는 수).
- `exp_colors.py` — 16색 고르기와 cell 배치 (사용자 요청: 비슷한 색이 너무 많았음). 결과는 `web/palettes.json` (cell 순서), 화면에서 `?pal=1|2|3`로 비교.
  - 색 거리: OKLab. Lambert 음영은 linear RGB × k 라 OKLab 벡터 전체가 k^(1/3) 배 → 거리 = 선분 {s v_i}, {s v_j} (s ∈ [0.45^(1/3), 1]) 사이 최솟값
    ("그림자 진 밝은 색 vs 빛 받은 어두운 색"). 후보 = sRGB 격자 (L 0.62~0.9, chroma 상한), max-min (greedy + 교체), 흰색 #f2f2ee 고정 (사용자 요청).
  - 조각의 색 조합 (d = 1/2): 1색 160 (cell마다 10), 2색 32 (부호 1개 다른 cell, 2D face), 4색 24 (edge를 공유하는 cell 4개). 같은 조각에 나오는 색 = 부호 1~2개 다른 cell 쌍 80개.
  - 배치 기준: 같은 조각에 나오는 색끼리의 거리만 (작은 값부터 사전식, 무작위 시작 300번 + 두 cell 맞바꾸기). 가장 비슷한 짝들은 부호 3개 다른 cell로 감.
    twin (조각의 색을 비슷한 색으로 바꾼 조합이 다른 조각) 은 기준에서 뺐다: 구분하려면 결국 한 칸 구분 (팔레트 최소 거리) 이면 충분하다.
    비교 (비슷한 짝을 반대편에 둔 표준 배치, 색 하나만 다른 twin / 비슷한 두 색을 가진 조각): 3×3×3 WCA 20/20, 0 · 3⁴ 72/72, 0 · 메가밍크스 0/50, 0 · FTO 0/18, 0 · 16-cell (정반대) 0/56, 0.
    cube 계열은 corner가 모든 반대 짝에서 하나씩 가져서 twin을 피할 수 없고, cross-polytope (FTO, 16-cell) 과 메가밍크스는 모든 색을 바꾼 twin (중심 반전) 만 남는다.
  - 결과 (가장 비슷한 두 색 / 같은 조각 색 최소): 이전 0.029 / 0.029, 후보 1 (채도 제한 없음) 0.089 / 0.093, 후보 2 (chroma <= 0.17) 0.075 / 0.079, 후보 3 (<= 0.13) 0.052 / 0.065.
    **후보 2로 결정** (사용자). 흰색이 ++++ 에 오도록 마지막 부호를 뒤집는 대칭을 적용 (부호 거리 관계 그대로) → `puzzles/16-cell.json` 의 colors.
- `exp_bfs16.py` — 16-cell shape state BFS. 조각 기하 집합을 key로 묶고 (움직임은 기하에만 의존), state마다 열린 grip 수와 grip별 움직임 수를 센다. 인자 `[max_depth] [depth 분자] [depth 분모]`.
- `exp_turns.py` — `available_turns` 검증: Helicopter Cube, 16-cell (solved와 90° 막는 stop 한 번 뒤). 인자 `[depth 분자] [depth 분모]` (기본 1/3).

## 지금까지의 결과
- **Helicopter Cube** (exact): θ = ±70.53° (cos 1/3), ±109.47° (cos -1/3)에서 인접 모서리 2개가 새로 열린다. 알려진 값과 일치하므로 판정 방법이 검증됨.
- **3^4** (exact): θ 회전 + grid 움직임 1개의 범위에서 grid가 아닌 jumbling 없음. 후보 탐색에서도 rigid jumbling 없음.
- **후보 탐색** (float, depth 0.9~0. 여기의 후보는 막는 stop 후보이고, jumbling인지 bandage인지는 따로 판정해야 한다):
  - 3D face-turning: 정이십면체만 후보가 있다 (44.48°, 75.52°(cos 1/4), 164.48°). 셋 다 위수가 무한하다 (exact, `classify.py`).
  - 4D: 5-cell, tesseract, 24-cell은 없음. 16-cell은 90°/180°. 120-cell은 후보 300~1260개.
    600-cell은 폭발적이다 (깊이 0.95에서 4020개, 0.9에서 22404개).
- **16-cell** (exact, depth 9/10, 조각 593개): n = (1,1,1,1) cell을 (1,1,-1,-1) 축으로 90° 돌리면 cos 0인 grip 6개가 모두 열린다
  (generic 각도에서는 축 방향 2개만 열림). 정사면체 cell이라 모양이 바뀐다 (shape-shifting). jumbling이 아니라 bandage다 (아래 구 16-cell).
- **`available_turns` 검증** (exact): Helicopter Cube (1,1,0) grip의 solved rigid stop = 180°, cos ±1/3 (±70.53°, ±109.47°) 5개. 알려진 값과 일치.
  모든 결과를 `turned` + `open_grips`로 교차검증했다 (R orthogonal, det 1, 열린 grip 목록 일치).
- **16-cell d=1/3** (exact, 조각 609개, 실제 퍼즐 후보):
  - solved에서 열린 grip마다 움직임 23개 = 정사면체 cell을 담는 정육면체의 rotation group O (24개)에서 identity를 뺀 것.
    A₄ 11개 (꼭짓점축 120° 8개, 모서리 중점축 180° 3개)는 symmetry 회전이라 grip 16개가 다 열린 채로 남는다.
    나머지 12개 (모서리 중점축 90°/270° 6개, 모서리 방향축 180° 6개)는 막는 stop이고 grip 8개만 열린다 (cos ±1/2 grip이 닫힘).
    모서리 방향축 180° 막는 stop은 이번에 새로 찾았다.
  - 90° 막는 stop 한 번 뒤: 열린 grip 8개 모두 다시 움직임 23개 (같은 O 구조).
  - BFS (`exp_bfs16.py`, shape state, 대칭으로 묶지 않음): depth 1 shape state 16개 (grip마다 막는 stop 12개가 모두 같은 모양), 모두 열린 grip 8개 × 23개.
    depth 2 새 shape state 1016개에서 중단 (state당 10~15초라 너무 느림). 다시 돌린다면 16-cell rotation 192개로 묶어야 한다.
  - "모든 상태에서 23개"는 확인하지 않았다 (많아야 23개인 것은 아래 bandaged 24-cell 항목). 시뮬레이터는 클릭할 때 `available_turns`를 계산하면 되므로(grip당 약 0.1초) 이 확인이 필요하지 않다.

- **구 16-cell** (exact, `exp_sphere16.py`): grip m 기준 다른 grip은 cos 1/2 (4개, m^⊥에서 정사면체 A), cos 0 (6개, 정팔면체), cos -1/2 (4개, 정사면체 B).
  cap 각반지름 α (cos α = d)에서 grip u의 cut이 m의 cap에 들어오려면 2α > ∠(m, u). 같은 level끼리만 맞물리므로 stop 후보는 O 안에 있다.
  O \ A₄는 정팔면체를 보존하고 A, B를 맞바꾼다 → 그게 막는 stop.
  | d | 조각 | stop | |
  |---|---|---|---|
  | 9/10 | 17 | 0 | d > √3/2: cap 안에 다른 cut 없음 |
  | 4/5 | 49 | 11 | √2/2 < d < √3/2: A₄만, 전부 16 열림 |
  | 3/5 | 169 | 23 | 1/2 < d < √2/2: 막는 stop 12개, 뒤에 12 열림 (cos 1/2만 막힘) |
  | 2/5, 1/3 | 592 | 23 | d < 1/2: 막는 stop 뒤 8 열림 |
  교차검증: 조각 수 = S^3 float 샘플링(30만 점)으로 센 cell 수. 막는 stop 한 번 뒤 열린 grip마다 다시 23개, `turned`+`open_grips`와 불일치 0.
- **구 16-cell은 jumbling이 아니라 bandaged 24-cell 퍼즐이다** (exact, `exp_doctrinaire.py`, 약 13초).
  - 이유: 막는 stop (O \ A₄)은 m 둘레의 cos 1/2 정사면체 A를 반대쪽 정사면체로 보내고, 그 normal은 좌표축 방향 ±2e_i다.
    grip normal을 모든 stop으로 돌려 모으면 (±1)^4 16개 + ±2e_i 8개 = 24-cell의 꼭짓점 24개에서 닫힌다 (|m|이 모두 2라 c = 2d도 같다).
    이때 m의 이웃은 정육면체 (cos ±1/2)와 정팔면체 (cos 0)라 O 전체에 invariant하다. 이 논증은 d와 무관하다.
  - 확인 (d = 1/2): 24개 cut으로 자르면 조각 216 → 648개. 모든 grip의 stop 552개 (24 × 23)가 cut 24개를 보존하고, 대표 grip의 stop 23개 뒤에 24개 grip이 모두 열려 있다.
    원래 조각이 갈라지는 수 (들어 있는 grip 수 기준): 2개 → 7 (32개), 3개 → 3 (96개), 4개 → 3 (4색 24개) 또는 1 (64개).
    d = 1/2에서는 grip 16개의 cap이 S^3를 덮으므로 cap마다 split한 것과 전체를 자른 것이 같다. 최소 inradius는 약 5°로 비슷하다 (float 표본).
  - 결과: 어떤 상태에서도 `orient`는 24-cell의 rotation group (576개) 안에 있어 상태가 유한하고, grip당 stop은 많아야 23개다
    (독립인 normal 두 개의 대응은 24쌍이고 O가 그 위에 simply transitive하다). "24-cell은 막는 stop 후보 없음"과도 맞다.
- **regular와 Catalan의 판정** (exact, `classify.py`, 구 모델, 모든 grip의 깊이가 같음). 이름은 퍼즐 (facet-turning) 기준:
  - doctrinaire (모든 깊이): 정사면체, 정육면체, 정팔면체, 정십이면체, 5-cell, tesseract, 24-cell.
  - 16-cell: √2/2 <= d < √3/2 doctrinaire, d < √2/2 bandaged (cut 24개).
  - 정이십면체: d < √(2/3) = 0.8165 jumbling (cos (3√5 − 1)/8 = 44.48° 등 무한 위수 stop 6개, 전의 float 후보와 일치), 그 위는 doctrinaire.
  - 120-cell: d < √3/2 jumbling, 그 위 (< 0.9511) 는 doctrinaire. 600-cell: d < 0.9758 jumbling, 그 위 (< 0.9908) 는 doctrinaire.
  - regular가 아닌 Catalan (mirror group으로 만드는 3D, 4D 전부): 맞물리는 cut이 생기는 순간부터 모두 jumbling.
    안 한 것: snub 계열 (3D 둘, snub 24-cell), grand antiprism, prism/duoprism의 dual, 깊이가 grip마다 다른 경우.
- **d sweet spot (구 16-cell):** 배열의 조합 구조는 grip 초평면들의 교집합 flat이 S^3에 접할 때만 바뀐다.
  c가 모두 2d라 flat 거리가 d에 비례하므로 critical d = 1/δ_F, d²는 rational. 0 < d < 1에서 7개:
  √3/2 (flat 차원 2), √2/2 (1, 2), √3/3 (1), 1/2 (0, 1, 2), √10/10 (1), √3/6 (0), √7/14 (0).
  크기 척도 = inradius (조각 안에 들어가는 가장 큰 구면 cap의 각반지름).
  - 차원 0 flat (4개 이상의 cut 구면이 한 점에서 만남)이 있는 critical d는 **양쪽 모두** 그 근처에서 작은 조각이 생기고 (4평면이 작은 사면체를 만듦),
    critical d에서만 사라진다 → 고립된 sweet spot. 차원 1, 2만 있는 것은 한쪽에서만 작은 조각이 생겨 그냥 구간 끝이다.
  | d | 조각 | 막는 stop 뒤 열림 | 최소 inradius (d×0.99 / d / d×1.01) | 스티커 |
  |---|---|---|---|---|
  | 1/2 | 216 | 12 | 0.32° / 5.26° / 0.33° | 5.26° |
  | √3/6 | 560 | 8 | 0.13° / 1.66° / 0.13° | 1.66° |
  | √7/14 | 720 | 8 | 0.11° / 4.17° / 0.11° | 3.85° |
  **d = 1/2로 결정** (조각 크기 우선; 막히는 grip 수는 취향 문제로 봄. 막는 stop 뒤 cos 1/2 grip 4개만 막힘). 시뮬레이터 데이터 `web/puzzles/16-cell.json`
  (조각 216, 스티커 320, 218KB). 넓이 판정 vs exact: d = 1/2, 3/5, 1/3 각 27건 불일치 0. 브라우저에서 90° 막는 stop 뒤 12/16 열림 확인.
  비교: d = 1/3 (이전 시뮬레이터)은 592개, 최소 inradius 2.08°. 1/2에서는 120° 떨어진 grip의 cap이 서로 접한다 (차원 2 flat도 같이 있음, 접점에 cusp).
  속도: 퍼즐 생성 0.2~0.4초, grip 하나의 stop 계산 0.2~0.6초 (solved). 막는 stop 뒤에는 grip당 1~3초 (검증 포함 시간이라 실제는 더 짧음).

- **rectified 5-cell dual, d = √6/6** (사용자 결정, `puzzles/rectified-5-cell-dual.json`, 좌표 Q(√5)): 조각 75, 스티커 180, 최소 inradius 11.9° (정확히 이 값에서만 좋음).
  solved 에서 grip 마다 stop 59개, 그중 5개만 모양 보존 (나머지는 grip 6개나 8개만 열림). cos −3/4 (138.59°) 처럼 무한 위수인 것이 있어 jumbling 이다.
  섞으면 열린 grip 이 3~4개로 준다. 열려 있지만 stop 이 없는 grip 도 나온다 (다이얼에 점이 없음).
  확인: 넓이 판정 vs exact 164 상태 (열린 grip), 36번 (stop 집합 전체) 불일치 0. 200 + 20수 섞고 거꾸로 돌려 solved, 저장/불러오기/Undo 같음. Scramble 은 브라우저에서 6~8초.
  후보 검사를 float cross product 로 먼저 하게 바꿔서 이 퍼즐의 stop 계산이 약 2배 빨라졌다 (이전 코드와 16-cell 514, 24-cell 257, 이 퍼즐 99번 비교, 다름 0).
- **rectified 5-cell dual, split** (사용자 제안, `puzzles/rectified-5-cell-dual-split.json`): 위 퍼즐의 3색 조각만 쪼갠 것. 2색과 1색은 안 쪼갠다 (사용자 결정).
  4면 3색 20개 → 사면체 + 삼각기둥, 3면 3색 10개 → 사면체 2 + 삼각기둥. 4면 4색 5개는 그대로. 조각 75 → 115, 스티커 300.
  새 사면체는 4면 4색 조각과 합동 (안쪽 normal 끼리 cos 1/6). 자르는 평면 = solved 에서 stop 뒤 이웃 grip 의 cut 이 오는 자리.
  막힘은 거의 그대로다: 1~8수 무작위 상태에서 막힌 grip 4970번 중 이 split 으로 열리는 것 20번 (float 표본). 나머지는 2색이나 1색 조각에도 걸린다. 여전히 jumbling.
  확인: 넓이 판정 vs exact 143 상태, stop 집합 11번 불일치 0. 섞고 거꾸로 돌려 solved, 저장/불러오기 같음, meshBad 0. 사용자가 그림에 그린 선과 같은 자리인 것을 같은 상태, 같은 시점에서 확인.
  - 쪼갠 짝은 두 종류 (A = 4면 3색의 사면체 + 기둥, B = 3면 3색의 사면체 2 + 기둥) 모두 떨어진다. 사면체 45개 (A 20 + B 20 + 4면 4색 5) 끼리, 기둥 30개끼리 자리를 바꾼다.
    저장된 수순 8개 (5수 2개, 6수 6개) 와 전체 회전으로 옮긴 것이 만드는 group 은 두 종류 모두 적어도 자리의 even permutation 전체 (사면체는 S45, orientation 은 안 셈).
  - 아무 stop 이나 고르는 scramble 로는 쪼갠 짝이 16~40수에 약 5% 만 떨어졌다. 그래서 (사용자 결정) loops 를 쓴다: 100번이면 95% 안팎이 떨어지고 grip 은 다 열려 있다.
  - 3D 의 비슷한 구조 (구 모델, 프로젝트에 파일 없음): Crazy Comet (= Curvy Copter Plus) 의 petal → 꼭짓점과 합동인 삼각형 + 나머지, 면회전 triakis tetrahedron 의 얕은 깊이 (0.6742 < d < 0.8704, 2색 18개 = 한쪽 끝 12 + 양쪽 끝 6).
    셋 다 모양이 돌아오면서 짝이 떨어지는 수순이 있다 (Comet 4수, triakis 4수 commutator, 이 퍼즐 5수, exact). Comet 은 도달하는 모양이 560가지 (전체 회전으로 묶음, float) 로 끝나고 나머지 둘은 계속 늘어난다.

## 알려진 한계 / 할 일
- `jumble_candidates.py`의 d filter는 돌리기 전 영역 S 기준이다. shape-shifting이 있으면 돌린 후 영역 R(S)가 중요하다
  (16-cell에서 cos -1/2 grip이 예상과 달리 열린 이유). 후보를 놓치지는 않지만 "맞물리는 cut 개수"가 부정확할 수 있다.
- 후보 개수는 cell symmetry로 동치인 것을 중복으로 센다. 양쪽 symmetry로 묶어서 정리해야 한다.
- 1024×768에서는 다이얼이 퍼즐 오른쪽 아래를 꽤 가린다.
- 다중 symbolic 각도(slack 누적)는 1차원 decomposition으로는 안 된다. Gröbner basis 등이 필요.

## 배포
- 저장소 `loocookie/FormalizedCube` (공개), GitHub Pages가 `main`의 루트를 그대로 올린다: https://loocookie.github.io/FormalizedCube/ (루트 `index.html`은 `web/`로 넘긴다).
- 서버 없음: 정적 페이지 + Pyodide(브라우저 안 Python, numpy 포함). `main`에 push하면 다시 배포된다.

## 실행 환경
- 외부 패키지: sympy (param.py, field.py), numpy와 scipy (jumble_candidates.py). cube.py는 표준 라이브러리만으로 돌고, numpy가 있으면 `available_turns`가 빨라진다.
