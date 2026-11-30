# Gmsh 텐서 단면과 Kuhn 순서 사면체 유도 노트

`gmsh_mesh.py`가 따르는 메쉬 방법이다. 2D 구조 YAML의 단면을 Gmsh transfinite로 메쉬하되 노드는 `structure.axis_nodes`(또는 그 `bisect`) 그대로 두고, 3D는 그 단면을 z로 `layers`층 쌓아 프리즘마다 사면체 3개로 나눈다. 단위는 cm(Gmsh 안에서는 µm, 파일은 `Mesh.ScalingFactor 1e-4`로 cm)다. 표기: 축 노드 `x_i`, `y_j`, `z_k = W·k/layers`(`k = 0..layers`), 칸 `[x_i, x_{i+1}] × [y_j, y_{j+1}]`, 격자 점은 번호 `(i, j)` 또는 `(i, j, k)`.

## 식 (1) 텐서 단면과 "Right" 대각선

노드는 영역 상자 안 축 노드의 텐서곱 `{(x_i, y_j)}`이다. 메쉬 선(`mesh.x`·`mesh.y`의 `at`) 격자 칸마다 그 가운데가 든 첫 영역(구조 파일 순서)의 geo 면을 하나 만들고, 면의 경계는 이웃 축 노드 쌍마다 직선 하나(`setTransfiniteCurve(c, 2)`: 곡선마다 노드 2개)다. 그래서 transfinite 면의 노드가 정확히 축 노드다. 칸 하나는 대각선 `(i, j)–(i+1, j+1)`로 두 삼각형이 된다.

    T_아래 = {(i, j), (i+1, j), (i+1, j+1)},   T_위 = {(i, j), (i, j+1), (i+1, j+1)}            (1)

Gmsh `setTransfiniteSurface(s, "Right", [P(i0,j0), P(i1,j0), P(i1,j1), P(i0,j1)])`(모서리 왼쪽 아래부터 반시계)가 이 대각선을 낸다. 이 대응은 Gmsh 내부 규칙이라 코드가 읽은 삼각형마다 식 (2)의 정렬로 확인하고, 어기면 `RuntimeError("단면 삼각형이 주 대각선이 아니다")`다.

두 삼각형은 직각삼각형이라 외심이 빗변(대각선) 가운데, 곧 칸 가운데다. 2D에서는 대각선 방향과 무관하게 box 방법 항등식(식 (3))이 정확하다(실측: 2D는 Left·Alternate·Right 모두 1.000000).

함정(계획 실측): transfinite 설정은 `gmsh.model.geo.mesh.setTransfinite*`로 **첫 `geo.synchronize()` 전에** 불러야 한다. `gmsh.model.mesh.setTransfinite*`를 쓰고 다시 `geo.synchronize()`하면 설정이 지워져 Frontal-Delaunay 비구조 메쉬가 된다(Si 8964 노드, 고유 x 7009개). `gmsh.initialize(readConfigFiles=False)`로 사용자 설정 파일이 메쉬 옵션을 바꾸지 못하게 한다.

## 식 (2) Kuhn 순서

단면 삼각형 꼭짓점을 키 `(i + j, i)`로 정렬해 `p0, p1, p2`라 한다. 식 (1)의 삼각형이면 `p0 = (i, j)`, `p2 = (i+1, j+1)`, `p1`은 `(i+1, j)` 또는 `(i, j+1)`이고, `p0 → p1 → p2`는 한 걸음마다 한 축으로 1씩 가는 단위 걸음 경로다(대각선이 반대인 "Left" 삼각형은 `i + j`가 같은 꼭짓점 둘이 생겨 경로가 아니다).

층 `k`의 꼭짓점을 `A_m = (p_m, k)`, 층 `k+1`을 `B_m = (p_m, k+1)`이라 하면 프리즘 `(p0 p1 p2) × [z_k, z_{k+1}]`을 다음 셋으로 나눈다.

    (A0, B0, B1, B2),   (A0, A1, B1, B2),   (A0, A1, A2, B2)                                   (2)

셋 모두 `A0 = (i, j, k)`에서 `B2 = (i+1, j+1, k+1)`까지 x·y·z를 한 번씩 걷는 단조 경로이고(z 걸음의 차례만 다르다), 부피는 각각 `Δx·Δy·Δz/6`, 합이 프리즘 부피 `Δx·Δy·Δz/2`다. 한 칸의 두 프리즘을 합친 여섯 사면체는 벽돌 `[x_i, x_{i+1}] × [y_j, y_{j+1}] × [z_k, z_{k+1}]`의 Kuhn(Freudenthal) 분할, 곧 주 대각선 `(i, j, k)–(i+1, j+1, k+1)`을 공유하는 단조 경로 여섯 개다.

옆면(사각형)의 대각선은 언제나 낮은 쪽 꼭짓점에서 높은 쪽으로 간다(`p0–p1` 면은 `A0–B1`, `p1–p2` 면은 `A1–B2`, `p0–p2` 면은 `A0–B2`). 이웃 프리즘도 같은 규칙이라 메쉬가 등각(conformal)이다. 전극·계면 면 삼각형도 같은 규칙으로 면 좌표 `(u, k)` 칸마다 `(u,k)(u+1,k)(u+1,k+1)`와 `(u,k)(u,k+1)(u+1,k+1)`로 만들어 사면체의 면과 맞는다. 노드 번호는 `(k, j, i)` 사전순이라 같은 입력이면 같은 파일이다.

`geo.extrude`는 쓰지 않는다: Gmsh가 프리즘을 나누는 방향은 단면 삼각형 번호에 따르고 Kuhn 순서가 아니어서 식 (3)이 깨진다(아래 표).

## 식 (3) box 방법 항등식과 Kuhn이 정확한 까닭

DEVSIM box 방법은 요소마다 외심으로 노드 몫(`NodeVolume`)과 edge 결합(`EdgeCouple`)을 만든다. 외심이 요소의 닫힌 영역 안(경계 포함)에 있으면 영역 Ω(부피 V, 차원 d)에서

    Σ_노드 NodeVolume = V,   Σ_edge EdgeCouple · EdgeLength = d · V                              (3)

이다. 둘째 식은 edge마다 결합 면(넓이 `EdgeCouple`)을 밑면으로 하고 높이 `EdgeLength/2`인 뿔 두 개(부피 합 `EdgeCouple·EdgeLength/d`)가 Ω를 빈틈없이 채운다는 뜻이다.

Kuhn 사면체가 정확한 까닭: 식 (2)의 모든 사면체는 꼭짓점이 한 벽돌의 꼭짓점이라 벽돌의 외접구 위에 있다. 그래서 외심 = 벽돌 가운데이고, 이 점은 모든 Kuhn 사면체가 공유하는 변(벽돌 주 대각선)의 가운데, 곧 사면체의 경계 위다. 외심이 요소 밖으로 나가지 않으니 식 (3)이 성립하고 음수 `EdgeCouple`도 없다(외심이 변 위라 결합이 0인 edge는 생긴다). 2D 단면(식 (1))의 직각삼각형도 같은 까닭으로 정확하다.

계획 실측(c25 단면, 층 5, W 0.5 µm): `Σ NodeVolume / V`(= `Σ EdgeCouple·EdgeLength / (3V)`).

| 단면 삼각형 | 3D 사면체 | Si | ox | 0 결합 edge(Si) |
|---|---|---|---|---|
| Left | Gmsh geo.extrude | 1.333327 | 1.316667 | 8666 |
| Alternate | Gmsh geo.extrude | 1.167712 | 1.168132 | 11590 |
| Right | Gmsh geo.extrude | 1.002090 | 1.020139 | 24549 |
| Left | Kuhn 순서(식 (2)의 정렬) | 1.333333 | 1.333333 | 25377 |
| Right | Kuhn 순서 | **1.000000** | **1.000000** | 66008 |

어느 경우에도 음수 `EdgeCouple`은 없었다. 그러니 음수 결합만 보는 검사(testing-basis 5단계 함정)로는 부피 오류를 못 잡고, 식 (3)의 비를 직접 봐야 한다. Left 단면에서 Kuhn 정렬을 해도 경로가 아닌 사면체가 생겨 4/3이 된다. 그래서 코드는 단면 삼각형마다 경로 조건을 검사한다.

출처: 계획 실측 기록 `.omo/records/m5-plan/m5-plan-measurements.md` 1·2절(atrium 기록), 스크립트 `.omo/records/m5-plan/proto3d.py`(`build_msh`·`_kuhn`)·`geomcheck.py`. Gmsh 4.15.2, DEVSIM 2.12.0.
