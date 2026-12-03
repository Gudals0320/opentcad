# 원통(축대칭 2D) 조립 유도 노트 (`cylindrical.py`)

구조 파일 `coordinates: cylindrical`인 2D 소자를 축대칭으로 적분한다. 좌표는 r = x(반지름, 축 x = 0), z = y다.
코드 주석의 `(식 N)`은 아래 식 번호다. 노드 부피 분할은 DEVSIM 2.12.0(GitHub v2.12.0rc2)
`src/GeomModels/TriangleCylindricalNodeVolume.cc` `calcTriangleCylindricalNodeVolume`(Copyright 2013 DEVSIM LLC, Apache-2.0)에서 왔고,
EdgeCouple·SurfaceArea는 DEVSIM 원통 모델(`TriangleCylindricalEdgeCouple.cc`, `CylindricalSurfaceArea.cc`)을 그대로 쓴다.

## (ⅰ) 식

**(1)** 축대칭 box 방법과 2π 규약. 방정식 ∇·F = G를 노드 i의 회전체 box Ω_i(축을 한 바퀴 돈 부피)에서 적분한다:
Σ_edges EC_ij·F_ij = G_i·V_i. EC_ij는 edge 수직 이등분선 조각의 회전면 넓이, V_i는 box의 회전체 부피다. 모든 측도가 한 바퀴(2π)를
담으므로 단자 전류는 A(라디안당 아님)다. 근거: n 1e17 Si 고리 저항(r 15–25 nm, 길이 1 µm, 1 mV)의 |I|/(q·μ_n·n·π(r₂² − r₁²)·V/L)
= 1.000000000000015(계획 실측 `.omo/records/mc-m1/proto_geom.json` resistor_cyl.ratio, 라디안당이면 6.283). 사각형 [r₁, r₂]×[z₁, z₂]의
회전체 부피는 V = π(r₂ − r₁)(r₂ + r₁)(z₂ − z₁)로 쓴다(r₂² − r₁²의 상쇄를 피하는 꼴, `revolved_volume`).

**(2)** Pappus 노드 부피. 삼각형마다 외심 C를 잡고, 변 (P_i, P_j)마다 중점 M에서 삼각형 (P_i, P_j, C)를 둘로 나눠 (P_i, M, C)는 노드 i,
(P_j, M, C)는 노드 j 몫이다. 두 조각의 (부호 있는) 넓이는 같고 A = ¼·s·(e × (C − M)), e = P_j − P_i, s = 삼각형 방향 부호다.
조각의 회전체 부피는 Pappus 정리로 V = 2π·A·r̄, r̄ = (r_k + r_M + r_C)/3이다. 노드 부피는 그 조각 부피의 합이다.
외심과 넓이는 삼각형 첫 꼭짓점 기준 상대 좌표로 계산한다(축에서 먼 셀의 상쇄를 줄인다). 부호 있는 넓이이므로 둔각 삼각형에서도
조각 부피의 합이 정확히 삼각형의 회전체 부피이고(Pappus는 부호 있는 넓이에도 선형), 영역 Σ V_i = 영역 회전체 부피다.
DEVSIM 내장 메셔의 직각 삼각형 텐서 메쉬에서는 외심이 빗변 중점이어서 노드 box가 축 노드 중점 사각형(영역 끝에서 자름)이 되고,
V_i = 그 사각형의 회전체 부피다(`midpoint_box_volume`, 기하 검사의 노드별 기준).

**(3)** EdgeCouple. DEVSIM `TriangleCylindricalEdgeCouple.cc`는 edge 중점 m과 외심 c를 잇는 수직 이등분선 조각마다
EC = π(r_c + r_m)·|m − c|를 더한다. 이것은 선분 [m, c]를 축 둘레로 돌린 원뿔대 옆넓이 2π·((r_c + r_m)/2)·|m − c|와 같으므로(Pappus의
넓이 정리) 근사가 아니라 정확하다. 직각 삼각형 텐서 메쉬에서 음수·무한 값이 없다(계획 실측 proto_geom.json min 0, finite).

**(4)** 전극·계면 넓이. DEVSIM `CylindricalSurfaceArea.cc`는 경계 edge (a, b)마다 π(r_a + r_b)·|b − a|/2를 두 노드에 나눈다. 전극 노드의 합은
회전면 넓이: 수평(z 고정) 경계 π(r₂ − r₁)(r₂ + r₁), 수직(r 고정) 경계 2π·r·(z₂ − z₁)이다. 계면도 같은 식이지만 전극에 속한
모서리 노드는 DEVSIM 메셔가 계면 노드에서 빼므로(interfaces.md 식 5) 계면 기대 넓이는 계면 노드의 z 구간(수직)·r 구간(수평)으로 잡는다
(proto_geom.json: 영역 z 구간 기준이면 ch_core −7.3e-3, 노드 구간 기준이면 0). 계면 식(DEVSIM `Interface.cc:416`)은 두 영역의
`surface_area_model`을 읽으므로 모든 영역이 같은 모델을 가리킨다.

## (ⅱ) DEVSIM 연결

| 무엇 | DEVSIM | 값 |
| --- | --- | --- |
| 반지름 축 | 전역 파라미터 `raxis_variable`, `raxis_zero` | `x`, 0 |
| EdgeCouple(식 3) | `cylindrical_edge_couple` → edge 모델 `CylindricalEdgeCouple` | 영역 파라미터 `edge_couple_model` |
| 경계 넓이(식 4) | `cylindrical_surface_area` → 노드 모델 `CylindricalSurfaceArea` | 영역 파라미터 `surface_area_model` |
| 노드 부피(식 2) | `node_solution` `PappusNodeVolume`(이 모듈이 계산해 넣는다) | 영역 파라미터 `node_volume_model` |

영역 파라미터 이름은 DEVSIM `src/Data/GlobalData.cc:424-431`, 영역별 읽기는 `src/Geometry/Region.cc:1458-1533`이다. 접촉 식
(`src/AutoEquation/ExprContactEquation.cc:61-63`)도 같은 파라미터를 읽어 단자 전류가 회전체로 적분된다(식 1).
명령 등록은 `src/commands/ModelCommands.cc:519-591`(2D 전용)이다.

### 쓰지 않는 것

- `cylindrical_node_volume`(`CylindricalNodeVolume`): 결함 F3 때문에 부르지도 연결하지도 않는다(아래).
- edge·element 부피 파라미터(`edge_node0/1_volume_model`, `element_node0/1_volume_model`, `element_edge_couple_model`)는 설정하지 않는다.
  DEVSIM 원통 edge 부피(`CylindricalEdgeNodeVolume`)는 결함 F5가 있고, 그 값을 읽는 모델(충돌 이온화, density gradient, 요소 전류·
  표면 이동도·속도 포화)은 원통에서 R12(`models.CYLINDRICAL_MODELS` 밖)로 거부된다. 원통에서 연 모델은 poisson, continuity, srh,
  mobility.constant이고 이것들은 노드 부피·EdgeCouple·SurfaceArea만 읽는다.

## (ⅲ) DEVSIM 결함 두 건(2.12.0)

- **F3** `src/GeomModels/TriangleCylindricalNodeVolume.cc` `calcCylindricalTriangleVolumeFlat`: 조각 회전체 부피에
  abs((r₂ − r₀)² − (r₁ − r₀)²)를 쓴다. r₁ + r₂ < 2r₀이면 Pappus π|r₂ − r₁|·z·(r₀ + r₁ + r₂)/3과 다르다. 재현(계획 실측 proto_vol.json,
  long 셀): Σ CylindricalNodeVolume/회전체 부피 − 1 = core +1.36e-2, ch +2.7e-3, tox +1.0e-3, nit +1.3e-3, box +1.6e-3, 노드 하나 최대 +67%.
  메쉬를 반분하면 core +6.8e-3(O(h)). 그래서 식 (2)를 직접 계산한다. 회귀 시험(`tests/test_physics_cylindrical.py`)이 이 결함이 남아
  있음을 단언한다(업스트림이 고치면 시험이 알려 준다).
- **F5** `src/GeomModels/CylindricalEdgeNodeVolume.cc` `calcEdgeScalarValues` 끝의 `SetValues(nv)`(노드 수 길이 0 배열)가 `@n0`을 덮어
  Σ(@n0 + @n1)이 회전체 부피의 약 0.5배다(proto_geom.json edge_node_volume_sum_rel ≈ −0.49). 위 "쓰지 않는 것"의 까닭이다.

## (ⅳ) 측정한 오차

- 영역 합(식 2, 할 일 3 첫 단계, `task-3-r0.json`): 평면 셀(cell-planar)을 x로 R0 옮긴 사본(raxis_zero 0, 24,898노드)에서
  Σ V_i/π(r₂ − r₁)(r₂ + r₁)h − 1은 R0 = 0.1 µm에서 |·| ≤ 2.2e-16, R0 = 1 µm에서 ≤ 1.1e-16. 제곱 꼴 π(r₂² − r₁²)h와 견주면
  ≤ 6.7e-16·≤ 9.3e-15(상쇄). 노드별 중점 사각형 회전체 부피와의 최대 상대 차는 1.4e-12(0.1 µm)·3.1e-12(1 µm)로, 좌표 float의
  반올림(간격 0.1 nm, r 1 µm)이 두 계산에 다르게 들어간 크기다. 기하 검사 허용치는 `GEOMETRY_REL_TOL` = 1e-9다.
- tiny-cyl(`tests/data/multicell/tiny-cyl.yaml`, 1,645노드): 영역·전극·계면 합 |·| ≤ 2.2e-16, 노드별 최대 2.1e-14.
- cell-long(31,439노드, 계획 시제품 셀): 합 |·| ≤ 2.2e-16, 노드별 최대 1.26e-12(위와 같은 반올림). 같은 셀에서 `node_volume_model`이
  내장 `CylindricalNodeVolume`을 가리키면 기하 검사가 core 비 1.013578로 멈춘다(F3, tiny-cyl은 core 간격이 커서 1.046).
- 시간: cell-long(31,439노드, 60,480삼각형) 전 영역 `node_volume` 2.1–2.8 ms(numpy 벡터화, 한도 2 s).
