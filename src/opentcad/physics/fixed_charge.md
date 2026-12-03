# 절연체 고정 부피 전하 유도 노트 (`poisson.create_insulator(fixed_charge=True)`, `structure/charge.py`)

질화막 같은 절연체 영역에 포획된 고정 부피 전하(전하 포획 셀의 trap 전하)를 Poisson 방정식의 노드 항으로 넣는다.
구조 파일 `charges`(상자마다 영역·x·y 구간·부호 있는 농도 conc, cm^-3)가 입력이다. DEVSIM 원본 예제에는 없는 이 저장소의
추가이고, 동작하는 참조 구현은 계획 단계 시제품 `.omo/records/mc-m1/proto_common.py` `add_fixed_charge`·`proto_vol2.py`
`overlap_volume`이다. 코드 주석의 `(식 N)`은 아래 식 번호를 가리킨다. 기호: ψ 전위(V), ε `Permittivity`(F/cm),
q = `ElectronCharge`(1.6e-19 C, `params.CONSTANTS["q"]`, docs/testing.md §0.1), N_t 고정 전하 농도(cm^-3, 부호 있음).

## (1) 절연체 Poisson

∇·(ε∇ψ) = −ρ,  ρ = q·N_t

N_t > 0은 양전하(정공 포획·이온), N_t < 0은 전자 포획이다. 반도체 식(poisson.md 식 1)에서 캐리어·도핑을 뺀 꼴이다.

## (2) box 방법 이산화

노드 i의 잔차(poisson.md (ⅱ)와 같은 꼴):

Σ_j ε·(ψ_i − ψ_j)/L_ij · EdgeCouple_ij + (−q·N_t,i)·NodeVolume_i = 0

노드 모델 `PotentialFixedCharge` = `-ElectronCharge*FixedCharge`이고 `PotentialEquation`의 `node_model`이다(poisson.md 식 5b).
반도체 `PotentialNodeCharge` = −q·(p − n + N)와 같은 부호 규칙이다(전하 밀도/q 앞에 −q). `FixedCharge`는 노드 해(값 고정,
풀지 않음)이므로 Potential 도함수는 0이다(`create_node_model_derivative`가 0을 만든다). 원통 소자에서 NodeVolume 자리는
영역 파라미터 `node_volume_model`이 가리키는 Pappus 부피다(cylindrical.md 식 2).

## (3) 겹침 가중 노드 값과 총전하 보존

노드 box B_i = 영역 노드의 축 좌표 중점 사각형을 영역 상자로 자른 것(직각 삼각형 텐서 메쉬의 Voronoi 칸, cylindrical.md 식 2의
검사 기준과 같은 칸)이다. 측도 V(·)는 직교 2D에서 넓이, 원통에서 회전체 부피 π(r₂ − r₁)(r₂ + r₁)Δz다. 전하 상자 b(농도 c_b)마다

N_t,i = Σ_b c_b · V(B_i ∩ b) / V(B_i)

이다(`structure.charge.node_charge`). 증명: 노드 부피가 V_i = V(B_i)이면(직교는 DEVSIM NodeVolume이 정확히 이 넓이, 원통은
Pappus 부피가 이 회전체 부피, cylindrical.md 식 2) Σ_i N_t,i·V_i = Σ_b c_b Σ_i V(B_i ∩ b) = Σ_b c_b·V(b)다. 노드 box들이 영역을
겹침 없이 덮고 b가 영역 안에 있기 때문이다(validate가 본다). 따라서 총전하 Σ q·N_t,i·V_i = Σ_b ρ_b·V(b)가 상자 끝이 노드
위에 있든 없든, 메쉬를 이분해도 반올림 수준에서 성립한다. `run/device._set_fixed_charge`가 상자마다 이 등식을 상대
`GEOMETRY_REL_TOL`(1e-9)로 검사하고 `geometry_check["charge_total"]`에 상대 오차를 남긴다(conc 0 상자는 |Σ|가 정확히 0).

도핑(structure/doping.py)의 닫힌·반열린 구간 규칙(노드가 상자 안이면 전부, 밖이면 0)을 쓰지 않은 까닭은 총전하가 메쉬에
따라 틀리기 때문이다(proto_vol2.json, 질화막 게이트 구간 상자의 Σ N_i·V_i / (N·V_box) − 1):

| 셀 | 겹침 가중 | 닫힌 구간 | 반열린 구간 |
| --- | --- | --- | --- |
| long | +5.6e-15 | +1.0e-3 | −5.2e-4 |
| long bisect | +5.3e-15 | +5.1e-4 | −2.6e-4 |
| short | +4.4e-15 | +1.5e-2 | +4.6e-4 |
| 평면 극한 R0 10 µm | +1.3e-12 | +1.0e-3 | −5.2e-4 |

전하 상자 판정은 노드 해 값으로만 한다. 잔차 식에 `ifelse` 같은 불연속 스위치를 넣지 않는다(계획 R9).

## (4)–(6) ΔV_th 해석식(검증 기준)

게이트 전위 기준, 채널이 같은 상태(같은 표면 전위·채널 전하)일 때 고정 전하가 옮기는 문턱 전압이다.
`.omo/records/mc-m1/analytic.py` 독스트링과 같은 식이다.

**(4)** 원통(축 r = 0, 질화막 r_a..r_b, 게이트 r_g, 바깥은 차단 산화막). 질화막 안 반지름 r까지 단위 길이당 포획 전하
Q_enc(r) = ρ·π(min(r, r_b)² − r_a²)(r ≥ r_a). 채널 쪽 전하가 그대로이면 r_a 바깥의 전위차 변화는 가우스 법칙으로

ΔV_th = −∫_{r_a}^{r_g} Q_enc(r) / (2π ε(r) r) dr

**(5)** 층마다 ε가 상수이면 닫힌 꼴은

ΔV_th = −ρ/(2ε_N)·[(r_b² − r_a²)/2 − r_a²·ln(r_b/r_a)] − ρ(r_b² − r_a²)/(2ε_ox)·ln(r_g/r_b)

**(6)** 평면 극한(질화막 두께 t_N, 차단 산화막 t_b):

ΔV_th = −ρ·[t_N²/(2ε_N) + t_N·t_b/ε_ox]

적용 조건: 게이트가 충분히 길어 게이트 아래가 반경(두께) 1D, 전하가 게이트 아래 스택 안, 채널이 같은 정전류 상태.
tiny-cyl(r_a 30, r_b 36, r_g 44 nm, ε_N = 7.5ε₀, ε_ox = 3.9ε₀)에서 N_t = −1e19 cm^-3이면 식 5가 +2.2506 V, 식 6 평면 근사가
+2.6590 V다(원통/평면 0.846, 평면 근사로는 원통 셀을 판정할 수 없다). 시험 구조 `tests/data/multicell/tiny-cyl-qm1e19.yaml`의
gate 스윕 시작은 이 값으로 정한다.

## (7) 떠 있는 몸체 수렴 함정과 H-10b

body 전극 없는 p 몸체(수직 gate 셀)에 음의 고정 전하를 두면 0 V 열평형은 평탄대·축적 쪽이다. 이때 열평형 다음 첫 바이어스
변경(drain 0.2 mV나 gate 0.1 V)이 rel 1e-12에 닿지 못한다(원통·직교 모두, 갱신량 정체 또는 반복당 0.99배 선형 수렴, draft F15).
rel 1e-6·abs 1e13으로 늦춰도, 게이트를 먼저 올리는 DD ramp도 실패했다. 열평형(전위만 → 드리프트-확산)을 gate = 예상 V_th − 0.3 V에서
바로 풀면 측정한 열두 경우가 모두 수렴했다:

| 열평형 gate | 결과(draft F15) |
| --- | --- |
| 0 V(음의 전하) | 첫 바이어스 변경에서 실패 |
| V_th − 0.3 V | 12/12 수렴 |
| V_th − 0.65 V, V_th − 0.73 V | 실패 |
| 0 V(양의 전하, 반전 쪽) | 수렴 |

원인 가설은 떠 있는 몸체의 정공 준페르미 모드가 거의 특이하다는 것이다(DEVSIM 상대 오차 = |δ|/(|x| + 1e-10),
src/Equation/Equation.cc:302). 그래서 구조 검사 H-10b는 oxide gate이고 (원통이거나 charges가 있으면) gate 스윕이 0이 아닌
from에서 시작하는 것을 받는다(validate.py `_gate_restart`).

## 쓰지 않는 것

반도체 영역 전하(검사가 거부), 면(계면) 전하, 3D·Gmsh 메쉬의 전하.
