# DEVSIM upstream 제안 기록

opentcad가 DEVSIM 2.12.0을 쓰며 찾은 DEVSIM 쪽 결함이다. 올리는 때는 opentcad가 안정된 뒤 이슈 또는 PR로 한다(BRIEF 정한 것 "DEVSIM upstream"). 그때까지 재현 값과 근거를 여기에 지금 상태로 둔다.

## 1. Fermi.cc의 Joyce–Dixon 계수(src/MathEval/Fermi.cc, 2.12.0)

- 1차 계수가 `0.5*one_div_root_pi` = 0.28209다. 맞는 값은 1/√8 = 0.35355이고, 맞는 식은 주석 처리되어 있다.
- 큰 u 전개도 `three_quarters_pi`(3π/4)를 쓴다. 맞는 값은 3√π/4다.
- 재현: Fermi(0) 0.8004(정확 0.7651), Fermi(2) 3.166(정확 2.824), InvFermi(3.571) 2.2233(정확 2.4786).
- opentcad는 내장 Fermi/InvFermi를 쓰지 않고 Joyce–Dixon 근사와 Sommerfeld 전개를 자체 식으로 쓴다(`src/opentcad/physics/fermi_dirac.md`).
- 제안: 주석 처리된 계수를 되살리고 큰 u 상수를 고친다. 정확 F_1/2 수치 적분과의 대조 시험을 붙인다.

## 2. mos_physics.py의 Eparallel 도함수 누락(python_packages, 2.12.0)

- `CreateNormalElectricFieldFromCurrentFlow`(mos_physics.py:121-123)가 `Eparallel_ElectronCurrent`의 도함수를 Potential에 대해서만 만들고 `:Electrons@en<k>`·`:Holes@en<k>`(k = 0, 1, 2)를 만들지 않는다.
- 그래서 Klaassen.py:225-227 `Philips_VelocitySaturation`이 `diff`로 만든 `mu_vsat_e:Electrons@en<k>`·`:Holes@en<k>`가 모두 0이 되고, 요소 전자 전류 Jacobian의 Electrons 열이 틀린다.
- 증상: Newton 오차가 반복당 약 0.5–0.7배로 선형 감소하고, relative_error 1e-12에서 문턱 근처 100회에 실패한다.
- 빠진 여섯 도함수만 더하면 같은 해(전류 차 ≤ 7.1e-10)에 이차 수렴하고, L 0.5 µm sat 스윕이 1e-12에서 걸음당 7–18회로 끝난다(`src/opentcad/physics/velocity_saturation.md` 7절, opentcad `velocity_saturation.philips_fulljac`).
- 제안: 여섯 도함수를 더하는 패치와 유한 차분 Jacobian 대조 시험.

## 3. devsim_density_gradient의 2D edge 부피 계수(setup_edge_volume, 커밋 58bc1bb)

- 별도 저장소 devsim/devsim_density_gradient의 `setup_edge_volume`은 ½|∇ln n|² 항(edge 모델 `del_log_n2`)을 노드에 적분하는 edge 부피를 1D 0.5·EdgeCouple·EdgeLength, 2D 0.25·EdgeCouple·EdgeLength로 둔다. 2D 0.25는 이 항을 절반으로 센다. 맞는 값은 모든 차원에서 0.5다.
- 까닭: edge 하나는 기울기의 한 방향 성분(Δf/EdgeLength)만 담는다. 상자 방법의 Dirichlet 꼴 적분은 ∫|∇f|² dV ≈ Σ_edge EdgeCouple·EdgeLength·(Δf/EdgeLength)²이고(선형 f에서 텐서 격자·Kuhn 사면체로 정확), edge가 두 끝 노드에 주는 몫은 차원과 무관하게 EdgeCouple·EdgeLength/2다. 0.25 = 1/(2·dim)은 생성항 같은 등방 노드량의 box 부피 몫이라 기울기 제곱 항에 쓰면 1/dim배가 된다.
- 같은 함수는 DEVSIM 내장 이름 `EdgeNodeVolume`을 다시 정의한다. DEVSIM 2.12.0은 내장 `NodeVolume`을 solve 때 내장 `EdgeNodeVolume`에서 다시 평가하므로, 계수를 0.5로 고치면서 같은 이름을 쓰면 모든 노드 부피 적분이 2D에서 2배, 3D에서 3배가 된다. 1D와 2D 0.25는 내장 값과 같아 드러나지 않았다.
- 영향(opentcad S4-5, 3단계 소자 L 2 µm, V_d 0.05 V): 계수 0.25에서 V_th 이동 38.0 mV(어림 44.49 mV의 0.854배), 0.5에서 28.65 mV(0.644배), 계면 n 비 3.92e-3. 어느 쪽도 판정 창(0.3–3배) 안이라 판정만으로는 가를 수 없다.
- opentcad는 별도 이름 대신 dim × del_log_n2를 내장 EdgeNodeVolume으로 적분해 계수 0.5와 같은 값을 얻고, 1D·2D 균일 격자와 3D Kuhn 사면체에서 선형 f의 Σ_edge 항 = ∫|∇f|² dV(상대 1e-12)를 시험한다(`src/opentcad/physics/density_gradient.md`).
- 제안: 기울기 제곱 항을 dim × 항으로 두고 내장 EdgeNodeVolume을 쓰며(이름을 새로 만들지 않는 길이 상류에도 더 작다), 선형 f 대조 시험을 붙인다.

## 4. NaN 해를 수렴으로 돌려줌(src/Equation/Equation.cc:287–312, 2.12.0)

- 상대 오차 최대값을 `if (nrerror > rerr)`로 찾으므로 NaN이 비교에서 건너뛰어진다. 해가 NaN이 되어도 마지막 오차가 0으로 찍히고 solve가 converged True를 돌려줄 수 있다.
- 재현: 3D density gradient에서 drain 0.01 → 0.05 V 한 걸음(`docs/research/testing-basis.md` 6단계).
- opentcad는 solve 직전 해를 보관하고 해가 유한하지 않으면 그 해로 되돌린 뒤 미수렴으로 바꾼다(runner `_guarded`).
- 제안: 오차가 NaN이면 무한대로 두고 비수렴으로 끝낸다.

## 5. devsim_3dmos mos90.py의 Jacobian 열 인덱스(별도 저장소, 커밋 405b058)

- `source_ox`·`drain_ox` 쪽 Jacobian 열 인덱스가 `sieq[i]`로 쓰여 있다(맞는 값 `sieq[j]`).
- opentcad 6a 재현은 원본과의 비교가 목적이라 원본대로 둔다(`docs/research/testing-basis.md` 6단계).
- 제안: 인덱스를 고치는 이슈.

## 6. 원통 삼각형 노드 부피의 abs 식(src/GeomModels/TriangleCylindricalNodeVolume.cc calcCylindricalTriangleVolumeFlat, 2.12.0)

- 조각 회전체 부피에 abs((r₂ − r₀)² − (r₁ − r₀)²)를 쓴다. r₁ + r₂ < 2r₀이면 Pappus 값 π|r₂ − r₁|·z·(r₀ + r₁ + r₂)/3과 다르다.
- 재현(멀티셀 M1 긴 게이트 셀, 31,439노드): Σ CylindricalNodeVolume/영역 회전체 부피 − 1 = core +1.36e-2, ch +2.7e-3, tox +1.0e-3, nit +1.3e-3, box +1.6e-3, 노드 하나 최대 +67%. 메쉬를 반분하면 core +6.8e-3(O(h)). `tests/data/multicell/tiny-cyl.yaml`은 core 비 1.046이다.
- opentcad는 `cylindrical_node_volume`을 쓰지 않고 같은 분할(변마다 노드·변 중점·외심 조각)의 회전체 부피를 Pappus 정리로 계산해 `node_volume_model`에 넣는다(`src/opentcad/physics/cylindrical.md` 식 2, 영역 합 상대 2.2e-16). `tests/test_physics_cylindrical.py`가 이 결함이 남아 있음을 단언한다(상류가 고치면 시험이 알린다).
- 제안: 조각 부피를 Pappus 꼴로 고치고 영역 합 = 회전체 부피 대조 시험을 붙인다.

## 7. CylindricalEdgeNodeVolume의 @n0 덮어씀(src/GeomModels/CylindricalEdgeNodeVolume.cc calcEdgeScalarValues, 2.12.0)

- 함수 끝의 `SetValues(nv)`(노드 수 길이의 0 배열)가 `@n0` 값을 덮어 Σ(@n0 + @n1)이 회전체 부피의 약 0.5배다(edge 부피 합 상대 ≈ −0.49).
- 그래서 원통 edge 부피를 읽는 모델(충돌 이온화, density gradient, 요소 전류)은 원통에서 틀린다. opentcad는 edge·element 부피 파라미터를 설정하지 않고 그런 모델을 켜기 규칙 R12로 거부한다.
- 제안: `@n0`·`@n1`에 각자의 배열을 넣는 패치와 Σ = 회전체 부피 대조 시험.
