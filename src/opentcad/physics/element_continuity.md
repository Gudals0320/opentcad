# 요소 기반 전자·정공 연속 유도 노트

`element_continuity.py`는 2D·3D 소자의 전자(`continuity.electron_element`)와 정공(`continuity.hole_element`) 연속 방정식을 edge 기반 flux에서 요소(삼각형) 전류 기반으로 바꾼다. 요소 전류에 속도 포화·표면
이동도 같은 요소 이동도를 곱하려면 edge가 아니라 요소 위에서 전류를 만들어야 하기 때문이다. 원본은 DEVSIM 2.12.0
(GitHub v2.12.0rc2) `lib/devsim/python_packages/mos_physics.py`의 `CreateElementElectronCurrent2d`(155-161),
`CreateElementElectronContinuityEquation`(13-26), `CreateElementContactElectronContinuityEquation`(30-41, Apache-2.0)이고
식 문자열·인자는 원본과 글자 단위로 같다. 정공 식(4-6)은 같은 파일 `CreateElementHoleCurrent2d`(164-170)의 식과
devsim_3dmos(커밋 405b058) `ieee/newmodels/mos_physics.py`의 `CreateElementHoleCurrent`(162-166), `CreateElementHoleContinuityEquation`(26-32),
`CreateElementContactHoleContinuityEquation`(45-52, Apache-2.0)이다.

## 1. 식

**식 1 (요소 전자 전류, Scharfetter–Gummel)** — mos_physics.py:155-161

J_n = q·μ·V_t / L · [ n_en1·B(v) + n_en1·v − n_en0·B(v) ]
(`ElectronCharge*<mobility>*EdgeInverseLength*V_t*kahan3(Electrons@en1*Bern01, Electrons@en1*vdiff, -Electrons@en0*Bern01)`)

edge 전류 식(`continuity.md` 식 2)과 같은 꼴이고, 노드 값 `n@n0`, `n@n1` 대신 요소의 두 꼭짓점 `Electrons@en0`, `Electrons@en1`을 쓴다.
`Bern01`, `vdiff`, `EdgeInverseLength`는 edge 모델이라 요소 식에서 요소의 해당 edge 값으로 평가된다. μ는 요소 이동도 모델 이름이다
(`mobility` 인자: 속도 포화 `mu_vsat_e`, 상수 `mu_n` 등). 모델 이름은 `element_continuity.CURRENT = "ElementElectronCurrent"`.
도함수는 Electrons, Holes, Potential 세 변수에 대해 `diff`만으로 만든다(`simplify` 없음). 도함수 이름은 요소의 꼭짓점마다
`<모델>:<변수>@enK`이고 K는 2D(삼각형) 0-2, 3D(사면체) 0-3이다(`model_create.create_element_model_derivative`, 원본 3dmos
`CreateElementModelDerivative`). 식 자체는 `@en0`·`@en1`(요소 안 한 edge의 두 끝)만 쓰므로 `@en2`·`@en3` 도함수는 0이고, DEVSIM이
요소의 각 edge에서 이 식을 평가하며 `@en0`·`@en1`을 그 edge의 두 끝으로 둔다. 2D의 모델 이름·식은 2.12.0 *2d 판과 바이트 단위로 같다.

**식 2 (요소 전자 연속 방정식)** — mos_physics.py:13-26

노드 i마다: Σ_요소 J_n·(요소 기여분) + G_n·NodeVolume = 0. DEVSIM `equation(...)`을 `element_model=<식 1의 모델>`,
`node_model="ElectronGeneration"`, `time_node_model="NCharge"`, `variable_update="positive"`로 부른다.

이 호출은 같은 이름 `ElectronContinuityEquation`을 **다시 정의**한다: 영역에 edge 기반 `ElectronContinuityEquation`이 이미 있고 이것이
그것을 바꾼다(DEVSIM이 "Replacing equation with equation of the same name" 경고를 낸다). `continuity.hole_element`을 켜지 않으면
정공 연속은 edge 기반 그대로다.
원본이 "정의 후 교체"를 밟으므로 N도 edge 기반 정의를 먼저 만든 뒤 이 호출로 바꾼다.

**식 3 (접촉 방정식)** — mos_physics.py:30-41

접촉 `<c>`의 `ElectronContinuityEquation`을 `node_model="<c>nodeelectrons"`(`contacts.md`의 접촉 전자 농도 경계 모델),
`element_current_model=<식 1의 모델>`로 다시 정의한다. 접촉 노드의 전류는 접촉에 이어진 요소 전류의 합이다.

**식 4 (요소 정공 전류, Scharfetter–Gummel)** — mos_physics.py:164-170, 3dmos newmodels/mos_physics.py:162-166

J_p = −q·μ_p·V_t / L · [ p_en1·B(v) − p_en0·B(v) − p_en0·v ]
(`-ElectronCharge*<mobility>*EdgeInverseLength*V_t*kahan3(Holes@en1*Bern01, -Holes@en0*Bern01, -Holes@en0*vdiff)`)

edge 정공 전류(`continuity.md`의 정공 식)와 같은 꼴이고 B(−v) = B(v) + v를 쓴 모양이다. 식은 2.12.0 vdiff 꼴이다: 3dmos는 `vdiff` 자리에
`EdgeLength*<전계>/V_t`를 받는다(전계가 `ElectricField`이면 같은 값). μ_p는 edge 정공 이동도(`assemble.names(spec).hole_edge_mobility`:
Klaassen `mu_bulk_h`, 상수 `mu_p`)이고 모델 이름은 `element_continuity.HOLE_CURRENT = "ElementHoleCurrent"`. 도함수는 식 1과 같다.

**식 5 (요소 정공 연속 방정식)** — 3dmos newmodels/mos_physics.py:26-32

`HoleContinuityEquation`을 `variable_name="Holes"`, `element_model=<식 4의 모델>`, `node_model="HoleGeneration"`,
`time_node_model="PCharge"`, `variable_update="positive"`로 다시 정의한다(식 2와 같은 "정의 후 교체").

**식 6 (정공 접촉 방정식)** — 3dmos newmodels/mos_physics.py:45-52

접촉 `<c>`의 `HoleContinuityEquation`을 `node_model="<c>nodeholes"`, `element_current_model=<식 4의 모델>`로 다시 정의한다.
조립(`assemble.drift_diffusion`)은 `continuity.hole_element`이 켜져 있으면 전자와 같은 반도체 영역·모든 옴 접촉에 식 4-6을 건다.
`continuity.hole_element`은 `continuity.electron_element`이 필요하다(카탈로그 requires).

## 2. 이산화

요소 전류는 삼각형 하나당 값 하나이고 노드마다 이어진 요소의 기여를 DEVSIM이 모은다. edge 기반 방식은 노드 사이 edge flux만으로
전류를 표현하는 반면, 요소 방식은 삼각형 안에서 전류 벡터를 한 번에 만들어 전류 방향 전계(`current_direction.md`)와 맞는다.
3D에서는 요소가 사면체(꼭짓점 `@en0..@en3`, edge 6개)이고 같은 식을 각 edge에서 평가한다. 전류 방향 전계는 2D 전용이라
3D에서는 요소 이동도가 없는 조합(bulk 이동도 + 요소 전자·정공 연속, 6a `--model bulk`)만 열린다. 조립은 전류 방향 전계를
그것을 읽는 모델(표면 이동도·속도 포화)이 켜졌을 때만 만든다(식 1·4에는 들지 않는다).

## 3. DEVSIM 원본 함수·줄

| 우리 함수 | 원본 함수 | 원본 줄 |
| --- | --- | --- |
| `create_electron_current` | `CreateElementElectronCurrent2d` | mos_physics.py:155-161 |
| `create_electron_equation` | `CreateElementElectronContinuityEquation` | mos_physics.py:13-26 |
| `create_contact` | `CreateElementContactElectronContinuityEquation` | mos_physics.py:30-41 |
| `create_hole_current` | `CreateElementHoleCurrent2d` / 3dmos `CreateElementHoleCurrent` | mos_physics.py:164-170 / newmodels/mos_physics.py:162-166 |
| `create_hole_equation` | 3dmos `CreateElementHoleContinuityEquation` | newmodels/mos_physics.py:26-32 |
| `create_hole_contact` | 3dmos `CreateElementContactHoleContinuityEquation` | newmodels/mos_physics.py:45-52 |

## 4. 파라미터

이 모듈이 직접 읽는 파라미터는 `ElectronCharge`, `V_t`뿐이다(식 1·4). 이동도 파라미터는 부르는 이동도 모델의 노트에 있다.

## 5. 원본과 다른 점, 사람 결정

- 다른 점: 함수 이름 snake_case, `ds` 첫 인자, 모듈 수준 devsim import 없음. 정공 전류는 3dmos의 전계 인자 대신 2.12.0 vdiff 꼴(식 4).
- 사람 결정 Q1(접촉 범위): 원본 예제 kla는 요소 전자 접촉 방정식을 `body`·`drain`·`source`에만 건다(gmsh_mos2d_kla.py:144-147, gate 접촉은
  edge 기반 그대로). opentcad는 요소 전자 연속을 켜면 그 영역의 **모든 옴 접촉**에 `create_contact`를 건다. 이 결정은 조립 단계(`assemble.py`)에서
  이루어지고, 이 모듈의 `create_contact`는 접촉 하나에 방정식을 건다. kla에서 gate 전자 전류만 원본과 식이 다르다(gate 접촉 전자 전류 ~1e-30 A/cm). 정공 접촉(식 6)도 같은 규칙을 따른다.
- 이상한 점: 원본 예제는 `ElementElectronCurrent`로 영역마다 출력용 모델(`magElementElectronCurrent`, `vector_element_model`)을 만든다.
  이 모델들은 방정식에 들어가지 않고 이 모듈도 만들지 않는다.
