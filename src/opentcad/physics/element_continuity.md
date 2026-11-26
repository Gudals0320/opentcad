# 요소 기반 전자 연속 유도 노트

`element_continuity.py`는 2D 소자의 전자 연속 방정식을 edge 기반 flux에서 요소(삼각형) 전류 기반으로 바꾼다. 요소 전류에 속도 포화·표면
이동도 같은 요소 이동도를 곱하려면 edge가 아니라 요소 위에서 전류를 만들어야 하기 때문이다. 원본은 DEVSIM 2.12.0
(GitHub v2.12.0rc2) `lib/devsim/python_packages/mos_physics.py`의 `CreateElementElectronCurrent2d`(155-161),
`CreateElementElectronContinuityEquation`(13-26), `CreateElementContactElectronContinuityEquation`(30-41, Apache-2.0)이고
식 문자열·인자는 원본과 글자 단위로 같다.

## 1. 식

**식 1 (요소 전자 전류, Scharfetter–Gummel)** — mos_physics.py:155-161

J_n = q·μ·V_t / L · [ n_en1·B(v) + n_en1·v − n_en0·B(v) ]
(`ElectronCharge*<mobility>*EdgeInverseLength*V_t*kahan3(Electrons@en1*Bern01, Electrons@en1*vdiff, -Electrons@en0*Bern01)`)

edge 전류 식(`continuity.md` 식 2)과 같은 꼴이고, 노드 값 `n@n0`, `n@n1` 대신 요소의 두 꼭짓점 `Electrons@en0`, `Electrons@en1`을 쓴다.
`Bern01`, `vdiff`, `EdgeInverseLength`는 edge 모델이라 요소 식에서 요소의 해당 edge 값으로 평가된다. μ는 요소 이동도 모델 이름이다
(`mobility` 인자: 속도 포화 `mu_vsat_e`, 상수 `mu_n` 등). 모델 이름은 `element_continuity.CURRENT = "ElementElectronCurrent"`.
도함수는 Electrons, Holes, Potential 세 변수에 대해 `diff`만으로 만든다(`simplify` 없음).

**식 2 (요소 전자 연속 방정식)** — mos_physics.py:13-26

노드 i마다: Σ_요소 J_n·(요소 기여분) + G_n·NodeVolume = 0. DEVSIM `equation(...)`을 `element_model=<식 1의 모델>`,
`node_model="ElectronGeneration"`, `time_node_model="NCharge"`, `variable_update="positive"`로 부른다.

이 호출은 같은 이름 `ElectronContinuityEquation`을 **다시 정의**한다: 영역에 edge 기반 `ElectronContinuityEquation`이 이미 있고 이것이
그것을 바꾼다(DEVSIM이 "Replacing equation with equation of the same name" 경고를 낸다). 정공 연속은 edge 기반 그대로다.
원본이 "정의 후 교체"를 밟으므로 N도 edge 기반 정의를 먼저 만든 뒤 이 호출로 바꾼다.

**식 3 (접촉 방정식)** — mos_physics.py:30-41

접촉 `<c>`의 `ElectronContinuityEquation`을 `node_model="<c>nodeelectrons"`(`contacts.md`의 접촉 전자 농도 경계 모델),
`element_current_model=<식 1의 모델>`로 다시 정의한다. 접촉 노드의 전류는 접촉에 이어진 요소 전류의 합이다.

## 2. 이산화

요소 전류는 삼각형 하나당 값 하나이고 노드마다 이어진 요소의 기여를 DEVSIM이 모은다. edge 기반 방식은 노드 사이 edge flux만으로
전류를 표현하는 반면, 요소 방식은 삼각형 안에서 전류 벡터를 한 번에 만들어 전류 방향 전계(`current_direction.md`)와 맞는다.

## 3. DEVSIM 원본 함수·줄

| 우리 함수 | 원본 함수 | 원본 줄 |
| --- | --- | --- |
| `create_electron_current` | `CreateElementElectronCurrent2d` | mos_physics.py:155-161 |
| `create_electron_equation` | `CreateElementElectronContinuityEquation` | mos_physics.py:13-26 |
| `create_contact` | `CreateElementContactElectronContinuityEquation` | mos_physics.py:30-41 |

## 4. 파라미터

이 모듈이 직접 읽는 파라미터는 `ElectronCharge`, `V_t`뿐이다(식 1). 이동도 파라미터는 부르는 이동도 모델의 노트에 있다.

## 5. 원본과 다른 점, 사람 결정

- 다른 점: 함수 이름 snake_case, `ds` 첫 인자, 모듈 수준 devsim import 없음. 원본의 `CreateElementHoleCurrent2d`(164-170)는 옮기지 않았다.
- 사람 결정 Q1(접촉 범위): 원본 예제 kla는 요소 전자 접촉 방정식을 `body`·`drain`·`source`에만 건다(gmsh_mos2d_kla.py:144-147, gate 접촉은
  edge 기반 그대로). opentcad는 요소 전자 연속을 켜면 그 영역의 **모든 옴 접촉**에 `create_contact`를 건다. 이 결정은 조립 단계(`assemble.py`)에서
  이루어지고, 이 모듈의 `create_contact`는 접촉 하나에 방정식을 건다. kla에서 gate 전자 전류만 원본과 식이 다르다(gate 접촉 전자 전류 ~1e-30 A/cm).
- 이상한 점: 원본 예제는 `ElementElectronCurrent`로 영역마다 출력용 모델(`magElementElectronCurrent`, `vector_element_model`)을 만든다.
  이 모델들은 방정식에 들어가지 않고 이 모듈도 만들지 않는다.
