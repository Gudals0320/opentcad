# 유효 전위 전류 유도 노트 (`effective_potential.py`)

밴드갭 축소·Fermi–Dirac·density gradient는 전자·정공이 느끼는 전위를 ψ에서 조금씩 어긋나게 한다. 이 모듈은 그 어긋남을
**유효 전위**로 모아 Scharfetter–Gummel 전류, 오믹 접촉, SRH를 같은 이름으로 다시 정의한다. 식 틀은 DEVSIM 2.12.0
`simple_dd.py`의 `CreateElectronCurrent`·`CreateHoleCurrent`와 `simple_physics.py`의 `CreateSiliconDriftDiffusionAtContact`,
`CreateSRH`(`continuity.md`, `contacts.md`, `srh.md`)와 같고, 바뀐 곳은 `vdiff`·`Bern01`과 n_i 대신 n_ie를 쓰는 곳뿐이다.
이 노트의 모델 값(δ)은 모델 노트가 준다: 밴드갭 축소는 `bandgap_narrowing.md` 식 3. 코드 주석의 `(식 N)`은 아래 식 번호다.

| 계획 꼬리표 | 이 노트 |
| --- | --- |
| EP-1 | 식 1 (유효 전위 ψ_eff) |
| EP-2 | 식 2 (`vdiff_n`·`Bern01_n`, 손 도함수) |
| EP-3 | 식 3 (전자·정공 전류) |
| EP-4 | 식 4 (접촉 전위) |
| EP-5 | 식 5 (접촉 캐리어) |
| EP-6 | 식 6 (SRH의 n_ie,eff) |

## 1. 식

V_t = kT/q. δ_n, δ_p는 전위 단위(V)의 보정이고, 이 구현이 다루는 밴드갭 축소에서는 풀 변수에 기대지 않는 노드 값이다
(`BGN_dn`, `BGN_dp`).

**식 1 (유효 전위와 캐리어 농도)** ψ_eff,n = ψ + δ_n, ψ_eff,p = ψ + δ_p. 준페르미 전위 φ_n, φ_p에 대해

n = n_i · exp( (ψ_eff,n − φ_n) / V_t ), p = n_i · exp( (φ_p − ψ_eff,p) / V_t ).

δ = 0이면 보통의 Boltzmann 식이다. 밴드갭 축소(δ_n = +ΔE_g/2, δ_p = −ΔE_g/2)에서는 np = n_i² exp(ΔE_g/V_t) = n_ie²이다.

**식 2 (유효 전위 Bernoulli 인자)** edge(노드 n0, n1) 모델

vdiff_n = ( (ψ + δ_n)@n0 − (ψ + δ_n)@n1 ) / V_t, Bern01_n = B(vdiff_n),
vdiff_p = ( (ψ + δ_p)@n0 − (ψ + δ_p)@n1 ) / V_t, Bern01_p = B(vdiff_p).

도함수는 손으로 준다(`continuity.md` 식 3과 같은 꼴): `vdiff_n:Potential@n0` = 1/V_t, `vdiff_n:Potential@n1` = −1/V_t,
`Bern01_n:Potential@n0` = dB/dx(vdiff_n) · `vdiff_n:Potential@n0`, `Bern01_n:Potential@n1` = −`Bern01_n:Potential@n0`. 정공도 같다.
δ가 풀 변수에 기대지 않으므로 다른 변수 도함수는 없다. InvFermi·B()를 전류 식 안에 펼쳐 넣지 않는다: 펼친 식은 DEVSIM `simplify`가
밴드갭 축소만으로 37.7 s 걸렸다(중간 모델 + 손 도함수는 1.6 s).

**식 3 (전자·정공 전류)** `ElectronCurrent`·`HoleCurrent`를 같은 이름으로 다시 정의한다(`continuity.md` 식 1·2와 같은 꼴, vdiff·Bern01만 바뀐다).

J_n = q μ_n V_t / L · [ n1 B(v_n) + n1 v_n − n0 B(v_n) ], v_n = vdiff_n, B = Bern01_n
(`ElectronCharge*mu*EdgeInverseLength*V_t*kahan3(Electrons@n1*Bern01_n, Electrons@n1*vdiff_n, -Electrons@n0*Bern01_n)`),

J_p = −q μ_p V_t / L · [ p1 B(v_p) − p0 B(v_p) − p0 v_p ], v_p = vdiff_p, B = Bern01_p
(`-ElectronCharge*mu*EdgeInverseLength*V_t*kahan3(Holes@n1*Bern01_p, -Holes@n0*Bern01_p, -Holes@n0*vdiff_p)`).

Electrons·Holes·Potential 도함수는 `continuity.py`와 같은 방식(`simplify(diff())`)이다. 연속 방정식과 접촉 방정식은 전류를 이름으로
가리키므로 다시 만들지 않는다.

**식 4 (오믹 접촉 전위)** 접촉 노드에서 φ_n = φ_p = V_b(전극 바이어스)이다. 식 1에서 n형(NetDoping > 0)이면
ψ = V_b − δ_n + V_t ln(c_e / n_i), p형이면 ψ = V_b − δ_p − V_t ln(c_h / n_i). c_e, c_h는 n_ie를 쓴 접촉 농도다.

c_e = 1e-10 + 0.5·|N + sqrt(N² + 4 n_ie²)|, c_h = 1e-10 + 0.5·|−N + sqrt(N² + 4 n_ie²)| (`contacts.md` 식 1에서 n_i → n_ie).

밴드갭 축소 단독이면 n_ie = n_i exp(ΔE_g/(2V_t))이고 ψ는 V_b + V_t ln(c_e/n_ie)(n형) 또는 V_b − V_t ln(c_h/n_ie)(p형)가 된다.
접촉 노드 모델 `<전극>nodemodel`을 같은 이름으로 다시 정의한다(`Potential − V_b + ifelse(N > 0, δ_n − V_t ln(c_e/n_i), δ_p + V_t ln(c_h/n_i))`,
도함수 `…:Potential`은 1 그대로). 전위만 푸는 단계의 접촉 전위는 고전 식 그대로이고, 이 식은 드리프트-확산 단계에서만 다시 정의한다(밴드갭 축소는 전위 전용 단계를 바꾸지 않는다).

**식 5 (오믹 접촉 캐리어)** 접촉 노드의 n, p를 식 4와 같은 평형값에 묶는다(`contacts.md` 식 3·4에서 n_i → n_ie).

Electrons = ifelse(N > 0, c_e, n_ie²/c_h), Holes = ifelse(N < 0, c_h, n_ie²/c_e).

두 식에서 n·p = n_ie²이고 n = n_i exp((ψ + δ_n − V_b)/V_t)가 되어 식 1과 같다. 접촉 모델 `<전극>nodeelectrons`·`<전극>nodeholes`를 같은 이름으로 다시 정의하고 도함수(1)는 그대로 둔다.

**식 6 (SRH의 n_ie,eff)** srh가 켜졌을 때만 다시 정의한다(srh가 없으면 `create_zero_generation`의 0 생성항을 그대로 둔다).

U = (n p − n_ie²) / ( τ_p (n + n1,eff) + τ_n (p + p1,eff) ), n1,eff = n1 · n_ie/n_i, p1,eff = p1 · n_ie/n_i.

트랩 준위가 중간 갭에 묶이고 띠 끝이 ΔE_g/2씩 움직이므로 트랩 농도 n1, p1에 e^{ΔE_g/(2V_t)}가 곱해진다(기본값 n1 = p1 = n_i이면 n1,eff = p1,eff = n_ie).
열평형(φ_n = φ_p)에서 np = n_ie²라 U = 0이다. 연속 방정식의 생성항 `ElectronGeneration` = −qU, `HoleGeneration` = +qU와 Electrons·Holes 도함수는
`srh.md` 식 2·3과 같은 모델 이름이다. 켠 모델에 BGN이 없으면 n_ie = n_i이고 식 6은 `srh.md` 식 1이다.

## 2. 이산화와 DEVSIM 모델 대응

| 식 | 모델 | 종류 |
| --- | --- | --- |
| 식 2 | `vdiff_n`, `vdiff_p`, `Bern01_n`, `Bern01_p`와 `…:Potential@n0/n1` | edge |
| 식 3 | `ElectronCurrent`, `HoleCurrent`와 Electrons·Holes·Potential 도함수 | edge |
| 식 4 | `<전극>nodemodel` | 접촉 노드 |
| 식 5 | `<전극>nodeelectrons`, `<전극>nodeholes` | 접촉 노드 |
| 식 6 | `USRH`, `ElectronGeneration`, `HoleGeneration`과 도함수 | 노드 |

호출 순서(`assemble.drift_diffusion`): 기존 continuity·srh·접촉 호출이 끝난 뒤 같은 영역에서 다시 정의한다. 켠 모델에 밴드갭 축소(또는 이후 Fermi–Dirac·density gradient)가 하나도 없으면 이 모듈은 아무것도 부르지 않는다(기존 실행과 DEVSIM 호출이 같다).

## 3. DEVSIM 원본 함수·줄

| 우리 함수 | 원본 함수 | 원본 줄 |
| --- | --- | --- |
| `create_currents` | `CreateElectronCurrent`, `CreateHoleCurrent` | simple_dd.py:36-55, 58-75 |
| `create_contact_models` | `CreateSiliconPotentialOnlyContact`, `CreateSiliconDriftDiffusionAtContact`(오믹 접촉) | simple_physics.py:189-253, 332-397 |
| `create_srh` | `CreateSRH` | simple_physics.py:256-266 |

## 4. 파라미터

이 모듈은 새 파라미터가 없다. n_i, μ_n, μ_p, τ_n, τ_p, n1, p1은 재료 기본 표 값이고 δ는 모델 노트가 정한다.

## 5. 원본과 다른 점

- 원본은 n_i와 Potential만 쓴다. 이 모듈은 전자·정공 Bernoulli 인자를 따로 만들고(`_n`, `_p`) 접촉·SRH의 n_i를 n_ie로 바꾼다.
- 함수가 `ds`를 첫 인자로 받고 모듈 수준 devsim import가 없다. 함수 이름은 snake_case.
