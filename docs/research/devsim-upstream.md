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
