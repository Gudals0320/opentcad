# 공통 결과 형식 (schema_version 1)

1D·2D·3D 실행이 같은 디렉터리 형식을 쓴다. 쓰는 쪽은 `opentcad.results.RunWriter`, 읽는 쪽은
`opentcad.results.load_run`이고, 둘 다 numpy·json·csv·표준 라이브러리만 쓴다(devsim 불필요).
모든 텍스트 파일은 UTF-8이다. 단위는 내부 단위(cm·s·V·K, 전류 밀도 A/cm²)이고 `run.json`의 `units`에 적는다.
전류 부호는 전극 → 소자 방향이 양이다.

## 디렉터리

```
runs/<name>/
  run.json              실행 요약(아래). 시작 때 status running으로 쓰고 끝에 바꿔 쓴다
  input.yaml            실행에 쓴 구조 파일 원문
  mesh.npz              메쉬·정적 양(영역별)
  mesh.msh              Gmsh 메쉬 경로(3D, 2D mesh.mesher: gmsh)만. msh 2.2, 같은 입력이면 바이트가 같다
  <sweep>.iv.csv        스윕별 I-V 표(수렴한 요청 점만)
  <sweep>.seq.csv       동작 시퀀스 항목의 걸음 시계열(아래 "동작 시퀀스(sequence)")
  <sweep>.ckpt/<index>.npz   동작 시퀀스 체크포인트 스냅샷(z, lambda, e_a)
  solver_log.csv        모든 시도의 수렴 기록(long 형식)
  engine.log            엔진 출력(선택)
  fields/<sweep>/<k:04d>.npz   점별 필드(k = 요청 격자 번호)
  verify.json, report.html     검증·리포트 단계가 더한다
  ref/, ref-fine/, mesh-half/   하위 실행. 같은 형식의 실행 디렉터리
```

실행 이름·스윕 이름·영역 이름·전극 이름은 `^[A-Za-z0-9][A-Za-z0-9._-]*$`만 쓴다(경로가 되므로).
하위 실행은 부모 `run.json`의 `children`에 `{label, path, role}`로 올리고, `path`는 부모 디렉터리 기준 상대 경로다.

## run.json

JSON은 `ensure_ascii=False, allow_nan=False`로 쓴다(없는 값은 null). 실수는 파이썬 `repr`로 써서 왕복 정확하다.
`run.json`은 같은 폴더의 임시 파일에 쓴 뒤 `os.replace`로 바꾸므로 읽는 쪽이 반쯤 쓴 파일을 보지 않는다.

| 키 | 내용 |
| --- | --- |
| `schema_version` | 1. 다른 값이면 `load_run`이 `ResultsError`로 거부한다 |
| `kind` | `"opentcad.run"` |
| `name` | 실행 이름 |
| `solver` | `"devsim"` 또는 `"refsolver"` |
| `role` | `"primary"`, `"reference-same-nodes"`, `"reference-fine"`, `"mesh-half"` |
| `dimension` | 1, 2, 3 |
| `device` | 소자 메타 dict 또는 null(아래 "device"). 읽는 쪽은 null·키 없음을 `{"kind": "diode"}`로 본다 |
| `status` | `"running"`(시작 때), `"ok"`, `"failed"`. running인 실행도 읽히며 `Run.meta["status"]`로 보인다 |
| `units` | `{length: cm, potential: V, concentration: cm^-3, edge_current_density: A/cm^2, terminal_current: A/cm^2(1D), A/cm(2D) 또는 A(3D)}`(아래 "단자 전류 단위") |
| `current_method` | `"contact_current"`(DEVSIM) 또는 `"recombination_integral"`(참조 솔버) |
| `precision` | `{extended_solver, extended_model, extended_equation}`(없으면 null) |
| `solver_settings` | 수렴 허용치·반복 상한·최소 스텝 등 자유 dict(없으면 null) |
| `parallel` | `{threads, mkl_num_threads, jobs[, mkl_cbwr][, thread_changes]}`. `mkl_cbwr`는 3D에만 있다(아래 "3D"). DEVSIM 모델 평가 스레드 수(시작 값), 실행 중 MKL 스레드 수(MKL이 아니면 null), 이 실행이 속한 동시 실행 수. `thread_changes`는 배치가 스레드를 동적으로 나눠 준 실행(batch.json `parallel.threads_policy`가 `"dynamic"`)에만 있고, solve 직전에 공유 값이 달라져 스레드 수를 바꾼 기록 `[solve 차례 번호, 그 solve의 바이어스 점 번호 또는 null, 새 값]`의 목록이다(차례 번호는 열평형 solve부터 센 1부터의 모든 solve, 점 번호는 solver_log.csv의 point 칸과 같아 열평형과 반분 중간 시도는 null, 바뀐 적이 없으면 빈 목록). 기록용이며 시험·카드는 이 키를 판정에 쓰지 않는다(없으면 null) |
| `temperature` | K |
| `parameters` | `{재료: {이름: {value, unit, source}}}`. 실제로 쓴 값과 출처 |
| `structure` | 검증된 구조의 내부 단위 dump |
| `mesh` | `{file: "mesh.npz", regions: [{name, material, n_nodes, n_edges}], contacts: [{name, type, regions, n_nodes}]}`. `contacts` 순서가 iv.csv 전극 열 순서. `n_nodes`는 전극이 영역마다 차지하는 노드 수의 합 |
| `fields` | `{node: [...], edge: [...]}`. 실제로 저장한 양만 |
| `sweeps` | `[{name, contact, from, to, step, n_requested, bias, segments, [extract_vth_ss], [read], field_points, n_converged, status, failure, iv, fields_dir}]`. 스윕 `status`는 `running`→`ok`/`failed`. `bias`·`segments`·`field_points`는 아래 "스윕 선언의 bias·segments·field_points". 읽기 항목(구조 파일 solve의 `read`)은 `contact`·`from`·`to`·`step`·`n_requested`·`segments`가 null이고 `read: {cells, start, results}`를 더한다(아래 "셀 읽기(read)"). 스윕 항목에는 `read` 키가 없다. 동작 시퀀스 항목(구조 파일 solve의 `sequence`)도 같은 null 키에 `read` 대신 `sequence`를 더한다(아래 "동작 시퀀스(sequence)") |
| `children` | `[{label, path, role}]` |
| `diagnostics` | 자유 dict(선택, 예: 참조 솔버 edge_spread) |
| `geometry_check` | 원통 좌표이거나 고정 전하(`structure.charges`)가 있는 실행에만 있는 키(그 밖의 run.json에는 없다). 소자 조립 뒤 기하 검사 값이라 run.json을 닫을 때 쓴다. 원통: `region_volume`·`contact_area`·`interface_area`(이름마다 해석 회전체 값 대비 상대 오차), `node_volume_max`(노드별 Pappus 대 중점 상자 최대 상대 차), `max_rel`(전체 최댓값), physics/cylindrical.md. 전하: `charge_total`(상자마다 총전하 항등식의 상대 오차, physics/fixed_charge.md 식 3) |
| `provenance` | `{created, wall_time_s, host, versions: {opentcad, devsim\|null, python, numpy, scipy, matplotlib}, engine: {...}\|null}`. `created`·`wall_time_s`는 writer가 채운다 |

`failure`(스윕이 실패한 경우, 아니면 null): `{target_bias, last_converged_bias, last_step, attempts, reason}`,
`reason`은 `"min_step"`, `"max_retries"`, `"exception: <내용>"` 중 하나.
H-10b 재시작(아래 "점 번호와 고정 바이어스")이 수렴하지 않으면 `reason`이 `"equilibrium-at-gate"`, `target_bias`가 from이고
`details: {gate, from, hint}`를 더한다(`hint`는 from을 V_th 쪽으로 옮겨 보라는 안내). 그 스윕만 실패하고 다음 스윕은 나머지와 같이 푼다.
통과 WL 계단(아래 "점 번호와 고정 바이어스")이 수렴하지 않으면 같은 reason에 `details: {gate, from, stage: "pass-step", fraction, hint}`(`fraction`은 실패한 계단 비율 k/4)다.
재시작은 수렴했지만 점 1에 닿기 전 고정 바이어스 ramp가 실패하면 `reason`은 그대로(`min_step`·`max_retries`)이고 같은 `details`를 더한다.
읽기 항목에 ok가 아닌 셀이 있으면 `reason`이 `"read"`, `target_bias`·`last_converged_bias`·`last_step`이 null, `attempts`가 0이고
`details: {cells: [ok가 아닌 셀 이름]}`을 더한다. 셀마다의 까닭은 `read.results`에 있다(아래 "셀 읽기(read)").

## `<sweep>.iv.csv`

열: `point, V_<c>…, In_<c>, Ip_<c>, I_<c>…`. 전극 `<c>`는 `mesh.contacts` 순서(구조 파일 순서)이고, `V_<c>` 열을 전극마다 먼저 모두 쓴 뒤
전극마다 `In_<c>, Ip_<c>, I_<c>` 세 열을 차례로 쓴다. 수렴한 요청 점만 한 줄씩 있다. `point`는 요청 격자 번호이고,
빠진 번호는 그 점이 수렴하지 않았거나 저장되지 않았다는 뜻이다. 실수는 `format(x, ".17g")`(왕복 정확)로 쓴다.
단위는 `run.json`의 `units`를 따른다. `Sweep.columns`는 열 이름 → numpy 배열(`point`는 int64, 나머지 float64)이다.
읽기 항목의 iv.csv는 점 0과 셀마다의 평가점이고 격자가 없다. 평가점 행은 평가한 차례라 셀 전압이 오름차순이 아니다(아래 "셀 읽기(read)").

## `solver_log.csv`

long 형식, 머리줄 `sweep, attempt, point, contact, bias, step, converged, iterations, region, equation, abs_error, rel_error`.
시도마다 총계 행(`region`·`equation`이 빈 칸) 하나와, (영역, 방정식)마다 마지막 반복의 오차 행을 쓴다.
열평형 단계는 `sweep = equilibrium`. 켠 모델의 열평형 연속 단계(density gradient의 Γ 램프, B-10)는 전위 전용 행과 드리프트-확산 행 사이에
단계마다 한 시도로 남고 `contact`가 단계 이름(`density_gradient`), `bias`가 그 단계의 인자(0–1)다. 연속 단계가 없는 실행은 열평형 행이 두 시도다.
H-10b 재시작(아래 "점 번호와 고정 바이어스")의 고정 바이어스에 oxide 전극(스트링 통과 WL)이 있으면 재시작의 gate 전위 전용 행 뒤에
통과 WL 계단 네 시도가 있다: `sweep` = 그 스윕 이름, `point` 빈 칸, `contact` = `@pass`(전극 이름은 영문자로 시작하므로 겹치지 않는다),
`bias` = 계단 비율 k/4(k = 1..4, 모든 통과 WL을 목표·k/4에 두고 전위만 푼다).
읽기 항목(아래 "셀 읽기(read)")의 행은 `sweep` = 그 항목 이름이다. 점 0 행은 `contact`가 빈 칸이다. 셀마다 재시작 행(`point` 빈 칸,
`contact` = 그 셀, `bias` = 시작 전압)과 `@pass` 계단, 고정 바이어스 ramp 행(`point` 빈 칸)이 있고, 그 뒤 평가점마다 `point` = 그 점 번호,
`contact` = 그 셀, `bias` = 평가 전압인 행이 하나씩 있다. 평가점 번호는 그 점에 닿아 수렴한 시도에만 붙는다. 닿지 못한 시도와
반분 중간 시도는 `point`가 빈 칸이다(스윕은 목표로 간 시도면 수렴하지 않아도 그 점 번호를 적는다).
반분 중간 점은 `point`가 빈 칸이다. 불리언은 `true`/`false`, 실수는 `.17g`,
`inf`·`nan`은 그대로 쓴다(CSV라서 허용). 행마다 바로 디스크에 쓰므로 실행이 죽어도 그때까지의 기록이 남는다.

## `mesh.npz`

`np.savez`(비압축), `allow_pickle=False`로 읽힌다(object 배열 없음). 키:

| 키 | 모양 | 내용 |
| --- | --- | --- |
| `region/<r>/coords` | (N, dim) | 노드 좌표(cm) |
| `region/<r>/edges` | (E, 2) int64 | edge의 두 노드 번호, n0 → n1 |
| `region/<r>/elements` | (M, k) int64 | 요소의 노드 번호(1D는 edge와 같다) |
| `region/<r>/NodeVolume` | (N,) | |
| `region/<r>/EdgeCouple` | (E,) | |
| `region/<r>/EdgeLength` | (E,) | |
| `region/<r>/NetDoping`, `Donors`, `Acceptors` | (N,) | cm^-3 |
| `region/<r>/FixedCharge` | (N,) | 절연체 고정 전하 농도 N_t(cm^-3, ρ = q·N_t, physics/fixed_charge.md 식 3). 구조 파일 `charges`에 그 영역의 0이 아닌 conc 상자가 있을 때만 있다(없으면 키 없음) |
| `contact/<c>/<r>/nodes` | (K,) int64 | 전극이 영역 r에서 차지하는 노드 번호 |

## `fields/<sweep>/<k:04d>.npz`

`np.savez`(비압축), `allow_pickle=False`로 읽힌다. 키:

- `meta`: 0차원 유니코드 배열. JSON 문자열 `{sweep, point, bias: {전극: V}}`.
- `region/<r>/Potential`, `Electrons`, `Holes`, `USRH`: (N,) 노드 양.
- `region/<r>/Le`: (N,) 전자 양자 보정 전위 Λ_n(V). density gradient를 켠 실행의 반도체 영역에만 있다(B-10).
- `region/<r>/ElectronCurrent`, `HoleCurrent`, `ElectricField`: (E,) edge 양, edge 방향은 `mesh.npz`의 `edges`(n0 → n1).

저장한 양만 `run.json`의 `fields`에 오른다. 필드를 주지 않은 점은 npz를 만들지 않는다.
점 기록은 원자적이다: `add_point`는 npz를 `.npz.tmp`로 쓰고 iv.csv 행을 덧붙인 뒤에야 `.npz`로 바꾼다. 덧붙이기가 실패하면 그 점의 npz는 남지 않는다.

## 읽기 계약

`load_run(path) -> Run(path, meta, mesh, sweeps)`. `Run.sweeps[이름]`은 `Sweep(name, contact, status, failure, columns)`이고 읽기 항목은 `contact`가 None이다.
`Run.fields(sweep, point) -> Fields(meta, node, edge)`(`node`·`edge`는
`{영역: {양: 배열}}`, 지연 로드), `Run.solver_log() -> {열: 배열}`(문자열 열은 빈 칸 "", `attempt`·`point`·`iterations`는 int64이고
빈 칸 -1, `bias`·`step`·`abs_error`·`rel_error`는 float64이고 빈 칸 nan, `converged`는 bool이고 총계 행만 값이 있어 빈 칸 False), `Run.child(label) -> Run`. 형식이 어긋나면 `ResultsError(path, reason)`:

- `schema_version`이 1이 아님(또는 `kind`가 다름)
- `run.json`·`mesh.npz`·`<sweep>.iv.csv`·필드 npz처럼 `run.json`이 가리키는 파일이 없음
- 배열 길이 불일치: `mesh.npz` 배열 모양이 `n_nodes`·`n_edges`와 다름, iv.csv 줄의 칸 수가 머리줄과 다름,
  status가 running이 아닌 스윕의 `n_converged`가 iv.csv 행 수와 다름, 필드 배열 길이가 영역의 노드·edge 수와 다름

## 2D

2D 실행도 같은 파일·키를 쓴다. 영역마다 `coords`는 (N, 2)(x, y, cm), `elements`는 (M, 3) 삼각형의 노드 번호(영역 안 번호)다.
`edges`는 삼각형 변에서 모은 (E, 2)다. 절연체 영역(산화막)의 `NetDoping`·`Donors`·`Acceptors`는 0 배열로 쓴다(키 규칙 그대로).
run이 메쉬 바깥에 두르는 공기 영역(D-6)은 실행 안에서만 쓰고 결과 파일(mesh.npz·필드 npz·`mesh.regions`)에는 쓰지 않는다. 필드 npz는 영역에 있는 양만 가진다(산화막은 보통 `Potential`과 `ElectricField`이고
`Electrons`·`Holes`·`USRH`·전류 edge 양은 없다). 읽는 쪽은 영역마다 있는 양만 `Fields.node`·`Fields.edge`에 담고, 각 배열 길이를
그 영역의 노드·edge 수와 대조한다(어긋나면 `ResultsError` "배열 길이 불일치").

## 3D

3D 실행도 같은 파일·키를 쓴다. 영역마다 `coords`는 (N, 3)(x, y, z, cm), `elements`는 (M, 4) 사면체의 노드 번호(영역 안 번호)다.
사면체는 x–y 단면의 삼각형을 z 층마다 Kuhn 순서로 셋씩 나눈 것이고(`structure/gmsh_mesh.md` 식 (2)), 전극·계면 요소는 삼각형이다.
메쉬는 결과 폴더의 `mesh.msh`로 쓰고 DEVSIM이 그 파일을 읽는다(공기 영역 없음). 필드 저장 점은 2D 규칙(점 0·격자 마지막 점·선형 게이트 스윕의 k*)이다.
`run.json` `parallel`에 `mkl_cbwr`(MKL CBWR 모드 `"AUTO,STRICT"`, MKL이 아니면 null)가 더해지고, `mkl_num_threads`는 스레드 몫(`threads`와 같은 값)이다.
`solver_settings`에는 2D와 같은 `mesh`와 `mesher: "gmsh"`가 있다. 2D도 `mesh.mesher: gmsh`로 돌린 실행만 `mesher`와 `mesh.msh`가 있고,
DEVSIM 메셔로 돌린 2D 실행의 파일은 이 키 추가 전과 같다.

## 단자 전류 단위

`units.terminal_current`는 1D가 `A/cm^2`, 2D가 `A/cm`(소자 폭 W = 1 cm당 전류), 3D가 `A`(z 폭 W인 소자 전체 전류)다.
같은 단면이면 3D 전류는 W × 2D 전류다. `units.edge_current_density`는 모두 `A/cm^2`다.
원통 좌표 2D(`structure.coordinates: cylindrical`)는 `A`다: 축대칭 적분이 한 바퀴(2π) 전체 전류를 준다(physics/cylindrical.md).

## 산화막 전극

`type`이 `oxide`인 전극(게이트)은 DC에서 캐리어 방정식이 없어 전류가 정의상 0이다. iv.csv의 그 전극 `In_`·`Ip_`·`I_` 값은 0.0이다.

## 점 번호와 고정 바이어스

모든 스윕의 점 0은 모든 전극 0 V 열평형이다. 스윕 선언에 `bias`가 있으면 점 1은 "고정 바이어스를 모두 건 뒤 스윕 전극 = from"이고,
스윕 격자의 둘째 점부터 점 2, 3, …이다. `bias`가 없으면 격자의 둘째 점이 점 1이다. `n_requested` = 격자 점 수 + (`bias`가 있으면 1).

3D gate 스윕은 from이 음일 수 있다(head 결정 H-10, 다른 전극과 1D·2D는 from 0 V만). 그러면 점 0은 그대로
모든 전극 0 V 열평형이고, `bias`가 없어도 점 1은 "(고정 바이어스를 모두 건 뒤) gate = from"이며 격자의 둘째 점부터 점 2, 3, …이다.
`n_requested` = 격자 점 수 + 1. runner는 고정 바이어스를 올린 뒤 스윕 램프를 0 V에서 시작해 from까지 간다.
그 사이 반분 중간 점은 iv.csv·필드에 쓰지 않고 solver_log에 `point` 빈 칸으로만 남는다. 고정 바이어스 램프의 시도도
모두 빈 칸이고(점 1은 from에 닿는 시도다), 0 V와 from 사이의 iv.csv 행은 없다.

2D gate 스윕은 원통 좌표이거나 고정 전하가 있고 gate가 oxide이면 from ≠ 0을 받는다(H-10b, 떠 있는 몸체의 축적 회피).
점 0은 그대로 모든 전극 0 V 열평형이다. 그 뒤 runner는 소자를 다시 조립해 열평형을 gate = from(다른 전극 0 V)에서
다시 푼다(전위만 -> 켠 모델의 연속 단계 -> 드리프트-확산). 이 시도들은 solver_log에 그 스윕 이름, `point` 빈 칸,
`contact` = gate, `bias` = from 행으로 남는다. 그다음 고정 바이어스를 0 V에서 올리고, 점 1은 "(고정 바이어스를 모두 건 뒤) gate = from"이며
격자의 둘째 점부터 점 2, 3, …이다(`bias`가 없어도 점 1은 from, `n_requested` = 격자 점 수 + 1). 다음 스윕은 지금처럼
0 V 열평형 해에서 점 0부터 푼다. 3D의 H-10 경로는 그대로다.

고정 바이어스에 oxide 전극(스트링 통과 WL)이 있으면 재시작의 전위 전용 단계가 그 전극들을 목표의 1/4씩 네 계단으로 올린다(B′,
solver_log `@pass` 행). 통과 WL은 재시작에서 이미 목표에 있어 뒤의 고정 바이어스 ramp는 나머지(ohmic) 전극만 올리고, 점 1의
solver_log 행은 그 마지막 전극이 목표에 닿는 시도다. 고정 바이어스가 oxide 전극뿐이면 점 1의 solver_log 행이 없다(iv.csv 점 1은 있다.
스트링 생성기는 늘 drain bias를 둔다). from = 0인 스윕은 지금처럼 고정 바이어스 ramp가 통과 WL도 0 V에서 올린다.

### 셀 읽기(read)

구조 파일 solve 항목이 `sweep` 대신 `read: {cells, start[, at]}`를 쓰면 그 항목은 격자 스윕이 아니라 셀(WL)마다의 V_th 목표 풀이다
(run/target.md). `run.json` `sweeps[]`의 그 항목은 스윕 항목과 같은 키를 갖되 `contact`·`from`·`to`·`step`·`n_requested`·`segments`가
null이고 `read`를 더한다. `bias`는 구조 파일의 고정 바이어스 그대로다(읽는 셀을 포함한 WL의 통과 전압과 drain).

```
"read": {"cells": [셀 이름], "start": [셀마다 시작 gate 전압 V], "at": [V_read V],
         "results": [{"cell", "status", "i_crit", "points": [첫, 끝] | null, "n_points", "failure": null | {...},
                      "at": [{"bias": V, "status", "i_drain": A | null, "failure": null | {...}}]}]}
```

`results`는 항목이 끝날 때 채우며(그 전에는 빈 목록) `cells`와 같은 차례다. `at`은 구조 파일 `read.at`(모든 셀에 같은 V_read 목록,
엄격히 오름차순)이 있을 때만 선언과 셀 결과 양쪽에 있다. 셀 결과의 `at`은 선언 `at`과 같은 차례·길이다. `at`이 없는 구조 파일이면
두 키가 모두 없고 run.json은 바이트 그대로다.

순서:

1. 점 0은 스윕과 같다: 모든 전극 0 V로 보관한 열평형 해를 되돌려 한 번 풀고 필드와 함께 저장한다.
2. `cells` 차례로 셀마다 소자를 새로 조립해, 그 셀 = `start`, `bias`의 다른 oxide 전극(통과 WL) = 그 값, 나머지 0 V에서 열평형을
   다시 푼다. 위 H-10b 재시작과 같은 solve이고 통과 WL은 B′ 계단으로 올린다(통과 WL이 없으면 `@pass` 행이 없다).
3. `bias`의 나머지 전극(drain)을 0 V에서 올린다(solver_log `point` 빈 칸).
4. 그 상태(셀 = `start`)에서 한 번 풀어 그 셀의 첫 평가점으로 저장한다. 그다음 목표 풀이(`find_crossing`, run/target.md 식 T1–T4)가
   고르는 전압마다 셀 전극을 지금 전압에서 그 전압으로 옮겨(스윕과 같은 반분 재시도, `min_step`·`max_retries`는 solver 값) 풀고
   평가점 하나를 저장한다. 반분 중간 시도와 그 전압에 닿지 못한 시도는 solver_log에만 `point` 빈 칸으로 남는다.
5. V_read(`at`이 있을 때만, run/target.md 식 T6): 목표 풀이가 `ok`이면 같은 소자에서 마지막 평가 전압부터 `at` 차례로 셀 전극을
   옮겨(순서 4와 같은 반분 재시도) 닿으면 drain 전류를 셀 결과 `at` 항목의 `i_drain`에 적는다. 닿지 못하면 다음 V_read는 그 실패의
   `last_converged_bias`에서 옮긴다. 셀마다 재시작하지 않는다. iv.csv 행과 점 번호는 만들지 않는다(셀 V_th의 보간 점 집합과
   `n_converged`가 그대로다). 시도는 모두 solver_log에 그 항목 이름, `point` 빈 칸, `contact` = 셀, `bias` = 시도 전압 행으로 남는다.
6. 다음 solve 항목은 스윕과 같이 보관한 0 V 열평형 해에서 점 0부터 푼다.

점 번호: 점 0은 열평형이고, 평가점은 셀 차례·평가 차례로 1부터 이어 센다. 셀 결과의 `points`는 그 셀 평가점의 [첫, 끝] 점 번호
(평가점이 없으면 null), `n_points`는 그 수다. iv.csv에는 점 0 행과 평가점 행이 있고, 평가점 행의 `V_<c>`는 `bias`에서 읽는 셀만
평가 전압으로 바꾼 값이다(`bias`에 없는 전극은 0 V). `n_converged` = 저장한 점 수 = 1 + Σ `n_points`이고 `n_requested`는 null이다.
`i_crit`는 그 셀의 I_crit = 1e-7 A × W/L(A)이고 L·W는 `device.gate`를 그 셀로 바꿔 본 기하다(아래 "device"의 스트링 정의).
셀 V_th 값은 run.json에 없다. 그 셀 평가점 행을 셀 전압 오름차순으로 정렬해 `extraction.threshold_voltage(V, I_drain, i_crit)`로
구한다(run/target.md 식 T3).

필드는 점 0만 저장한다(`field_points` = [0]). 평가점은 iv.csv 행과 solver_log 행만 있다. V_read 전류는 run.json `at` 항목에만 있다.

V_read 전류는 검증 카드(verify.json) 밖의 진단 값이다. 카드는 셀 V_th와 스윕 값만 판정하고 `at`을 읽지 않는다.

실패 규칙: 한 셀이 실패해도 나머지 셀을 읽는다. 셀 결과의 `status`와 `failure`는 아래와 같다.

| `status` | 뜻 | `failure` |
| --- | --- | --- |
| `ok` | 목표 풀이가 멈춤 조건을 채웠다 | null |
| `equilibrium-at-gate` | 재시작(순서 2)이 수렴하지 않았다 | `{reason, details}`. `details`는 통과 WL 계단 실패면 `{stage: "pass-step", fraction}`, 그 밖은 `{}` |
| `min_step`·`max_retries` | 고정 바이어스 ramp(순서 3)가 실패했다 | 스윕 failure와 같은 `{target_bias, last_converged_bias, last_step, attempts, reason}` |
| `solve_failed` | 평가점에 닿지 못했다 | `{reason, bias[, details]}`. `bias`는 닿지 못한 전압, `details`는 셀 전극 ramp의 스윕 failure 꼴 dict(첫 평가점 solve가 수렴하지 않은 경우에는 없다) |
| `non_monotonic`·`nonpositive_current`·`max_points` | 목표 풀이가 멈추지 못했다(run/target.md "실패") | `{reason, bias}`. `bias`는 마지막 평가점 전압 |

셀 결과 `at` 항목의 `status`·`i_drain`·`failure`는 아래와 같다. 셀 `status`와 평가점(셀 V_th)은 V_read와 무관하게 위 표 그대로다.

| `at` 항목 `status` | 뜻 | `i_drain` | `failure` |
| --- | --- | --- | --- |
| `ok` | 그 V_read에 닿았다 | drain 전류(A, iv.csv `I_<drain>`과 같은 값) | null |
| `skipped` | 셀 목표 풀이가 `ok`가 아니라 재지 않았다 | null | null |
| `min_step`·`max_retries` | 그 V_read에 닿지 못했다(순서 5) | null | 스윕 failure와 같은 `{target_bias, last_converged_bias, last_step, attempts, reason}` |

ok가 아닌 셀이 하나라도 있거나 `status`가 `ok`·`skipped`가 아닌 `at` 항목이 하나라도 있으면 그 항목의 `status`는 failed,
`failure.reason`은 `"read"`이고(위 "run.json"의 failure) 실행 `status`도 failed다. `failure.details`는 `{"cells": [ok가 아닌 셀]}`이고
(셀 실패가 없으면 빈 목록) 닿지 못한 V_read가 있을 때만 `"at": [{"cell", "bias"}]`(셀 차례·at 차례)을 더한다. 실패한 셀의 평가점 행은 그때까지 저장한 것이 남는다. 점 0이 수렴하지 않고 열평형을 다시 풀어도 안 되면 스윕과 같이
`failure.reason`이 `"equilibrium"`이고 `results`는 빈 목록이다. 마지막 셀의 재시작이 실패하면 다음 solve 항목이 쓸 0 V 열평형을
다시 푼다(solver_log `equilibrium` 행이 더 생긴다. 재시작이 실패한 스윕과 같다).

바이트 불변 대상은 스윕 실행과 같다(아래 "바이트 불변과 `parallel`"): 읽기 항목의 iv.csv, 점 0 필드 npz, solver_log.csv는 스레드 수·동시 실행 수가
달라도 같아야 한다. 목표 풀이는 전류 값만 입력으로 쓰고 벽시계·스레드 수를 쓰지 않는다. 셀마다 새 소자에서 시작하므로 한 셀의 평가 전압과
전류는 읽는 차례와 다른 셀의 유무에 달리지 않고, 점 번호만 차례에 달린다(run/target.md "셀마다 재시작").

## 동작 시퀀스(sequence)

구조 파일 solve 항목이 `sweep`·`read` 대신 `sequence: {cell, start, ops[, tunneling][, dvth_max]}`를 쓰면 그 항목은 프로그램·소거·유지 op를
차례로 시간 적분하고 op 사이에 셀 V_th를 읽는 시퀀스다(physics/fn_tunneling.md). `run.json` `sweeps[]`의 그 항목은 스윕 항목과 같은 키를 갖되
`contact`·`from`·`to`·`step`·`n_requested`·`segments`가 null이고 `read` 키는 없으며 `sequence`를 더한다. `bias`는 읽기 때만 쓰는 고정 바이어스(drain)다.

```
"sequence": {"cell", "start": V, "ops": [{"op": "read" | "program" | "erase" | "retain", ["gate": V, "t": s, "checkpoints"]}],
             "model": {"A", "B", "barrier", "mass", "dvth_max", "integrator": "heun", "v0": [op마다 V_0 | null]},
             "series": "<name>.seq.csv",
             "checkpoints": [{"index", "op_index", "t_op", "q_total", "identity_rel", "start", "tries", "result"}]}
```

`ops`는 구조 파일 항목을 내부 단위(V, s)로 푼 목록, `model`의 `A`·`B`는 FN 계수(fn_tunneling.md 식 F2), `v0`는 op마다 그 op 첫 걸음의
V_0 = V_G − E_a(0)·r_a·S'(`e_center`가 E_a(0), 식 F7)이고 read op는 null이다. `checkpoints`는 읽기 자리마다 한 항목이다.
`op_index`는 `ops`의 번호이고 `t_op`는 read op의 체크포인트면 null, decade 체크포인트면 그 op 안의 시각(s)이다.
`q_total`은 그 자리 상태의 Σλ_j(C, 전자가 음수), `identity_rel`은 DEVSIM 고정 전하 합과 Σλ의 상대 차
(Σ|λ| = 0이면 0), `start`는 마지막 읽기 시도의 시작 gate 전압, `tries`는 시도 수다. 읽지 않은 체크포인트(ops[0] read가 실패해 V_th0가 없다)는
`start` null, `tries` 0이고 `result.status`가 `skipped`다. `result`는 셀 읽기와 같은 꼴 `{cell, status, i_crit, points, n_points, failure}`이다(위 "셀 읽기(read)"의
`status` 표).

`<name>.seq.csv`는 걸음마다 한 행이고 열은 `step, op_index, op, t_op, t_total, dt, v_gate, q_start, i_total, i_end, e_center, e_max, iterations`다(실수는 `.17g`).
`t_op`·`t_total`·`q_start`·`i_total`·`e_center`·`e_max`는 그 걸음 시작의 값(op 안 시각, 시퀀스 시작부터의 시각, Σλ, Σ f0, 게이트 가운데 r_a의 전계,
최대 전계)이고 `i_end`는 예측 상태의 Σ f1, `iterations`는 예측·교정 풀이의 반복 수 합이다. 걸음이 없어도(읽기뿐인 시퀀스) 머리줄만 있는 파일이 남는다.

`<name>.ckpt/<index>.npz`는 체크포인트 `index`(정수)의 `z`(칸 z, cm), `lambda`(칸 총전하 λ_j, C), `e_a`(칸의 r_a 전계, V/cm)로 같은 길이의 1차원 배열이다.

`<name>.iv.csv`는 점 0(0 V 열평형)과 읽기의 평가점이다. 점 번호는 항목 안에서 이어 센다(체크포인트 차례). `result.points`는 그 읽기의 [첫, 끝] 점 번호다.
필드는 점 0만 저장한다. `n_converged` = 1 + Σ `n_points`다.

solver_log.csv의 시퀀스 행은 `contact` = `@seq`, `point` 빈 칸, `bias` = gate 전압이고 걸음 풀이는 `step` = Δt다. 읽기의 재시작·평가 풀이는 셀 읽기와 같이 `contact` = 셀이다.
실패는 항목 `failure.reason`이 `sequence-ramp`(gate ramp), `sequence-step`(걸음 풀이, `details: {op_index, t_op}`), `sequence-read`(읽기가 ok가 아닌 체크포인트 있음)이다.

`Run.sequence_series(<name>)`이 seq.csv를 열 이름 -> 배열로(`op`는 문자열, `step`·`op_index`·`iterations`는 int64, 나머지는 float64), `Run.checkpoint(<name>, <index>)`가
npz를 읽고, 파일이 없거나 형식이 틀리면 `ResultsError(path, 까닭)`이다. `load_run`은 seq.csv가 없으면 그 파일 이름을 적은 `ResultsError`를 낸다.

## 스윕 선언의 bias·segments·field_points

스윕 선언(`run.json` `sweeps[]`)에 키 셋을 더한다(키 추가는 뜻을 바꾸지 않으므로 `schema_version`은 1 그대로).

- `bias`: `{전극: V}` 고정 바이어스(스윕 전극 제외) 또는 null. 선언 순서대로 하나씩 올린다.
- `segments`: `[{from, to, step}]` 구간 스윕 또는 null. 있으면 `to`는 마지막 목표이고 `step`은 null이다.
- `field_points`: 필드 npz를 쓴 점 번호 목록(오름차순). writer가 필드를 쓴 점으로 채운다. 1D는 필드를 저장한 수렴 점 전부다.
- `extract_vth_ss`: 구조 파일 solve의 `extract_vth_ss: false`일 때만 `false`로 있고 true(기본값)면 키가 없다(기본값 실행의 run.json은 키 추가 전과 같다). false면 2D 필드는 점 0·마지막 점만 남고, `extract.json`의 그 스윕 `vth`·`ss`·`mu_ext`·`vth_max_gm`은 `{"error": "extract_vth_ss false: 0.1 V 격자, §0.8 간격 밖(head 결정 Q-cost)"}`이다.
- `read`: 읽기 항목에만 있다(위 "셀 읽기(read)"). 스윕 항목의 run.json은 키 추가 전과 같다.

1D는 `bias`·`segments`가 null이다. writer는 선언에 두 키가 없으면 null로 쓴다.

## device

`run.json` `device`: 1D는 `{"kind": "diode"}`(또는 null·키 없음). MOSFET은
`{kind, channel, roles: {gate, source, drain, body}, L, t_ox, W, C_ox, x_j, n_a, n_d, gate_region, semiconductor_region}`이고
길이 cm, `C_ox` F/cm^2, 농도 cm^-3이다. `W`는 3D가 구조 파일의 z 폭(`z.width`), 1D·2D가 1.0 cm이다. `L`은 source 쪽 n+ 상자 끝과 drain 쪽 n+ 상자 시작 사이의 거리,
`t_ox`는 gate 전극이 놓인 절연체 영역의 y 폭, `C_ox` = ε_ox/`t_ox`다. `Run.device`는 값이 없으면 `{"kind": "diode"}`를 준다.

3D 상자 모드(구조 파일 `boxes`·`faces`, `kind`는 그대로 `"mosfet"`)는 키가 같고 뜻이 아래와 같으며, 두 키
`geometry: "box"`와 `center`를 더한다(상자 모드에서만 있다. 늘이기 3D·1D·2D run.json에는 없다).
- `L`: source·drain 면(x에 수직)에 닿고 면과 넓이로 겹치는 donor 상자 사이의 x 간격.
- `t_ox`: gate 면에서 법선 방향으로 Si 상자의 마주 보는 면까지의 거리(모든 gate 면에서 같다).
- `W`: W_eff = gate 면마다 면의 가로 구간(x도 법선도 아닌 축)과 Si 상자 그 축 구간의 겹침 길이 합(GAA 2(T + W),
  FinFET T + 2H). 단자 전류(A)와 S3-3 I_min = 1e-10/L × W가 이 값을 쓴다.
- `roles.body`·`x_j`: null(body 전극과 평면 접합 깊이가 없다. 키는 있다).
- `n_a`: 채널 가운데 점의 acceptor 농도 합.
- `geometry`: `"box"`. verify의 MOSFET 카드는 이 값이면 전제 P6(평면 벌크 소자) 위반으로 S3-1·2·6·7을 해당 없음으로 둔다.
- `center`: 채널 가운데 점 `[x, y, z]`(cm). x는 두 n+ 상자 사이 가운데, y·z는 그 x의 Si 상자 가운데다. 리포트의 x–y
  단면은 이 z, 채널 가로(y–z) 단면은 이 x에 가장 가까운 노드 층에서 자른다.

원통 좌표 실행은 `coordinates: "cylindrical"`을 더한다(x = r, y = z, 축 x = 0. 직교 run.json에는 없다).
2D 수직 gate 셀(gate가 반도체 바깥 절연체 스택의 바깥면 x = 값인 수직 선분, source·drain이 반도체 y 끝면)은 키가 같고 뜻이 아래와 같다.
- `L`: source·drain n+ 상자 사이 y 간격.
- `t_ox`: gate x − 반도체 x 위끝 r_s(절연체 스택 전체 두께).
- `W`: 원통은 W_eff = 2π·r_s(단자 전류 A, S3-3 I_min이 쓴다), 직교는 1.0 cm.
- `C_ox`: gate 선분 가운데 높이에서 r_s와 gate 사이 절연체 층 k(반지름 r_k → r_{k+1}, 유전율 ε_k)의 직렬 용량/넓이.
  원통 1/(r_s Σ_k ln(r_{k+1}/r_k)/ε_k)(넓이는 채널 표면 r_s 기준), 직교 1/Σ_k (t_k/ε_k)(한 층이면 ε/t_ox).
- `roles.body`·`x_j`: null(body 전극과 평면 접합 깊이가 없다). verify의 MOSFET 카드는 x_j가 null이면 전제 P1(Brews L_min)을
  "x_j 없음(수직 gate 셀)"로 어긴 것으로 보고 S3-1·2·6·7을 해당 없음으로 둔다.
- `n_a`: 채널 가운데 점의 acceptor 농도 합.

스트링(gate가 채널 일부만 덮는 수직 gate 셀, multicell/string.md)은 키 둘을 더한다(스트링이 아닌 run.json에는 없다).
- `cell`: 선택 WL(gate 전극 이름). `L`은 그 WL의 gate 길이다.
- `cells`: gate와 같은 x 면의 oxide 전극(WL) 이름 목록, y 아래끝 오름차순.

## mesh-half 하위 실행

`--mesh-check`가 만드는 하위 실행이다. `<출력>/<name>/mesh-half/`에 같은 형식으로 쓰고 `role`은 `"mesh-half"`이다. 부모 `children`에
`{label: "mesh-half", path: "mesh-half", role: "mesh-half"}`로 올린다. 같은 구조·물리·솔버 설정·스윕이고 메쉬 노드 좌표만 축마다
이분(모든 간격의 가운데 점을 더함)한 격자다. 닫힌 실행의 `children`은 `opentcad.results.register_child(부모, label, path, role)`로 올린다
(같은 label은 바꿔 넣고, 모르는 role은 `ValueError`).

## extract.json

`run`의 추출 단계가 `<출력>/<name>/extract.json`(그리고 mesh-half에도 따로)에 쓴다. JSON은 `ensure_ascii=False, allow_nan=False`.

```
{"schema_version": 1, "kind": "opentcad.extraction",
 "device": {kind, channel, L, t_ox, W, C_ox[, cell]},
 "i_crit": float, "i_floor": float, "i_leak": float | null,
 "linear_sweep": str | null,
 "sweeps": {<이름>: {"v_d": float, "points": [int],
    "vth": {"value", "points"} | {"error"},
    "ss": {"value", "points", "n_points"} | {"error"},
    "mu_ext": {"value", "gm", "point", "points", "vg"} | {"error"},
    "vth_max_gm": {"value", "points"} | {"error"}}},
 ["reads": {<읽기 항목 이름>: {"v_d": float,
    "cells": [{"cell", "i_crit", "points": [int], "vth": {"value", "points": [k0, k1]} | {"error"},
               ["at": [{"bias": float, "i_drain": float} | {"bias": float, "error": str}]]}]}}],
 ["sequences": {<시퀀스 항목 이름>: {"cell", "i_crit", "v_d", "vth0": float | null,
    "checkpoints": [{"index", "op_index", "op", "t_op", "q_total", "vth": {"value", "points"} | {"error"}}],
    "window": {"program": float | null, "erase": float | null}, "retention_loss_ratio": float | null,
    "fn_fit": {"n", "slope", "intercept", "slope_rel_error", "eta": [min, max], "e_range": [min, max]} | {"error"} | null}}]}
```

`reads`는 읽기 항목(위 "셀 읽기(read)")이 있는 실행에만 있고, 스윕만 있는 실행의 extract.json은 키 추가 전과 같다.
읽기 항목은 `sweeps`에 들지 않고 `linear_sweep`이 될 수 없다. `cells`는 run.json `read.results`와 같은 차례다. `v_d`는 그 항목
`bias`의 drain 값, `i_crit`는 run.json 셀 결과 값 그대로, `points`는 그 셀 평가점의 point 번호(평가점이 없으면 빈 목록)다.
`at`은 그 셀 결과(run.json `read.results[]`)에 `at`이 있을 때만 있고(읽기 선언에 `at`이 없으면 키가 없다) 같은 차례의 V_read마다 한 항목이다.
닿았으면(`status` `ok`) `{"bias", "i_drain"}`(A, run.json 값 그대로), 아니면 `{"bias", "error": <status>}`
(`skipped`·`min_step`·`max_retries`)이다. V_th 값은 `at`과 무관하다. 리포트 "셀 읽기" 표는 V_read마다 `I_d @ <V> V` 칸을 더하고,
`sim run`의 읽기 줄은 `, V_read <닿은 수>/<셀 수 × V_read 수>`를 더한다.
셀 `vth`는 그 평가점 행을 셀 전압 오름차순으로 정렬해 `threshold_voltage(V, I_drain, i_crit)`로 구한 값이고 `points`는 보간에 쓴
두 점의 point 번호다. 셀 결과 `status`가 ok가 아니면 `{"error": "<status>: <failure.reason>"}`이고, ok인데 정의를 만족하지 못하면
다른 양과 같이 `{"error": <사유 문구>}`다. 단일 실행 카드 S3-4는 값이 나온 셀 `vth.points`도 판정 점에 더한다(키 `<항목>#<point>`).

`sequences`는 동작 시퀀스 항목(위 "동작 시퀀스(sequence)")이 있는 실행에만 있고, 그 밖의 extract.json은 키 추가 전과 같다. 시퀀스 항목은
`sweeps`·`reads`에 들지 않는다. `checkpoints`는 run.json `sequence.checkpoints`와 같은 차례이고 `vth`는 셀 읽기와 같은 정의(평가점 행을 셀 전압
오름차순으로 정렬한 `threshold_voltage`, 실패·skipped 체크포인트는 `{"error": "<status>: <failure.reason>"}`)다. `i_crit`는 `device`의 L·W로 구한 I_crit(cell = device.gate라 체크포인트 결과 값과 같다), `v_d`는 항목 `bias`의 drain 값이다. `vth0`는 ops[0]이 read일 때 그 체크포인트의 V_th(없으면 null)다.
`window.program`은 마지막 program op 뒤 첫 체크포인트(`op_index`가 그 op보다 큰 것)의 V_th − V_th0, `window.erase`는 마지막 erase op 뒤 첫 체크포인트의 V_th −
그 erase 직전 체크포인트(`op_index`가 그 op보다 작은 마지막 것)의 V_th(V)이고, 해당 op나 읽기가 없거나 V_th가 없으면 null이다. `retention_loss_ratio` =
1 − Σλ(첫 retain op 끝)/Σλ(그 op 시작)이다. 시작은 그 op 첫 걸음의 `q_start`, 끝은 다음 op 첫 걸음의 `q_start`(없으면 다음 op read 체크포인트의 `q_total`)이고
retain op나 끝 상태가 없거나 시작이 0이면 null이다. `fn_fit`은 첫 program op 걸음의 x = 1/|`e_center`|, y = ln(|`i_total`|/`e_center`²) 최소제곱 직선이다.
`slope`가 −B면 FN(식 F1)이고, `slope_rel_error` = slope/(−B) − 1, `eta`는 걸음마다 |`i_total`|/(2π r_a L·J(`e_center`))의 [최솟값, 최댓값](J = A E² exp(−B/E),
r_a = 반도체 영역 바깥 반지름, L = `device.L`)이다. 0인 걸음은 빼고 걸음이 3개 미만이면 `{"error": 사유 문구}`, program op가 없으면 null이다.

`device.cell`은 run.json `device`에 `cell`이 있을 때(스트링)만 있다.
스윕 직속 `points`는 고정 바이어스 행의 point 번호이고, 각 양 안의 `points`는 그 값에 쓴 point 번호다. 양을 못 구하면 `{"error": <사유 문구>}`이다.
단위: `vth`·`vth_max_gm` V, `ss` mV/dec, `mu_ext` cm^2/(V·s), `gm` S/cm.

## 배치

목록 파일 하나로 여러 구조를 돌리는 배치(`sim batch <목록>`)의 출력 형식이다. 쓰고 읽는 코드는 `opentcad.results.batch`
(`write_batch_meta`·`load_batch_meta`·`extract_batch`·`write_batch_extraction`)이고 devsim이 필요 없다.

### 폴더

```
<out>/<batch name>/
  input.yaml            목록 파일 원문
  batch.json            배치 메타(아래). 시작 때 status running, 끝에 ok|failed
  <label>/              자식 실행 폴더(위 "디렉터리"의 실행 형식, role primary). --mesh-check면 대상 자식 아래 mesh-half/
  <label>.error.txt     기준 메쉬 자식이 실패한 까닭 한 줄(실패한 경우만). mesh-half 실패는 `<label>/mesh-half.error.txt`
  batch-extract.json    L별 추출 표(아래)
  verify.json           배치 카드 S4-1…S4-3. 검증 형식 schema_version 1이고 `{schema_version, cards, diagnostics: {premises, extraction: "batch-extract.json"}}`
  report.html           배치 리포트
```

### 자식 레이블

자식 하나는 (구조 파일, solve 항목 하나)다. 레이블은 `<구조 name>.<solve name>`(예: `mosfet-2d-L0p25.idvg-sat`)이고 자식 폴더 이름이 된다.
자식 `input.yaml`은 그 구조 파일에서 `name`을 레이블로, `solve`를 그 항목 하나의 목록으로 바꾼 완전한 구조 파일이라 그대로 다시 돌릴 수 있다.
`input.yaml`·`batch.json`·`batch-extract.json`·`verify.json`·`report.html`은 예약 이름이라 레이블로 쓸 수 없다. `.error.txt`로 끝나는 레이블도 예약이다(다른 자식의 `<label>.error.txt`와 부딪히지 않게). 레이블은 서로 달라야 한다.

### batch.json

JSON은 `ensure_ascii=False, allow_nan=False`로 쓰고 임시 파일 뒤 `os.replace`로 바꾼다. `load_batch_meta`는 `kind`·`schema_version`이 다르거나
`children`이 목록이 아니면 `ResultsError`다.

| 키 | 내용 |
| --- | --- |
| `schema_version` | 1 |
| `kind` | `"opentcad.batch"` |
| `batch_version` | 목록 파일의 `batch_version`(1) |
| `name` | 배치 이름 |
| `status` | `"running"`(시작 때), `"ok"`, `"failed"`. 모든 자식이 ok이고 mesh_half가 있으면 그것도 ok일 때만 ok |
| `mesh_check` | `--mesh-check`로 돌렸는가 |
| `parallel` | `{jobs, threads, threads_policy, core_budget, memory_jobs}`. 동시 실행 설정과 코어·메모리 예산. 기록용 |
| `parallel.threads_policy` | `"fixed"`(`--threads`·API `threads`를 주어 모든 자식이 그 값) 또는 `"dynamic"`(주지 않아 부모가 자식 스레드 수를 다시 나눔, 아래). `threads`는 고정이면 준 값, 동적이면 `default_threads(jobs)`(코어 예산 ÷ `jobs`, 1–6). 남는 코어의 +1 몫은 자식의 배분값에만 쓰고 이 값에는 넣지 않는다 |
| `parallel.memory_jobs` | `{available_gib, reserve_gib, task_estimates_gib, jobs_mem, cap, chosen}`. 시작 때 가용 메모리(물리 가용과 커밋 여유 가운데 작은 값, `batch.available_memory_gib()`; 커밋 여유를 못 읽으면 물리 가용), 예약 4 GiB, 실행 작업 목록 순서(mesh-half 먼저)의 어림값, 메모리 한도, mesh-check 상한(6, 일반 배치는 null), 실제 선택한 `jobs` |
| `children` | 목록 파일 순서(끝난 순서가 아니다)의 `[{label, path, structure, solve, status, exit_code, reason, mesh_half}]` |
| `provenance` | `{created, wall_time_s, host, versions}` |

`children[]`: `path`는 배치 폴더 기준 상대 경로, `structure`는 원래 구조 파일, `solve`는 solve 항목 이름, `status`는 `pending`→`ok`/`failed`,
`exit_code`는 끝나기 전 null, `reason`은 실패 까닭(아니면 null). `mesh_half`는 mesh-check를 하지 않았거나 대상이 아니면 null이고
아니면 `{path, status, reason}`이다(`path`는 `<label>/mesh-half`).

`parallel.memory_jobs`: 작업 메모리 어림은 N = 반도체 영역 노드 수(반분 작업은 반분 메쉬, 3D는 x–y 단면 노드 × z 노드 층)로
1D·2D는 `1.55 + (0.055 + 0.05 × [continuity.electron_element를 켰는가]) × N / 1000` GiB, 3D는 `1.55 + 6.57 × (N / 74000)^1.24` GiB다.
바탕 1.55 GiB와 element 계수는 4b 모델 비교 배치에서 잰 spawn 자식 프로세스 트리의 private 최대(1D 다이오드 약 1.54 GiB, L 0.5 µm 끔 1.90 GiB,
속도 포화 켬 2.82 GiB, L 2 µm 끔 2.02 GiB, density gradient 켬 2.32 GiB)에서, 기울기 0.055는 extended·스레드 1의 Si 12835 노드 1.20 GB,
15385 노드 1.26–1.33 GB, 반분 42419 노드 2.94 GB에서 왔다. 3D 꼴(지수 1.24)은 Gmsh 3D MOS 상자 측정이고, 계수는 Si 79,050 노드
7.74–8.39 GB와 약 42,000 노드 4.68 GB 실측에 맞췄다. 이 모든 실측에서 어림이 실측 이상이다.
3D 상자 모드는 N이 전체 노드(반도체 + 절연체, 계면 노드는 영역마다)이고 둘째 항 `6.57 × (N / 74000)^1.24`에 density gradient면 1.4,
`continuity.electron_element`면 2.0을 곱한다. 근거는 6단계 계획 실측(상자 GAA L20 57,755 노드 5.04 GiB·DG 7.03 GiB, FinFET L20 74,145 노드 5.39 GiB,
GAA L1 µm 66,689 노드 5.57 GiB·DG 7.78 GiB, 1/4 GAA L20 DG 15,435 노드 2.14 GiB, 6a devsim_3dmos element 전자·정공 cubit01 35,244 노드
6.51 GiB·cubit02 68,845 노드 extended 13.23 GiB)이고 이 모든 실측에서 어림이 실측 이상이다. 늘이기 3D의 어림은 그대로다. 원통 좌표이거나 `charges`가 있는 2D도 N이 모든 영역 노드 수의 합(계면 노드는 영역마다)이다(절연체 스택 노드가 많아 반도체만 세면 모자란다, 멀티셀 M1 cell-long 34.8k 노드 자식 최고 2.05 GiB, 어림 3.5 GiB). 4a의 mesh-check 동시 12에서 private 합계 27.0 GB·가용 4.15 GB였고,
동시 6이 3723.2 s로 동시 12의 4663.0 s보다 빨랐다. 어림이 큰 작업부터 더해 가용량에서 4 GiB를 뺀 예산을 넘지 않는 개수를
`jobs_mem`으로 기록한다(최소 1). 기본 `jobs`는 작업 수·코어 예산·`jobs_mem`·mesh-check 상한(해당할 때)의 최솟값이다.
`--jobs`를 명시하면 그대로 실행하되 어림 합계가 예산을 넘으면 stdout에 경고 한 줄을 쓴다.

`parallel.threads_policy`: 작업은 어림 비용 c = 반도체 영역 노드 수(반분 작업은 반분 메쉬)가 큰 것부터 띄운다(같으면 mesh-half 먼저, 그다음 목록 순서).
`children`·결과 파일은 이 순서와 무관하게 목록 순서다. 동적일 때 돌고 있는 자식 n개의 스레드는 코어 예산 B(`core_budget`)로
t = min(6, max(1, ⌊B / n⌋)), 남는 R = B − n·t > 0이면 c가 큰 자식부터 R개에 +1(6을 넘지 않게)이다. n ≤ B이면 합이 B 이하이고
n > B(명시 `--jobs`가 B보다 클 때)는 모두 1이다. 자식을 띄울 때(새 자식을 넣어 한 번에)와 자식이 끝날 때마다 다시 나누고,
자식은 solve 직전에 부모가 고친 공유 값(`multiprocessing.Value`, 결과 폴더에 파일이 남지 않는다)을 읽어 `threads_available`만 바꾼다.
근거는 docs/experiments/devsim-parallel.md: `threads_available`은 결과 바이트를 바꾸지 않고 1에서 6 스레드까지 약 1.6–1.75배에서 포화하며,
처리량은 프로세스 수가 스레드 수보다 우세하다. 그래서 대기열이 비기 전의 빈 코어는 이득이 작고, 대기열이 빈 뒤 꼬리에 남은 자식(LPT에서는 큰 자식:
DG L 2 µm 켬 4179 s, mesh-check 반분 2616 s)에게 코어를 몰아 줄 때 이득이 크다. 스레드 수는 E-4 대상 파일에 쓰지 않는다.

### batch-extract.json

`extract_batch`가 batch.json과 자식 `extract.json`·`run.json`에서 만든다. MOSFET 자식만 쓴다: 소자 종류는 자식 `run.json`의 `device.kind`에서 읽고,
다른 종류(예: 1D 다이오드)는 행도 `extract.json` 없음 오류도 만들지 않는다(`run.json`을 읽을 수 없어 종류를 모르는 자식은 실패 기록을 위해 행으로 둔다).
MOSFET 자식이 하나도 없으면 `children`·`table`이 비고 `errors`에 까닭이 있다. JSON 규칙은 위와 같다.

```
{"schema_version": 1, "kind": "opentcad.batch-extraction", "v_dd": float | null, "v_d_lin": 0.05, "l_ref": float | null,
 "children": [자식 행…], "table": [L 행…], "errors": [str…]}
```

자식 행(목록 순서): `{label, L, v_d, vth: {value} | {error}, i_floor}`. `v_d`와 `vth`는 그 자식 `extract.json` `sweeps`에 든 유일한
게이트 스윕에서 읽는다(V_d 1.5 V 자식은 `linear_sweep`이 null이어도 `vth`가 있다). 게이트 스윕이 0개이거나 2개 이상이면 행은 error다.
status가 ok가 아닌 자식과 `extract.json`이 없거나 읽을 수 없는 자식도 행 `vth`가 `{error: <까닭>}`이고 `errors`에 `<label>: vth: <까닭>`이 오른다.
status가 ok가 아닌 자식의 까닭은 `자식 실행 실패(status <status>)`로 고정이다. batch.json의 `reason`(절대 경로가 들 수 있는 자유 문구)은 옮기지 않는다.
V_d가 V_DD인 행은 `on_off`를 더 가진다: `{ion, ioff, ioff_below_floor, ratio, ratio_is_lower_bound}`(Ion = I_d(V_g = V_DD), Ioff = I_d(V_g = 0), 둘 다 그 스윕의
고정 바이어스 행에서 읽고 `extraction.on_off`와 같다. Ioff < 1000 I_floor면 Ioff는 상한이고 비는 하한) 또는 `{error}`.

V_DD는 자식 `v_d` 가운데 0.05 V(허용 1e-9 V)가 아닌 값이다. 하나가 아니면(없거나 둘 이상) `table`이 비고 `v_dd`·`l_ref`가 null이며 까닭이 `errors`에 있다.

L 행: L(상대 1e-9로 같은 값을 묶음) 내림차순으로 `{L, labels: {lin, sat}, vth_lin, vth_sat, dvth_lin, dibl, ion, ioff, ioff_below_floor, ratio, ratio_is_lower_bound}`.
`vth_lin`·`vth_sat`는 V_d 0.05 V·V_DD 자식의 V_th, `dibl`은 `extraction.dibl(vth_lin, vth_sat, V_DD, 0.05)` mV/V, `ion` 이하는 sat 자식의 `on_off`다.
값을 못 구하면 null이고 까닭은 `errors`에 있다. 기준 길이 `l_ref`는 L = 2 µm(상대 1e-9) 행이 있으면 2 µm, 없으면 L_max다.
`dvth_lin` = `vth_lin(L)` − `vth_lin(l_ref)`[V]로 testing 4단계의 ΔV_th(L) = V_th(L) − V_th(2 µm)와 같다. 3 µm 같은 더 긴 행이 더해져도 L ≤ 2 µm 행의 값은 바뀌지 않는다.

### 바이트 불변과 `parallel`

같은 입력이면 스레드 수·동시 자식 수가 달라도 같아야 하는 파일은 자식의 `<sweep>.iv.csv`, `fields/<sweep>/*.npz`, `mesh.npz`, `mesh.msh`(Gmsh 경로만), `solver_log.csv`,
`extract.json`과 배치의 `batch-extract.json`, `verify.json`이다(npz도 파일 바이트로 비교한다). 3D 실행도 대상이다(MKL CBWR이 스레드 수와 무관하게 같은 결과를 낸다). 시각·호스트·경과 시간·병렬 설정이 든
`run.json`, `batch.json`, `engine.log`, `report.html`은 대상이 아니다. 그래서 batch-extract.json에는 시각·호스트·절대 경로를 쓰지 않는다.

batch.json의 `parallel`은 배치 전체의 동시 실행 설정이고, 자식 `run.json`의 `parallel`(`{threads, mkl_num_threads, jobs[, thread_changes]}`)은 그 자식이 돌 때의
설정이다. 둘 다 기록용이며 시험·카드는 판정에 쓰지 않는다. 단일 실행 형식 키의 뜻은 바뀌지 않는다.

### 모델 비교

모델 비교 배치는 `batch.json`의 `compare: [{model, off, on, invariant}, …]`를 따른다. `off`·`on`은
끄고 켠 자식의 레이블이고 `invariant`는 바뀌지 않을 곳을 따로 비교하는 쌍인지 나타내는 불리언(기본 false)이다.
`extract_comparisons`가 각 쌍의 자식 결과를 읽고 `write_comparison_extraction`이 같은 이름의
`batch-extract.json`에 아래 형식을 원자적으로 쓴다. L별 4a 추출 형식은 그대로다.

```json
{"kind": "model_compare", "comparisons": [{"model": "bandgap_narrowing.slotboom",
  "off": "diode-off.forward", "on": "diode-bgn.forward", "quantity": "i_fwd_rel",
  "off_value": 32.0, "on_value": 48.0, "delta": 0.5, "unit": "1", "invariant": false,
  "points": {"off": [10], "on": [10]}, "reason": null}]}
```

`comparisons`는 `compare`의 선언 순서이며, 한 쌍의 판정량이 여럿이면 아래 표 순서대로 나란히 쓴다.
`off_value`·`on_value`는 계산에 사용한 양쪽 값, `delta`는 표의 비교 값, `unit`은 **delta의** 단위(`1`은 무차원)다.
`points`는 양쪽에서 실제로 쓴 요청 점 번호의 목록이다(`vth_shift`는 각 보간의 두 점, `diode_max_rel`은
제외되지 않은 모든 점). 값을 구할 수 없으면 `off_value`·`on_value`·`delta`·`points`는 null이며 `reason`에
까닭을 쓴다. 다른 쌍이나 같은 쌍의 다른 판정량은 계산 가능한 대로 남는다. 시각·호스트·절대 경로는 쓰지 않는다.

| `model` | `invariant` | `quantity` | 양쪽 값(단위)과 `delta` |
| --- | --- | --- | --- |
| `velocity_saturation.philips` | false | `ion_rel` | V_g = V_d = 1.5 V의 I_d(A/cm), on/off − 1 |
| `velocity_saturation.philips` | true | `id_lin_rel` | V_g = 1.5 V, V_d = 0.05 V의 I_d(A/cm), on/off − 1 |
| `bandgap_narrowing.slotboom` | false | `i_fwd_rel` | V_anode = 0.5 V의 I_anode(A/cm²), on/off − 1 |
| `statistics.fermi_dirac` | false | `vbi_shift` | 열평형 점 0에서 ψ(cathode) − ψ(anode)(V), on − off |
| `statistics.fermi_dirac` | false | `psi_p_neutral` | 열평형 점 0에서 B-7 p쪽 중성 노드 중 \|Δψ\|가 가장 큰 노드의 ψ(V), \|on − off\| |
| `impact_ionization.vanoverstraeten` | false | `ib_rel` | V_g = V_d = 1.5 V의 \|I_body\|(A/cm), (on − off)/I_d,off |
| `impact_ionization.vanoverstraeten` | false | `id_rel` | V_g = V_d = 1.5 V의 I_d(A/cm), on/off − 1 |
| `impact_ionization.vanoverstraeten` | true | `diode_max_rel` | 범위 안 최대 오차 점의 I_anode(A/cm²), §0.4의 max \|on − off\|/\|off\| |
| `density_gradient.electron` | false | `vth_shift` | 정전류법(§0.8)의 V_th(V), on − off |
| `density_gradient.electron` | false | `n_interface_ratio` | 마지막 요청 점(V_g = 2.5 V, V_d = 0.05 V)의 계면 채널 가운데 n(cm⁻³), on/off |
| `density_gradient.electron` | true | `diode_max_rel` | 범위 안 최대 오차 점의 I_anode(A/cm²), §0.4의 max \|on − off\|/\|off\| |

I–V 바이어스 조회는 `V_<전극>`이 목표에서 1e-9 V 이내인 행 중 가장 작은 점 번호를 쓴다.
`vbi_shift`는 `mesh.npz`의 접촉 노드에서 ψ를 읽고, `psi_p_neutral`은 구조·재료 값으로 정한
`x ≤ x_j − W_p − 3 L_D`인 p쪽 노드를 쓴다. `n_interface_ratio`는 반도체의 `|y| ≤ 1e-12 cm`
노드 중 게이트 영역 x 범위의 가운데에 가장 가까운 노드(동률이면 작은 노드 번호)를 쓴다.
마지막 점 필드의 `meta.bias`가 각 I–V 행 및 상대 자식의 필드 바이어스와 같은지도 확인한다.

`diode_max_rel`의 전압 범위는 카드 쪽에서 `ii_diode_range=II_DIODE_RANGE`(0–0.6 V),
`dg_diode_range=DG_DIODE_RANGE`(0.3–0.6 V)로 넘긴다. 범위 안의 열평형 점은 빼고, §0.4의 잡음 바닥
제외 뒤 80% 이상이 비교되어야 한다. 필드나 범위의 요청 점이 빠졌거나 분모가 0이어서 계산할 수 없으면
정상적인 0으로 대체하지 않는다.

### 폭 비교

폭 비교 배치는 3D 자식과 같은 단면의 2D(Gmsh) 자식을 나란히 돌려 I_3D = W·I_2D(5단계)를 확인한다.
목록 파일에 `width_compare: [{3d: <3D 자식 레이블>, 2d: <2D 자식 레이블>}, …]`를 쓴다(항목마다 두 키만, 레이블은
"자식 레이블"의 `<구조 name>.<solve name>`). batch.json에는 같은 차례의 `width_compare: [{"3d", "2d"}, …]`가 남는다.

`load_batch`의 검사(위치 `width_compare.<i>`, 첫 줄만 `width_compare`):

| 거부 문구 | 조건 |
| --- | --- |
| `width_compare는 compare·reference·diagnostic과 함께 쓸 수 없다` | 모델 비교 키와 함께 썼다 |
| `모르는 자식 레이블: <이름>` | 목록의 자식에 없는 레이블이다 |
| `3d 자식은 dimension 3이어야 한다` | `3d` 자식이 3D가 아니다 |
| `2d 자식은 dimension 2이고 mesh.mesher가 gmsh여야 한다` | `2d` 자식이 2D가 아니거나 `mesh.mesher: gmsh`를 쓰지 않았다 |
| `3d와 2d 자식의 단면·물리·스윕이 다르다: <키 경로>` | 두 자식 구조 dump에서 `name`·`dimension`·`z`·`mesh.mesher`를 뺀 표가 다르다. 경로는 처음 다른 키(예: `solve.0.bias.drain`) |
| `레이블은 width_compare에 한 번만 쓴다` | 같은 레이블을 두 번 이상 썼다(두 번째 항목의 위치) |

`write_width_extraction`이 `extract_width`의 결과를 같은 이름의 `batch-extract.json`에 원자적으로 쓴다. L별·모델 비교 형식은 그대로다.

```json
{"schema_version": 1, "kind": "width_compare", "pairs": [{"3d": "mosfet-3d-tiny.lin", "2d": "mosfet-2d-gmsh-tiny.lin",
  "sweep": "lin", "v_d": 0.05, "width": 2e-05, "vth_3d": 0.81, "vth_2d": 0.809, "dvth": 0.001,
  "ss_3d": 81.0, "ss_2d": 80.0, "ss_rel": 0.0125, "points": {"3d": [40, 41], "2d": [40, 41]}, "reason": null}]}
```

`pairs`는 `width_compare`의 선언 순서다. 값은 각 자식 `extract.json`의 유일한 게이트 스윕에서 읽는다(L별 추출의 자식 행과 같은 방식).
`sweep`·`v_d`는 3D 자식 값(못 읽으면 2D 자식 값), `width`는 3D 자식 `run.json` `device.W`(cm), `vth_*`·`dvth` = `vth_3d − vth_2d`는 V,
`ss_*`는 mV/dec, `ss_rel` = `ss_3d / ss_2d − 1`(무차원), `points`는 양쪽 V_th 보간에 쓴 point 번호다(2D는 A/cm, 3D는 A라 I_crit이
각각 W = 1과 device.W로 정해져 V_th는 바로 비교된다). 못 구한 값은 null이고 `reason`에 `<3d|2d> <레이블>: <까닭>`을 `; `로 잇는다
(자식 실패, extract.json 없음, 게이트 스윕이 1개가 아님, 값 없음, device.W 없음, 두 자식의 스윕 이름·V_d가 다름). 한쪽 값이 있으면 그 값은 남는다.
batch.json에 `width_compare`가 없거나 비어 있으면 `ResultsError`다. 시각·호스트·절대 경로는 쓰지 않는다.

폭 비교 배치의 `verify.json` 카드(`opentcad.verify.cards_width`, docs/testing.md 5단계):

| 카드 | 내용 |
| --- | --- |
| S5-1 | 쌍마다 3D 자식의 반도체 전극별 I_3D 대 W·I_2D 점별 상대 오차(§0.4). 허용 0.02 |
|  | 모든 점이 잡음 바닥 아래라 비교 점이 0인 전극은 판정에서 빼고 `excluded` "잡음 바닥 아래(판정 제외)"·`threshold`·`i_abs_max`(A)를 남긴다. 쌍마다 판정된 전극이 하나 이상이어야 하고(없으면 판정 못 함), 0 < 덮개 < 80%인 전극은 실패다 |
| S5-2 | 이 파일 `pairs`의 \|dvth\| ≤ 2 mV와 \|ss_rel\| ≤ 0.02 |
| S5-3 | 각 3D 자식 verify.json의 S3-3(열평형)·S3-4(키르히호프) 통과 |
| S5-4 | 진단(warning): 3D 자식 k* 필드의 같은 (x, y) 열마다 z 방향 ψ·n 편차의 최댓값 |

### 나노

나노 배치는 3D 상자 모드 자식으로 docs/testing.md 6단계 S6-1…S6-4를 판정한다. 목록 파일에 `nano`를 쓴다:
`long: {"off": <레이블>, dg: <레이블>}`(장채널 density gradient 끔·켬)과 `short: [{lin: <레이블>, sat: <레이블>}, …]`(단채널 V_d 0.05 V·V_DD) 중
하나 이상. YAML 1.1에서 `off`는 불리언이라 키를 `"off"`로 감싼다(모델 비교 목록과 같다). batch.json에는
`nano: {"long": {"off", "dg"} | null, "short": [{"lin", "sat"}]}`가 남는다.

`load_batch`의 검사(위치 `nano`, `nano.long[.off|.dg]`, `nano.short.<i>[.lin|.sat]`):

| 거부 문구 | 조건 |
| --- | --- |
| `nano는 compare·reference·diagnostic·width_compare와 함께 쓸 수 없다` | 다른 비교 키와 함께 썼다 |
| `long과 short 중 하나 이상이 있어야 한다` | 둘 다 없다 |
| `없는 자식 레이블이다: '<이름>'` | 목록의 자식에 없는 레이블이다 |
| `<역할> 자식은 3D 상자 구조여야 한다`, `…gate 스윕이어야 한다` | 상자 모드(`boxes`·`faces`)가 아니거나 gate 스윕이 아니다 |
| `long.off에 density_gradient.electron가 켜져 있다`, `long.dg에 density_gradient.electron가 없다` | 끔·켬 모델이 뒤바뀌었다 |
| `density gradient 모델과 name 외에 두 자식 구조가 다르다: <키 경로>` | 두 long 자식 구조 dump에서 `name`·`physics.models`를 뺀 표가 다르다(모델 집합 차가 DG와 requires 닫힘이 아니면 그 문구) |
| `lin의 고정 drain 바이어스가 0.05 V가 아니다: <V>` | lin의 V_d ≠ 0.05 V |
| `sat의 V_g 스윕 격자에 0 V와 V_DD(= 고정 drain <V>)가 있어야 한다: 없는 점 <V>` | sat 격자에 0 V나 V_DD가 없다 |
| `sat의 고정 drain 바이어스(V_DD)가 lin과 같은 0.05 V다` | DIBL 분모가 0이다 |

`write_nano_extraction`이 `extract_nano`의 결과를 같은 이름의 `batch-extract.json`에 원자적으로 쓴다.

```
{"schema_version": 1, "kind": "nano", "nano": {
  "long": {"off": 자식 행, "dg": 자식 행, "dvth": float | null,
           "interface": {"off": 단면 | null, "dg": 단면 | null, "n_ratio": float | null, "reason": str | null},
           "reason": str | null} | null,
  "short": [{"lin": 자식 행, "sat": 자식 행, "structure": str, "v_dd", "dibl", "ion", "ioff", "ioff_below_floor",
             "ratio", "ratio_is_lower_bound", "reason"}]}}
```

자식 행은 `{label, sweep, v_d, vth, ss, points, L, W, i_crit, i_floor}`로 그 자식 `extract.json`의 유일한 게이트 스윕에서 읽는다
(§0.8, I_crit = 1e-7 A × W_eff/L, `W`는 run.json device.W = W_eff). `dvth` = V_th(dg) − V_th(off)(V), `v_dd`는 sat의 고정 drain 바이어스,
`dibl` = (V_th,lin − V_th,sat)/(V_DD − 0.05 V)(mV/V), `ion`·`ioff`·`ratio`는 sat 스윕의 V_g = V_DD·0 V 점에서 `extraction.on_off`와 같다
(Ioff < 1000 I_floor면 `ioff`는 상한 1000 I_floor이고 `ratio_is_lower_bound` true, 리포트는 "< 1000 I_floor"로 적는다). 전류는 A다.
`structure`는 batch.json lin 자식의 `structure`(원래 구조 name)다.

단면(S6-4 진단): 두 long 자식의 스윕 끝(마지막 요청 점, 3D 필드 저장 점에 든다) 필드에서 채널 가운데(run.json device.center에
가장 가까운 x·z 노드 층) 선을 따라 y 오름차순으로 읽은 n(y)다. `{point, bias, vg, n_interface, peak_depth_nm, profile: {depth_nm, n}}`이고
계면은 선의 첫 노드(가장 작은 y), 봉우리는 계면에서 center y까지의 반쪽에서 n이 가장 큰 노드, 깊이는 계면에서의 거리(nm)다.
`n_ratio` = n_interface(dg)/n_interface(off)이고 두 필드의 바이어스가 다르면 null과 까닭이다.
못 구한 값은 null이고 까닭은 `reason`에 `<역할> <레이블>: <까닭>`을 `; `로 잇는다. batch.json의 `nano`가 없거나 형식이 틀리면 `ResultsError`다.
시각·호스트·절대 경로는 쓰지 않는다.

나노 배치의 `verify.json` 카드(`opentcad.verify.cards_nano`, S6 카드만 낸다):

| 카드 | 내용 |
| --- | --- |
| S6-1 | SS(long.off) 59.3–61.4 mV/dec. long.off의 V_d가 0.05 V가 아니거나 long이 없으면 해당 없음 |
| S6-2/<lin 구조 이름> | short 항목마다: SS(lin) ≥ 59.3 mV/dec, DIBL ≥ 0, Ion > Ioff. short가 없으면 `S6-2` 하나가 해당 없음 |
| S6-3 | ΔV_th > 0이고 7–63 mV. 세부에 E_1/q(`estimate_subband_shift`, long.dg 자식 input.yaml의 채널 Si 상자 단면)와 비 ΔV_th/(E_1/q) |
| S6-4 | 진단(warning, 종료 코드에 들지 않는다): `n_ratio` < 1이고 봉우리 깊이(dg) > 봉우리 깊이(off)면 통과 표시 |

### 갇힌 전하(trap)

갇힌 전하 배치는 수직 gate 얇은 막 셀(원통 또는 직교)에서 전하 없는 기준과 전하 상자를 넣은 자식의 V_th 차를
fixed_charge.md 식 4–6의 해석식과 견준다. 목록 파일에 `trap: {pairs: [{reference: <레이블>, charged: <레이블>}, …], planar_limit: <bool, 기본 false>}`을
쓴다. 같은 reference를 여러 쌍이 써도 된다. batch.json에는 `trap: {"pairs": [{"reference", "charged"}], "planar_limit": bool}`이 남는다.

`load_batch`의 검사(위치 `trap`, `trap.pairs.<i>[.reference|.charged]`, `trap.planar_limit`):

| 거부 문구 | 조건 |
| --- | --- |
| `trap은 compare·reference·diagnostic·width_compare·nano와 함께 쓸 수 없다` | 다른 비교 키와 함께 썼다 |
| `없는 자식 레이블이다: '<이름>'` | 목록의 자식에 없는 레이블이다 |
| `reference와 charged에 같은 레이블을 쓸 수 없다` | 쌍의 두 레이블이 같다 |
| `MOSFET gate 스윕 하나여야 한다` | 자식이 MOSFET이 아니거나 스윕 전극이 gate가 아니다 |
| `charges·name·스윕 격자(from/to/step/segments) 외에 두 자식 구조가 다르다: <키 경로>` | 두 구조 dump에서 `name`·`charges`와 스윕 `from`·`to`·`step`·`segments`를 뺀 표가 다르다 |
| `planar_limit은 직교 쌍 하나와 원통 쌍 둘 이상이어야 한다(직교 <n>, 원통 <m>)` | `planar_limit`인데 쌍의 좌표계 수가 맞지 않는다 |
| `원통 쌍의 스택이 직교 쌍과 다르다(반도체 바깥면 기준): <차이>` | 반도체와 그 바깥 영역의 x(반도체 x 위끝 기준)·y·재료, 0이 아닌 전하 상자의 x·y·conc가 직교 charged와 다르다(길이 허용 1e-9 × 스택 바깥 x) |

`write_trap_extraction`이 `extract_trap`의 결과를 같은 이름의 `batch-extract.json`에 원자적으로 쓴다.

```
{"schema_version": 1, "kind": "trap",
 "pairs": [{"reference", "charged", "coordinates": "cartesian" | "cylindrical" | null, "vth_ref", "vth", "dvth", "dvth_analytic", "ratio",
            "i_crit": {"reference", "charged"}, "premises": [str], "errors": [str]}],
 "planar_limit": {"cartesian": int | null, "cylindrical": [{"pair", "r0", "ratio_sim", "ratio_analytic"}], "errors": [str]} | null}
```

`vth_ref`·`vth`는 두 자식 `extract.json`의 유일한 게이트 스윕 V_th(§0.8 정전류법, V), `dvth` = V_th(charged) − V_th(reference),
`dvth_analytic`은 charged run.json에서 `verify.analytic.trap_inputs`로 읽은 인자의 `dvth_cylindrical`(원통, 식 4–5) 또는 `dvth_planar`(직교, 식 6),
`ratio` = `dvth`/`dvth_analytic`다. `coordinates`는 run.json `device.coordinates`(없으면 cartesian)이고 charged를 못 읽으면 reference에서 읽는다.
`i_crit`는 두 자식 extract.json의 I_crit(A)이고, `premises`는 `analytic.premises`(Q1 긴 게이트, Q2 같은 I_crit, Q3 전하가 게이트 아래)의
위반 목록이다(빈 목록이면 모두 만족). 못 구한 값은 null이고 까닭은 `errors`에 `<역할> <레이블>: <까닭>`으로 든다.

`planar_limit`(목록의 `planar_limit`이 true일 때만, 아니면 null): `cartesian`은 직교 쌍 번호, 원통 쌍마다 `r0` = 반도체 영역 x 아래끝(cm,
채널 안쪽 반지름), `ratio_sim` = ΔV_th(원통)/ΔV_th(직교), `ratio_analytic` = 해석식끼리의 같은 비다. 직교 쌍이 하나가 아니면
`cartesian`과 비가 null이고 까닭이 `errors`에 있다. batch.json의 `trap`이 없거나 형식이 틀리면 `ResultsError`다. 시각·호스트·절대 경로는 쓰지 않는다.

배치 카드는 `opentcad.verify.cards_multicell`의 `run_cards_trap`·`write_verify_trap`(SM1)이다.
메모리 어림(`parallel.memory_jobs`)에서 원통이거나 `charges`가 있는 2D 자식은 N이 모든 영역 노드 수의 합(계면 노드는 영역마다)이다.
절연체 스택이 노드의 큰 몹이라 반도체만 세면 모자라고, 이 N으로 cell-long(실측 최대 개인 메모리 1.17 GiB) 어림이 실측 이상이다.

### 간섭(interference)

스트링 간섭 배치는 선택 WL을 고른 스트링(run.json `device.cell`이 있는 자식)에서 이웃 WL 전하만 다른 두 자식의 V_th 차를
간격·패턴별로 모은다(multicell/string.md 식 S7–S8). 목록 파일에 쓴다:

```yaml
interference:
  pairs:                              # 하나 이상. reference와 charged는 name·charges conc·스윕 격자만 다르다
    - {reference: <레이블>, charged: <레이블>}
  single: <레이블>                    # 선택: 단일 셀 기준(WL 하나 스트링)
  mirror: [[<charged>, <charged>]]    # 선택: 거울 쌍(pairs의 charged 레이블)
  symmetric: [<레이블>]               # 선택: 대칭 패턴 자식
```

batch.json에는 `interference: {"pairs": [{"reference", "charged"}], "single": str | null, "mirror": [[a, b]], "symmetric": [str]}`가 남는다.

`load_batch`의 검사(위치 `interference`, `interference.pairs.<i>[.reference|.charged]`, `interference.single`, `interference.mirror.<i>`,
`interference.symmetric.<i>`). 여러 WL 자식인지는 검사된 구조(WL = gate와 같은 x의 수직 선분 oxide 전극, y 아래끝 오름차순)로 본다.
WL의 conc는 그 WL y 구간과 겹치는 전하 상자 conc의 합이다.

| 거부 문구 | 조건 |
| --- | --- |
| `interference는 compare·reference·diagnostic·width_compare·nano·trap과 함께 쓸 수 없다` | 다른 비교 키와 함께 썼다(위치 `interference`) |
| `없는 자식 레이블이다: '<이름>'` | 목록의 자식에 없는 레이블이다 |
| `reference와 charged에 같은 레이블을 쓸 수 없다` | 쌍의 두 레이블이 같다 |
| `MOSFET gate 스윕 하나여야 한다` | 자식이 MOSFET이 아니거나 스윕 전극이 gate가 아니다(pairs·single·symmetric) |
| `스트링(WL 여러 개 중 선택 WL 하나)이 아니다` | 쌍의 자식에 `mosfet_geometry(...).cell`이 없다 |
| `charges·name·스윕 격자(from/to/step/segments) 외에 두 자식 구조가 다르다: <키 경로>` | trap과 같은 비교(`_trap_view`) |
| `선택 WL <이름>의 전하 conc가 두 자식에서 다르다` | 선택 WL의 conc가 다르다 |
| `단일 셀 기준은 WL이 하나여야 한다(WL <n>개)` | single 자식의 WL이 하나가 아니다 |
| `pairs의 charged 레이블 둘이어야 한다: […]` | mirror 항목이 둘이 아니거나 pairs의 charged가 아닌 레이블이 있다 |
| `WL 순서의 전하 conc 목록이 회문이 아니다: […]` | symmetric 자식의 WL conc 목록이 뒤집어도 같지 않다 |

`write_interference_extraction`이 `extract_interference`의 결과를 `batch-extract.json`에 원자적으로 쓴다. 카드·리포트는 아직 없다
(`run_batch`는 추출만 하고 verify.json·report.html을 쓰지 않는다).

```
{"schema_version": 1, "kind": "interference",
 "pairs": [{"reference", "charged", "cell", "n_wl", "selected", "spacing", "programmed": [int], "vth_ref", "vth", "dvth",
            "i_crit": {"reference", "charged"}, "errors": [str]}],
 "groups": [{"n_wl", "selected", "programmed": [int], "pairs": [int], "spacing": [float], "dvth": [float | null]}],
 "single": {"label", "vth", "far_pair", "vth_far", "dv",
            "series": {"dv_series", "ss_loc", "alpha_g", "kappa_s", "kappa_d", "r_pass": [float], "r_n", "i_crit", "errors": [str]} | null,
            "errors": [str]} | null,
 "mirror": [{"a", "b", "dvth_a", "dvth_b", "diff", "rel"}],
 "symmetric": [{"label", "max_abs_dpsi", "unmatched", "errors": [str]}],
 "superposition": [{"reference", "both", "sum", "diff"}]}
```

- `pairs`: 목록 순서. `cell`은 charged run.json `device.cell`, `n_wl` = len(`device.cells`), `selected`는 `cells` 안 위치,
  `spacing`(cm)은 선택 WL gate y 구간과 가장 가까운 다른 WL gate y 구간 사이 간격(run.json structure contacts, WL 하나면 null),
  `programmed`는 reference와 charged에서 conc가 다른 WL의 선택 기준 상대 위치 목록(예 [-1]은 source 쪽 이웃).
  `vth_ref`·`vth`는 두 자식 extract.json의 유일한 게이트 스윕 V_th(V), `dvth` = vth − vth_ref, `i_crit`는 두 자식의 I_crit(A).
  못 구한 값은 null이고 까닭은 `errors`에 `<역할> <레이블>: <까닭>`으로 든다. SS 추출 까닭은 넣지 않는다(SS를 옮기지 않는다).
- `groups`: (n_wl, selected, programmed)가 같은 쌍을 spacing 오름차순으로 모은 것(`pairs`는 행 번호). 묶음 순서는 첫 행의 목록 순서다.
  programmed가 null인 행은 들지 않는다.
- `single`(목록에 single이 있을 때, 없으면 null): `vth`는 single 자식 V_th, `far_pair`는 간격 점이 셋 이상인 묶음 중 n_wl 3·가운데 선택(selected 1)의
  최원 간격 행 번호, `vth_far`는 그 행의 vth_ref, `dv` = vth_far − vth. 그런 묶음이 없으면 far_pair·vth_far·dv·series가 null이고 까닭이 `errors`에 있다.
  `series`는 식 S8 진단: `ss_loc`(V/dec, 식 S8b), `alpha_g`·`kappa_s`·`kappa_d`(식 S8a), `r_pass`(Ω, 통과 셀마다 `cells` 순서, 식 S8c),
  `r_n`(Ω, 식 S8d), `i_crit`(A, far 행 reference extract.json), `dv_series`(V, 식 S8). 못 구하면 값은 null이고 까닭이 `series.errors`에 있다.
- `mirror`: 목록 mirror 쌍마다 두 charged 행(같은 charged가 여러 행이면 첫 행)의 dvth, `diff` = |dvth_a − dvth_b|,
  `rel` = diff / (0.5(|dvth_a| + |dvth_b|)). 하나라도 없으면 null.
- `symmetric`: 자식의 첫 스윕 점 0 필드(`fields/<스윙>/0000.npz`)의 영역별 Potential을 mesh.npz `region/<r>/coords`로
  (r, z) ↔ (r, z_min + z_max − z) 짝지어(좌표는 소자 길이 z_max − z_min의 1e-9 배를 단위로 반올림) |ψ − ψ_거울|의 최댓값 `max_abs_dpsi`(V)와
  짝 없는 노드 수 `unmatched`. unmatched가 0이 아니거나 파일을 못 읽으면 까닭이 `errors`에 있다.
- `superposition`: 같은 reference에 programmed [-1], [1], [-1, 1] 쌍이 모두 있으면 `both` = dvth([-1, 1]),
  `sum` = dvth([-1]) + dvth([1]), `diff` = both − sum(진단).

batch.json의 `interference`가 없거나 형식이 틀리면 `ResultsError`다. 시각·호스트·절대 경로는 쓰지 않는다.

### 패턴(pattern)

셀 패턴 배치는 패턴 코드마다 읽기(read) 자식 하나(모든 WL을 읽음, 위 "셀 읽기(read)")를 돌려 셀 V_th의 위치·상태별 분포,
간섭 ΔV_th, 인접 상태 마진을 낸다(multicell/string.md 식 S10). 목록 파일에 쓴다(자식과 목록은 `multicell.patterns.write_pattern_batch`가 쓴다):

```yaml
pattern:
  states: [0, -3.33e18, -6.67e18, -1e19]   # 상태 번호 = 위치, 0번이 기준(지움). 서로 다른 conc 둘 이상(10개 이하)
  judge: true                              # 선택(기본 false): SM3-2를 판정한다
```

batch.json에는 `pattern: {"states": [float], "judge": bool}`이 남는다. 자식의 코드는 WL(y 아래끝 오름차순, wl0이 source 쪽)마다
그 WL y 구간과 겹치는 전하 상자 conc의 합(`structure.batch.wl_concs`)을 states에 상대 1e-9로 맞춘 상태 번호의 숫자열이다.
읽기 solve 자식은 pattern·read_check 목록에만 쓸 수 있다(그 밖의 목록은 `children.<i>`에서 거부, `run_batch`는 폴더를 건드리기 전 ValueError).

`load_batch`의 검사(위치 `pattern`, `pattern.states`, `pattern.children.<i>`, i는 자식 번호):

| 거부 문구 | 조건 |
| --- | --- |
| `pattern은 compare·reference·diagnostic·width_compare·nano·trap·interference·read_check와 함께 쓸 수 없다` | 다른 비교 키와 함께 썼다 |
| `states는 서로 다른 conc 둘 이상이다` | states가 둘 미만이거나 상대 1e-9 안에서 같은 둘이 있다 |
| `states는 10개 이하다(코드 한 자리 = 상태 하나)` | states가 10개를 넘는다 |
| `읽기(read) solve 자식이 아니다` | pattern 목록의 자식은 모두 읽기다 |
| `읽기 cells가 WL 전부가 아니다(WL <n>개, 읽기 <m>개)` | 읽기 cells 집합이 WL 집합과 다르다 |
| `WL '<wl>' conc <c>가 states에 없다` | WL conc가 어느 상태와도 상대 1e-9 안에 없다 |
| `첫 자식과 charges conc·name·solve·device.gate 밖에서 다르다: <키 경로>` | 첫 읽기 자식과 구조 dump가 다르다 |
| `패턴 '<코드>'이 '<레이블>'과 겹친다` | 같은 코드의 자식이 둘이다 |
| `읽기 at이 첫 자식과 다르다` | 읽기 `read.at`(V_read 목록)이 첫 읽기 자식과 다르다(한쪽만 at이 있어도 다르다) |

기준 패턴 p_k(식 S10a)가 목록에 없어도 거부하지 않는다(추출이 null과 까닭을 낸다).

`write_pattern_extraction`(`opentcad.results.batch_pattern`)이 `extract_pattern`의 결과를 `batch-extract.json`에 원자적으로 쓴다.

```
{"schema_version": 1, "kind": "pattern", "states": [float], "cells": [wl],
 "children": [{"label", "code", "vth": [float|null], "dvth": [float|null], "i_crit": [float|null], "n_points": [int|null], "errors": [str]}],
 "positions": [{"cell", "vth": {"<상태 번호>": stats}, "dvth": {"<상태 번호>": stats}}],
 "states_summary": {"vth": {"<상태>": stats}, "dvth": {"<상태>": stats}},
 "margin": {"positions": [{"cell", "pairs": [m]}], "all": [m]},
 "mirror": {"pairs": int, "diff": stats} | null, "superposition": {"count": int, "residual": stats} | null,
 ["vread": {"at": [V], "unit": str | null, "positions": [{"cell", "i": {"<상태>": [stats … at 차례]}}],
            "states_summary": {"<상태>": [stats … at 차례]}, "pairs": [r]},]
 "errors": [str]}
stats = {"count", "n_missing", "min", "max", "mean", "std", "p05", "p25", "p50", "p75", "p95"}
m = {"low": i, "high": i+1, "max_low", "min_high", "margin": min_high − max_low, "v_read": (min_high + max_low)/2, "complete": bool}
r = {"at": V, "low": i, "high": i+1, "min_low", "max_high", "ratio", "n_low", "n_low_on", "n_high", "n_high_off"}
```

`vread`가 있으면 `children` 행마다 `n_points` 다음에 `"i_read": [[A | null … at 차례] … 셀 차례] | null`이 붙는다.

- `children`: batch.json `children` 순서(목록 순서). `cells`는 첫으로 읽힌 자식 run.json `device.cells`이고 모든 목록은 이 차례다.
  `code`는 자식 run.json `structure`의 WL conc를 states에 맞춘 코드(못 맞추면 null). 셀 `vth`·`i_crit`·`n_points`(평가점 수)는
  자식 extract.json `reads`의 유일한 항목에서 읽는다(자식 status와 무관하게 읽어 실패한 셀만 null이다). 셀이 없거나 `vth`가 error면 셋 다 null이고
  까닭 `<레이블> <셀>: <까닭>`이 `errors`에 든다.
- `dvth`(식 S10a): ΔV_th(p, k) = V_th(p, k) − V_th(p_k, k), p_k = `reference_code(p, k)` 자식. p_k 자식이 없으면 null과
  `<레이블> <셀>: 기준 패턴 <코드> 없음`, 둘 중 V_th가 null이면 null이다. p = p_k이면 0이다.
- stats: null을 빼고 값을 오름차순 정렬해 count(값 수), n_missing(null 수), min, max, mean = `math.fsum`/n,
  std = sqrt(fsum((x − mean)²)/(n − 1))(n < 2면 null), 백분위 p는 h = (n − 1)·p/100, k = floor(h), x[k] + (h − k)(x[min(k+1, n−1)] − x[k])
  (numpy `percentile`의 `method="linear"`과 같다). count 0이면 값은 null이다. 정렬 뒤 계산하므로 자식 순서와 무관하다
  (`positions`·`states_summary`·`margin`·`mirror`·`superposition`은 batch.json `children` 순서를 바꿔도 바이트가 같다).
- `positions`: WL마다 그 위치 셀이 상태 s인 자식들의 V_th·ΔV_th stats(모든 상태 번호가 키로 있다). `states_summary`: 모든 위치를 합친 상태별 stats.
- `margin`(식 S10b): 상태 번호 순서의 인접 쌍 (i, i+1)마다 `max_low` = 상태 i V_th의 max, `min_high` = 상태 i+1 V_th의 min
  (위치별은 `positions`의 stats, `all`은 `states_summary`의 stats). 한쪽이 비면 `margin`·`v_read`는 null이고, 비거나 null(누락)이
  있으면 `complete`는 false다.
- `mirror`(진단): 코드 c와 뒤집은 코드가 둘 다 있고 c < 뒤집은 c(사전순, 회문 제외)인 쌍마다 셀 k와 n−1−k의
  V_th(c, k) − V_th(뒤집은 c, n−1−k) stats. `pairs`는 쌍 수. 쌍이 없으면 null.
- `superposition`(진단): 셀 k 말고 지움이 아닌 셀이 둘 이상인 (c, k)마다 잔차 = ΔV_th(c, k) − Σ_j ΔV_th(q_kj, k)
  (q_kj = 셀 k와 j만 c와 같고 나머지가 0인 코드). 항이 하나라도 없으면 뺀다. `count`는 계산한 잔차 수, 하나도 없으면 null.
- `vread`(V_read 전류, multicell/string.md 식 S11): 자식 run.json 읽기 선언에 `read.at`이 있는 자식이 하나라도 있을 때만 있다.
  at이 있는 자식이 없으면 `vread` 키도 자식 행의 `i_read` 키도 없다(at 없는 배치의 batch-extract.json은 이 키를 더하기 전과 같다).
  `at`과 `unit`은 batch.json `children` 차례로 at이 있는 첫 자식의 run.json `read.at`과 `units.terminal_current`(원통 스트링은 `A`)다.
  자식 `i_read`는 셀(`cells` 차례) × at 차례의 drain 전류로, 자식 extract.json `reads` 셀 `at`의 `i_drain`이다.
  자식 at이 `vread.at`과 다르거나 없으면 `i_read`는 null이고 까닭 `<레이블>: 읽기 at이 vread.at과 다르다(<V>, … V)`·
  `<레이블>: 읽기 at이 없다`가 `errors`에 든다(목록 검사가 거부하므로 손으로 고친 폴더에서만 생긴다).
  못 구한 전류(`at` 항목이 `error`, 셀 `at`이 없거나 전압이 다름)는 null이고 까닭 `<레이블> <셀> V_read <V> V: <까닭>`이 든다
  (닿지 못한 V_read는 status, V_th가 실패한 셀은 `skipped`). 셀이 reads에 없거나 extract.json을 못 읽으면 전류는 null이고 까닭은 V_th 쪽 하나다.
  `positions`·`states_summary`는 i_read가 있고 코드가 있는 자식만으로 V_read마다(at 차례 목록) 위 stats를 낸다.
  `pairs`는 at 차례 × 상태 쌍 (i, i+1) 차례이고 모든 위치를 합친다. `min_low` = 상태 i 셀 전류의 min, `max_high` = 상태 i+1 셀 전류의 max
  (null은 빼고, 값이 없으면 null). `ratio` = min_low/max_high(식 S11a)이고 둘 중 null이거나 max_high ≤ 0이거나 몫이 유한하지 않으면 null이다
  (JSON에 NaN·inf가 없다). `n_low`·`n_high`는 전류가 있는 셀 수, `n_low_on` = 상태 i 셀 가운데 I ≥ 그 셀 `i_crit`인 수,
  `n_high_off` = 상태 i+1 셀 가운데 I < 그 셀 `i_crit`인 수(식 S11b, `i_crit`가 null인 셀은 세지 않는다).
  min·max·셈과 stats는 자식 순서와 무관하다(`vread`는 batch.json `children` 순서를 바꿔도 바이트가 같다).
- `errors`: 자식 `errors`를 차례로 잇고 배치 수준 까닭(WL 목록을 읽은 자식이 없다, 같은 코드의 자식이 둘이다: 앞 자식을 쓴다)을 더한다.

batch.json의 `pattern`이 없거나 형식이 틀리면 `ResultsError`다. 시각·호스트·절대 경로는 쓰지 않는다. 판정 카드 SM3-2는
`verify/cards_pattern.py`, report.html 패턴 절(`vread`가 있으면 "V_read 전류" 표: V_read마다 상태 쌍의 min I(low), max I(high), 비,
켜짐·꺼짐 판별 수)은 `report/batch_pattern.py`가 쓴다.

### 읽기 대조(read_check)

읽기 대조 배치는 같은 셀을 읽기(목표 풀이)와 gate 스윕(정전류법)으로 잔 V_th, 또는 읽는 차례만 다른 두 읽기 자식의 셀 V_th를
견준다. 목록 파일에 쓴다(`multicell.patterns.write_read_check_batch`):

```yaml
read_check:
  sweep: [{read: <읽기 레이블>, sweep: <스윕 레이블>}]   # 둘 중 하나 이상
  order: [[<읽기 레이블>, <읽기 레이블>]]
```

batch.json에는 `read_check: {"sweep": [{"read", "sweep"}], "order": [[a, b]]}`가 남는다.

`load_batch`의 검사(위치 `read_check`, `read_check.sweep.<i>[.read|.sweep]`, `read_check.order.<i>`):

| 거부 문구 | 조건 |
| --- | --- |
| `read_check는 compare·reference·diagnostic·width_compare·nano·trap·interference·pattern과 함께 쓸 수 없다` | 다른 비교 키와 함께 썼다 |
| `read_check에는 sweep이나 order가 하나 이상 필요하다` | 둘 다 비었다 |
| `없는 자식 레이블이다: '<이름>'` | 목록의 자식에 없는 레이블이다 |
| `읽기(read) solve 자식이 아니다` | sweep의 read 또는 order의 자식이 읽기가 아니다 |
| `MOSFET gate 스윕 하나여야 한다` | sweep의 sweep 자식이 읽기이거나 MOSFET gate 스윕이 아니다 |
| `스윕 gate '<wl>'이 읽기 cells에 없다` | 스윕 자식의 device.gate를 읽기 자식이 읽지 않는다 |
| `두 자식의 읽기 cells 집합이 다르다` | order 쌍의 읽기 cells 집합이 다르다 |
| `name·solve·device.gate 밖에서 두 자식 구조가 다르다: <키 경로>` | 두 구조 dump가 다르다(charges conc 포함) |

`write_read_check_extraction`(`opentcad.results.batch_read_check`)이 `extract_read_check`의 결과를 `batch-extract.json`에 원자적으로 쓴다.

```
{"schema_version": 1, "kind": "read_check",
 "sweep": [{"read", "sweep", "cell", "vth_read", "vth_sweep", "diff", "errors": [str]}],
 "order": [{"a", "b", "cells": [wl], "vth_a": [float|null], "vth_b": [float|null], "max_abs_diff", "errors": [str]}],
 "errors": [str]}
```

- `sweep`: `cell`은 스윕 자식 run.json `structure.device.gate`, `vth_sweep`은 스윕 자식 extract.json의 유일한 게이트 스윕 `vth.value`
  (status가 ok인 자식만), `vth_read`는 읽기 자식 extract.json `reads`의 그 셀 V_th, `diff` = vth_read − vth_sweep(V).
- `order`: `cells`는 a의 읽기 차례, `vth_a`·`vth_b`는 그 차례의 셀 V_th, `max_abs_diff` = max |vth_a − vth_b|(둘 다 값인 셀에서, 없으면 null).
- 못 구한 값은 null이고 까닭은 행 `errors`에 `<역할> <레이블>[ <셀>]: <까닭>`(sweep 행) 또는 `<레이블>[ <셀>]: <까닭>`(order 행)으로,
  최상위 `errors`는 행 까닭을 차례로 잇는다.

batch.json의 `read_check`가 없거나 형식이 틀리면 `ResultsError`다. 시각·호스트·절대 경로는 쓰지 않는다.

## 확장 방침

2D·3D는 같은 형식을 쓴다. `coords`가 (N, dim)이고 영역마다 키가 따로 있으며 edge 연결이 들어 있으므로, 새 키를 더하되
기존 키의 뜻은 바꾸지 않는다. 뜻이 바뀌면 `schema_version`을 올린다.
