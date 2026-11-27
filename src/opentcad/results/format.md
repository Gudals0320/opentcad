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
  <sweep>.iv.csv        스윕별 I-V 표(수렴한 요청 점만)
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
| `units` | `{length: cm, potential: V, concentration: cm^-3, edge_current_density: A/cm^2, terminal_current: A/cm^2(1D) 또는 A/cm(2D)}`(아래 "단자 전류 단위") |
| `current_method` | `"contact_current"`(DEVSIM) 또는 `"recombination_integral"`(참조 솔버) |
| `precision` | `{extended_solver, extended_model, extended_equation}`(없으면 null) |
| `solver_settings` | 수렴 허용치·반복 상한·최소 스텝 등 자유 dict(없으면 null) |
| `parallel` | `{threads, mkl_num_threads, jobs}`. DEVSIM 모델 평가 스레드 수, 실행 중 MKL 스레드 수(MKL이 아니면 null), 이 실행이 속한 동시 실행 수. 기록용이며 시험·카드는 이 키를 판정에 쓰지 않는다(없으면 null) |
| `temperature` | K |
| `parameters` | `{재료: {이름: {value, unit, source}}}`. 실제로 쓴 값과 출처 |
| `structure` | 검증된 구조의 내부 단위 dump |
| `mesh` | `{file: "mesh.npz", regions: [{name, material, n_nodes, n_edges}], contacts: [{name, type, regions, n_nodes}]}`. `contacts` 순서가 iv.csv 전극 열 순서. `n_nodes`는 전극이 영역마다 차지하는 노드 수의 합 |
| `fields` | `{node: [...], edge: [...]}`. 실제로 저장한 양만 |
| `sweeps` | `[{name, contact, from, to, step, n_requested, bias, segments, field_points, n_converged, status, failure, iv, fields_dir}]`. 스윕 `status`는 `running`→`ok`/`failed`. `bias`·`segments`·`field_points`는 아래 "스윕 선언의 bias·segments·field_points" |
| `children` | `[{label, path, role}]` |
| `diagnostics` | 자유 dict(선택, 예: 참조 솔버 edge_spread) |
| `provenance` | `{created, wall_time_s, host, versions: {opentcad, devsim\|null, python, numpy, scipy, matplotlib}, engine: {...}\|null}`. `created`·`wall_time_s`는 writer가 채운다 |

`failure`(스윕이 실패한 경우, 아니면 null): `{target_bias, last_converged_bias, last_step, attempts, reason}`,
`reason`은 `"min_step"`, `"max_retries"`, `"exception: <내용>"` 중 하나.

## `<sweep>.iv.csv`

열: `point, V_<c>…, In_<c>, Ip_<c>, I_<c>…`. 전극 `<c>`는 `mesh.contacts` 순서(구조 파일 순서)이고, `V_<c>` 열을 전극마다 먼저 모두 쓴 뒤
전극마다 `In_<c>, Ip_<c>, I_<c>` 세 열을 차례로 쓴다. 수렴한 요청 점만 한 줄씩 있다. `point`는 요청 격자 번호이고,
빠진 번호는 그 점이 수렴하지 않았거나 저장되지 않았다는 뜻이다. 실수는 `format(x, ".17g")`(왕복 정확)로 쓴다.
단위는 `run.json`의 `units`를 따른다. `Sweep.columns`는 열 이름 → numpy 배열(`point`는 int64, 나머지 float64)이다.

## `solver_log.csv`

long 형식, 머리줄 `sweep, attempt, point, contact, bias, step, converged, iterations, region, equation, abs_error, rel_error`.
시도마다 총계 행(`region`·`equation`이 빈 칸) 하나와, (영역, 방정식)마다 마지막 반복의 오차 행을 쓴다.
열평형 단계는 `sweep = equilibrium`. 반분 중간 점은 `point`가 빈 칸이다. 불리언은 `true`/`false`, 실수는 `.17g`,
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
| `contact/<c>/<r>/nodes` | (K,) int64 | 전극이 영역 r에서 차지하는 노드 번호 |

## `fields/<sweep>/<k:04d>.npz`

`np.savez`(비압축), `allow_pickle=False`로 읽힌다. 키:

- `meta`: 0차원 유니코드 배열. JSON 문자열 `{sweep, point, bias: {전극: V}}`.
- `region/<r>/Potential`, `Electrons`, `Holes`, `USRH`: (N,) 노드 양.
- `region/<r>/ElectronCurrent`, `HoleCurrent`, `ElectricField`: (E,) edge 양, edge 방향은 `mesh.npz`의 `edges`(n0 → n1).

저장한 양만 `run.json`의 `fields`에 오른다. 필드를 주지 않은 점은 npz를 만들지 않는다.
점 기록은 원자적이다: `add_point`는 npz를 `.npz.tmp`로 쓰고 iv.csv 행을 덧붙인 뒤에야 `.npz`로 바꾼다. 덧붙이기가 실패하면 그 점의 npz는 남지 않는다.

## 읽기 계약

`load_run(path) -> Run(path, meta, mesh, sweeps)`. `Run.fields(sweep, point) -> Fields(meta, node, edge)`(`node`·`edge`는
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

## 단자 전류 단위

`units.terminal_current`는 1D가 `A/cm^2`, 2D가 `A/cm`(소자 폭 W = 1 cm당 전류)이다. `units.edge_current_density`는 둘 다 `A/cm^2`다.

## 산화막 전극

`type`이 `oxide`인 전극(게이트)은 DC에서 캐리어 방정식이 없어 전류가 정의상 0이다. iv.csv의 그 전극 `In_`·`Ip_`·`I_` 값은 0.0이다.

## 점 번호와 고정 바이어스

모든 스윕의 점 0은 모든 전극 0 V 열평형이다. 스윕 선언에 `bias`가 있으면 점 1은 "고정 바이어스를 모두 건 뒤 스윕 전극 = from"이고,
스윕 격자의 둘째 점부터 점 2, 3, …이다. `bias`가 없으면 격자의 둘째 점이 점 1이다. `n_requested` = 격자 점 수 + (`bias`가 있으면 1).

## 스윕 선언의 bias·segments·field_points

스윕 선언(`run.json` `sweeps[]`)에 키 셋을 더한다(키 추가는 뜻을 바꾸지 않으므로 `schema_version`은 1 그대로).

- `bias`: `{전극: V}` 고정 바이어스(스윕 전극 제외) 또는 null. 선언 순서대로 하나씩 올린다.
- `segments`: `[{from, to, step}]` 구간 스윕 또는 null. 있으면 `to`는 마지막 목표이고 `step`은 null이다.
- `field_points`: 필드 npz를 쓴 점 번호 목록(오름차순). writer가 필드를 쓴 점으로 채운다. 1D는 필드를 저장한 수렴 점 전부다.

1D는 `bias`·`segments`가 null이다. writer는 선언에 두 키가 없으면 null로 쓴다.

## device

`run.json` `device`: 1D는 `{"kind": "diode"}`(또는 null·키 없음). MOSFET은
`{kind, channel, roles: {gate, source, drain, body}, L, t_ox, W, C_ox, x_j, n_a, n_d, gate_region, semiconductor_region}`이고
길이 cm, `C_ox` F/cm^2, 농도 cm^-3, `W` = 1.0 cm이다. `L`은 source 쪽 n+ 상자 끝과 drain 쪽 n+ 상자 시작 사이의 거리,
`t_ox`는 gate 전극이 놓인 절연체 영역의 y 폭, `C_ox` = ε_ox/`t_ox`다. `Run.device`는 값이 없으면 `{"kind": "diode"}`를 준다.

## mesh-half 하위 실행

`--mesh-check`가 만드는 하위 실행이다. `<출력>/<name>/mesh-half/`에 같은 형식으로 쓰고 `role`은 `"mesh-half"`이다. 부모 `children`에
`{label: "mesh-half", path: "mesh-half", role: "mesh-half"}`로 올린다. 같은 구조·물리·솔버 설정·스윕이고 메쉬 노드 좌표만 축마다
이분(모든 간격의 가운데 점을 더함)한 격자다. 닫힌 실행의 `children`은 `opentcad.results.register_child(부모, label, path, role)`로 올린다
(같은 label은 바꿔 넣고, 모르는 role은 `ValueError`).

## extract.json

`run`의 추출 단계가 `<출력>/<name>/extract.json`(그리고 mesh-half에도 따로)에 쓴다. JSON은 `ensure_ascii=False, allow_nan=False`.

```
{"schema_version": 1, "kind": "opentcad.extraction",
 "device": {kind, channel, L, t_ox, W, C_ox},
 "i_crit": float, "i_floor": float, "i_leak": float | null,
 "linear_sweep": str | null,
 "sweeps": {<이름>: {"v_d": float, "points": [int],
    "vth": {"value", "points"} | {"error"},
    "ss": {"value", "points", "n_points"} | {"error"},
    "mu_ext": {"value", "gm", "point", "points", "vg"} | {"error"},
    "vth_max_gm": {"value", "points"} | {"error"}}}}
```

스윕 직속 `points`는 고정 바이어스 행의 point 번호이고, 각 양 안의 `points`는 그 값에 쓴 point 번호다. 양을 못 구하면 `{"error": <사유 문구>}`이다.
단위: `vth`·`vth_max_gm` V, `ss` mV/dec, `mu_ext` cm^2/(V·s), `gm` S/cm.

## 확장 방침

2D·3D는 같은 형식을 쓴다. `coords`가 (N, dim)이고 영역마다 키가 따로 있으며 edge 연결이 들어 있으므로, 새 키를 더하되
기존 키의 뜻은 바꾸지 않는다. 뜻이 바뀌면 `schema_version`을 올린다.
