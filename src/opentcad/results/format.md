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
  ref/, ref-fine/       하위 실행. 같은 형식의 실행 디렉터리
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
| `role` | `"primary"`, `"reference-same-nodes"`, `"reference-fine"` |
| `dimension` | 1, 2, 3 |
| `status` | `"running"`(시작 때), `"ok"`, `"failed"`. running인 실행도 읽히며 `Run.meta["status"]`로 보인다 |
| `units` | `{length: cm, potential: V, concentration: cm^-3, edge_current_density: A/cm^2, terminal_current: A/cm^2}` |
| `current_method` | `"contact_current"`(DEVSIM) 또는 `"recombination_integral"`(참조 솔버) |
| `precision` | `{extended_solver, extended_model, extended_equation}`(없으면 null) |
| `solver_settings` | 수렴 허용치·반복 상한·최소 스텝 등 자유 dict(없으면 null) |
| `temperature` | K |
| `parameters` | `{재료: {이름: {value, unit, source}}}`. 실제로 쓴 값과 출처 |
| `structure` | 검증된 구조의 내부 단위 dump |
| `mesh` | `{file: "mesh.npz", regions: [{name, material, n_nodes, n_edges}], contacts: [{name, type, regions}]}`. `contacts` 순서가 iv.csv 전극 열 순서 |
| `fields` | `{node: [...], edge: [...]}`. 실제로 저장한 양만 |
| `sweeps` | `[{name, contact, from, to, step, n_requested, n_converged, status, failure, iv, fields_dir}]`. 스윕 `status`는 `running`→`ok`/`failed` |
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

## 읽기 계약

`load_run(path) -> Run(path, meta, mesh, sweeps)`. `Run.fields(sweep, point) -> Fields(meta, node, edge)`(`node`·`edge`는
`{영역: {양: 배열}}`, 지연 로드), `Run.solver_log() -> {열: 배열}`(문자열 열은 빈 칸 "", `attempt`·`point`·`iterations`는 int64이고
빈 칸 -1, `bias`·`step`·`abs_error`·`rel_error`는 float64이고 빈 칸 nan, `converged`는 bool이고 총계 행만 값이 있어 빈 칸 False), `Run.child(label) -> Run`. 형식이 어긋나면 `ResultsError(path, reason)`:

- `schema_version`이 1이 아님(또는 `kind`가 다름)
- `run.json`·`mesh.npz`·`<sweep>.iv.csv`·필드 npz처럼 `run.json`이 가리키는 파일이 없음
- 배열 길이 불일치: `mesh.npz` 배열 모양이 `n_nodes`·`n_edges`와 다름, iv.csv 줄의 칸 수가 머리줄과 다름,
  status가 running이 아닌 스윕의 `n_converged`가 iv.csv 행 수와 다름, 필드 배열 길이가 영역의 노드·edge 수와 다름

## 확장 방침

2D·3D는 같은 형식을 쓴다. `coords`가 (N, dim)이고 영역마다 키가 따로 있으며 edge 연결이 들어 있으므로, 새 키를 더하되
기존 키의 뜻은 바꾸지 않는다. 뜻이 바뀌면 `schema_version`을 올린다.
