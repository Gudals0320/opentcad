# 6a 충실도 고정본(devsim_3dmos 원본 스크립트 흐름, D-8)

`tests/stage6a`의 O 드라이버(`s6a_drivers`)가 원본 스크립트 흐름과 같은지 확인하는 기준이다. devsim_3dmos `ieee/sweeps.py`
(`--model bulk --no-hfs`, 메쉬 `cubit01_interface.gmsh`, D-1·D-2)의 흐름을 원본 `mos_create.create`(pandas 도핑)·`mos90`
함수 그대로 부르고 solve만 감싸 짧은 바이어스 경로(vd 0.1 V, vg −0.1 → 0.1 V)까지 돌린 결과다. 시험은 pandas 없이 이 폴더의
`baseline.json`·`doping.npz`만 읽는다(`test_stage6a.py`의 `fidelity` 시험).

## 만든 방법

- 원본: devsim_3dmos `405b05806c7f8843e21589eccb59024334367cab`(`tests/_devsim_src.dmos_src()`), Apache-2.0.
- 명령(저장소 뿌리에서, `<repo>`는 저장소 경로, `<dmos_src()>`는 위 원본 체크아웃):

  ```
  DEVSIM_MATH_LIBS=<repo>/.venv/Library/bin/mkl_rt.3.dll PATH=<repo>/.venv/Library/bin:$PATH uv run --frozen --with pandas python tests/data/stage6a_baseline/make_baseline.py --src <dmos_src()> --out tests/data/stage6a_baseline
  ```

  `uv run --with pandas`의 격리 환경에서는 DEVSIM이 mkl을 찾지 못해 `DEVSIM_MATH_LIBS`와 PATH를 준다(Windows). pandas는
  이 명령에만 쓰고 프로젝트 의존성에 넣지 않는다.
- 감싼 solve: relative_error 1e-12(원본 1e-12·1e-8·1e-4), absolute_error·반복 상한·걸음은 원본 그대로, extended,
  `configure_threads(ds, 6, dimension=3)`(MKL CBWR AUTO,STRICT + 스레드 6). 수렴 실패는 원본처럼 예외로 걸음을 반분한다.
  기록용으로 `source_ox_bias`·`drain_ox_bias` = 0을 둔다(어느 식도 읽지 않는다).
- 환경: Windows 11, DEVSIM 2.12.0, pandas 3.1.2(uv `--with`), 2026-12-01.
- 결과: 종료 코드 0, 시도 19개 모두 수렴, 벽시계 938 s, 자식 python 최대 PeakPagedMemorySize64 6.52 GiB.

## 파일 꼴

- `baseline.json`: `source`(저장소·커밋·메쉬), `path`("short"), `precision`, `relative_error`, `parallel`, `groups`,
  `attempts`(시도마다 label·단계·접촉별 논리 바이어스·수렴·반복 수), `points`(수렴한 label마다 단계·바이어스·
  `currents` {source·drain·body: [전자 전류, 정공 전류]} A). label 규칙과 단계 이름은 `s6a_drivers`(`PHASE_*`,
  `phase_gate`)와 Recorder(`tests/stage2/s2_harness.py`) 규칙 "<단계>/<접촉>=<바이어스>"를 쓴다.
- `doping.npz`: bulk 노드 순서의 `Donors`·`Acceptors`(cm⁻³, `np.savez_compressed`).

## 시험이 쓰는 방법

- 도핑: 노드마다 |N − O| ≤ 1e-15 · |O|(0은 정확히 0). pandas와 `numpy.loadtxt`의 실수 읽기가 마지막 자리에서 다를 수 있어
  비트 같음 대신 이 허용을 쓴다.
- 전류: 시도 label 목록과 label마다 바이어스가 같고, 모든 시도가 수렴하며, `tests/stage2/s2_compare.py`의 S2-1 방법
  (문턱 1e6 × I_floor, 점별 상대차 ≤ 1e-6, 덮개 ≥ 0.8)으로 통과한다.

## 원본 파일 sha256(고정본을 만들 때)

| 파일(ieee/) | sha256 |
|---|---|
| `cubit01_interface.gmsh` | `ec7a3baf1386895498d2b565c48208689dc91bd84c4ad27c00dcc7e4192c3cdf` |
| `doping/source.doping` | `158c4f0f25e301e91178a4cb2a691f9a382e3cb46b318507aebf18621d62aac7` |
| `doping/drain.doping` | `e88b44a7196ce00e5fa03592b33c539f4a289bd7dc60f1bbbc2fef80a3030701` |
| `doping/ssr.doping` | `04aa7d9c64adc06c592e02981bc3839cd5b1ebfb8117bbf94710c57156417925` |
| `mos_create.py` | `d1c084f1a2b4a61e28a80cc063f07d13efc07e1e1b65b82eeaaca15bc7126985` |
| `mos90.py` | `9a10d992b2ab38d3edd13823b1dffdab45c30c5970f1ff2e7521be486dfca7c6` |
| `sweeps.py` | `29d39b86dc19f9ee2373cb02c112ab2aa44b6acac0ae979a3d6e854a557d94ed` |
