# 4b 끔 기준 고정본(S4-4 이전 결과)

모델 비교(4단계 b)에서 기준 넷(poisson, continuity, srh, mobility.constant)만 쓰는 끔 구조의 축소 결과다. S4-4는 4b 코드의 끔 자식을 이 파일과 비교해 확장 모델 추가가 기존 결과를 바꾸지 않았음을 확인한다(head 결정 Q-ref). `tests/data/stage1_baseline/`과 무관하다.

## 만든 방법

- 코드 커밋(base-sha): `f536236d6dcd91efb28eeb06b64102a94fc92281` (4b 이전 코드, 확장 모델 키를 읽지 않는 상태)
- 명령(그 커밋의 워크트리에서, 구조 파일은 4b 워크트리의 `examples/models/`를 그대로 읽는다):

  ```
  MKL_NUM_THREADS=1 uv run sim batch <4b 워크트리>/examples/models/off.yaml --out <임시>/ref-run --jobs 4 --threads 1
  ```

- 환경: Windows 11, DEVSIM 2.12.0, extended 정밀도, MKL_NUM_THREADS 1, threads 1, jobs 4.
- 결과: 종료 코드 0, batch.json status ok, 자식 7개 모두 수렴(벽시계 약 2085 s).
- 원본 경로 `<임시>/ref-run/models-off/<레이블>/`에서 아래 파일을 옮겼다. 레이블은 `<구조 name>.<solve name>`이다.

## 파일 꼴

레이블 폴더마다(레이블: diode-n20-off.forward, diode-off.forward, diode-off.reverse, mos-L0p50-vsoff.lin, mos-L0p50-vsoff.sat, mos-L0p50-off.sat, mos-L2p00-off.idvg):

- `<sweep>.iv.csv`: 원본 바이트 그대로.
- `fields.npz`: 점 0과 마지막 점(요청 격자 번호)의 모든 영역 `Potential`(Si·SiO2)과 반도체 영역 `Electrons`·`Holes`. 키 `<점 번호>/region/<r>/<양>`, `np.savez_compressed`.
- `mesh.npz`: 모든 영역의 `region/<r>/coords`(cm).

## S4-4가 쓰는 방법

`tests/stage2/s2_compare.py`의 S2-1…S2-3 규칙을 같은 허용 1e-6으로 쓴다: S2-1 단자 전류 상대차, S2-2 모든 영역 전위의 절대차(V), S2-3 반도체 영역 n·p 상대차. 메쉬 좌표가 다르면 필드 비교를 하지 않고 실패로 본다.

## 구조 파일 sha256

| 파일 | sha256 |
|---|---|
| `examples/models/diode-n20-off.yaml` | `85e5753cf7ad0c9c5e071a4230fef0759309fc1f8011b6805f27b57e7275bc8e` |
| `examples/models/diode-off.yaml` | `29e62a5fe06a8f24c190e1fb8242633ad2f389586263beafd1ff0247dc1c2af8` |
| `examples/models/mos-L0p50-off.yaml` | `b0f6cc7432d31c8d2c53c036066761cb5dae9c7e40522af1d02ccf0869869ffc` |
| `examples/models/mos-L0p50-vsoff.yaml` | `c9bdd4749e15b7921c585e231e751fa9e5d642beb0d10d9476f81ba8e6d7b328` |
| `examples/models/mos-L2p00-off.yaml` | `672f05089c4f967b0f54c18516603459bac891b18f9e38ddc505dabb37937823` |
| `examples/models/off.yaml` | `ff838362f0667af8d46cc196f82c5da3fd902367f46113500848053bb4060f40` |

위 sha256은 고정본을 만들 때의 파일 값이다. 그 뒤 `mos-L0p50-vsoff.yaml`·`mos-L0p50-off.yaml`의 solve 항목마다 `extract_vth_ss: false`를 더했다(f536236은 이 키를 읽지 못해 키 없이 돌렸다). 키는 `<sweep>.iv.csv`와 점 0·마지막 점 필드를 바꾸지 않아 고정본은 그대로다(0.1 V 격자 자식의 V_th·SS 생략, head 결정 Q-cost).
`mos-L0p50-vsoff` 고정본은 `relative_error: 1e-10`으로 만들었다. fulljac 켬·끔 비교 쌍은 할 일 25의 실측에 따라 `1e-12`를 쓰되, 고정본은 그대로 두고 S4-4 허용 `1e-6`으로 비교한다.
