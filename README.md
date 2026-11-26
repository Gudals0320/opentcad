# opentcad

DEVSIM 엔진 위에 읽고 고칠 수 있는 물리 레이어, 구조·메쉬 워크플로, 리포트, 내장 검증을 얹은 반도체 소자 시뮬레이터입니다. 1D 다이오드에서 2D MOSFET, 3D 나노시트까지 같은 구조 형식과 같은 명령으로 돌리고, 모든 결과에 검증 카드를 붙이는 것이 목표입니다.

> 개발 초기 단계입니다. 진행 상황은 [docs/PLAN.md](docs/PLAN.md)에 있습니다.

## 설치

[uv](https://docs.astral.sh/uv/)가 필요합니다.

```
uv sync
uv run pytest
```

## 실행(목표 모습)

```
uv run sim run examples/diode1d.yaml
```

## 문서

- [docs/BRIEF.md](docs/BRIEF.md): 목표, 범위, 단계별 완료 기준, 정한 것
- [docs/ARCH.md](docs/ARCH.md): 코드 구조
- [docs/PLAN.md](docs/PLAN.md): 지금 하는 일, 다음 할 일, 열린 결정

## 라이선스

Apache-2.0. DEVSIM(Apache-2.0)에서 가져온 코드의 출처는 [NOTICE](NOTICE)와 해당 파일 머리에 적습니다.
