# 스크립트 에이전트 예제

`scripted_agent.py`는 LLM이 없는 결정적 데모다. `sim tool`만 불러(도구 발견 → describe → evaluate_interference 여러 번)
"n_wl 3, cell 1, pattern 330에서 ΔV_th ≤ 5 mV인 최소 WL 간격"을 찾고, 같은 도구 응답이면 결론 바이트가 같다.

```
uv run python examples/agent/scripted_agent.py --out runs/agent
```

평가 하나가 DEVSIM 자식 둘(약 150–230 s)이라 예상 경로(240, 120, 60, 30 nm 사다리 + 좁히기 두 번)는 약 20분 걸린다.
결과는 `--out` 폴더에 남는다.

- `conclusion.json`: 결론(스키마 `conclusion.schema.json`). status, 답(최소 간격·ΔV_th·[lo, hi]·certified),
  ΔV_th 곡선, 평가 기록, 예산.
- `transcript.jsonl`: `sim tool` 호출마다 한 줄 `{"step", "tool", "input", "exit_code", "output"}`(output은 파싱한 stdout).
- `tools/`: 도구 캐시와 실행 폴더(`sim tool --out`). 다시 돌리면 캐시에서 같은 결과를 바로 받는다.

인자: `--target-mv`(기본 5), `--budget`(평가 예산, 기본 7), `--tool-out`(기본 `<out>/tools`),
`--sim`(sim 명령, 공백으로 나눔). `--schema`는 결론 JSON Schema를 출력하고, `--check-schema`는 커밋된 스키마 파일과
다르면 종료 1이다.

같은 도구를 Python API(`opentcad.tools`)로 직접 부를 때는 `if __name__ == "__main__":` 안에서 불러야 한다.
평가 도구는 배치를 spawn 자식 프로세스로 돌리기 때문이다(`run_batch`).
