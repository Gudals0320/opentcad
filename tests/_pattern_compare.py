"""셀 패턴 배치 재계산·자식 대조 도우미(계획 mc-m3 할 일 7, SM3-3 시험이 쓴다). devsim을 부르지 않는다.

`recompute_subset`은 판정 배치에서 부분 목록 자식 폴더를 골라 배치 폴더를 다시 만들고 추출·카드를 다시 계산한다(추출·카드 함수는
batch.json과 자식 폴더만 읽는다). `compare_children`은 두 배치의 자식 폴더를 파일마다 견준다: run.json은 바이트 대상이 아니라
`provenance.created`·`provenance.wall_time_s`·`parallel`을 뺀 내용으로(format.md "바이트 불변과 parallel"), 나머지는 바이트로.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

from opentcad.results import load_batch_meta, write_batch_meta
from opentcad.results.batch_pattern import write_pattern_extraction
from opentcad.verify.cards_pattern import run_cards_pattern, write_verify_pattern


def recompute_subset(judge_dir: Path, seq_dir: Path, out_dir: Path) -> Path:
    """judge_dir의 자식 가운데 seq_dir batch.json 자식(그 순서)을 out_dir로 복사하고 batch-extract.json·verify.json을 다시 쓴다.

    batch.json은 판정 batch.json에서 children을 부분 목록 순서로 고르고 name·pattern을 부분 목록 값으로 바꾼 것이다.
    """
    judge, seq = load_batch_meta(judge_dir), load_batch_meta(seq_dir)
    by_label = {child["label"]: child for child in judge["children"]}
    children = [by_label[child["label"]] for child in seq["children"]]
    out_dir.mkdir(parents=True)
    for child in children:
        shutil.copytree(judge_dir / child["path"], out_dir / child["path"])
    write_batch_meta(out_dir, {**judge, "name": seq["name"], "pattern": seq["pattern"], "children": children})
    write_pattern_extraction(out_dir)
    write_verify_pattern(out_dir, run_cards_pattern(out_dir))
    return out_dir


def _run_content(path: Path) -> dict:
    doc = json.loads(path.read_text(encoding="utf-8"))
    doc.pop("parallel", None)
    for key in ("created", "wall_time_s"):
        doc.get("provenance", {}).pop(key, None)
    return doc


def _files(child_dir: Path) -> set[str]:
    return {p.relative_to(child_dir).as_posix() for p in child_dir.rglob("*") if p.is_file()}


def compare_children(a: Path, b: Path) -> list[str]:
    """두 배치의 자식(레이블 기준)을 견줘 다른 것을 `<레이블>` 또는 `<레이블>/<상대 경로>`로 돌려준다(같으면 빈 목록)."""
    side_a, side_b = ({c["label"]: c["path"] for c in load_batch_meta(d)["children"]} for d in (a, b))
    differ = sorted(f"{label}: 한쪽에만 있다" for label in side_a.keys() ^ side_b.keys())
    for label in sorted(side_a.keys() & side_b.keys()):
        dir_a, dir_b = a / side_a[label], b / side_b[label]
        files_a, files_b = _files(dir_a), _files(dir_b)
        differ += [f"{label}/{name}: 한쪽에만 있다" for name in sorted(files_a ^ files_b)]
        for name in sorted(files_a & files_b):
            fa, fb = dir_a / name, dir_b / name
            same = (_run_content(fa) == _run_content(fb) if fa.name == "run.json"
                    else fa.read_bytes() == fb.read_bytes())
            if not same:
                differ.append(f"{label}/{name}")
    return differ
