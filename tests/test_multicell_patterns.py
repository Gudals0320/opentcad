"""패턴 API(opentcad.multicell.patterns, 노트 string.md 식 S9–S10). DEVSIM 없음.

기대값은 노트의 식과 입력에서 다시 계산한다.
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from opentcad.multicell import patterns as pt
from opentcad.multicell import string as s

STATES = (0.0, -3.33e18, -6.67e18, -1e19)  # cm^-3, 상태 번호 0–3


@pytest.mark.parametrize(("n_wl", "n_states"), [(3, 4), (6, 2)])
def test_codes(n_wl: int, n_states: int) -> None:
    """모든 코드 n_states^n_wl개, 서로 다르고 사전순, 숫자는 상태 번호 안."""
    out = pt.codes(n_wl, n_states)
    assert len(out) == len(set(out)) == n_states**n_wl == 64
    assert out == sorted(out) and out[0] == "0" * n_wl
    assert all(len(c) == n_wl and all(int(d) < n_states for d in c) for c in out)


def test_reference_code() -> None:
    """식 S10a p_k: 셀 k만 남기고 나머지 0."""
    assert [pt.reference_code("123", k) for k in range(3)] == ["100", "020", "003"]
    assert pt.reference_code("000", 1) == "000"


@pytest.mark.parametrize(("order", "read"), [(None, (0, 1, 2)), ((2, 0, 1), (2, 0, 1))])
def test_pattern_rule(order: tuple[int, ...] | None, read: tuple[int, ...]) -> None:
    """이름·charges·read·selected, 읽기 YAML이 구조 검사를 통과하고 start가 식 S9와 같다."""
    rule = pt.pattern_rule(s.MACARONI, "123", STATES, order=order)
    assert rule.name == "string3-s30-read-123"
    assert rule.charges == (STATES[1], STATES[2], STATES[3])
    assert rule.read == read and rule.selected == read[0]
    structure = s.string_structure(s.MACARONI, rule)
    (step,) = structure.solve
    assert structure.device.gate == f"wl{read[0]}"
    assert step.read.cells == [f"wl{k}" for k in read]
    assert step.read.start == [round(s.vth_estimate(s.MACARONI, rule, k) - 0.3, 2) for k in read]
    assert set(step.bias) == {"wl0", "wl1", "wl2", "drain"}
    assert yaml.safe_load(s.string_yaml(s.MACARONI, rule)) == s.string_raw(s.MACARONI, rule)


def test_write_pattern_batch(tmp_path: Path) -> None:
    """WL6 × 상태 2의 64패턴: 자식 수와 목록 키."""
    path = pt.write_pattern_batch(tmp_path, s.MACARONI, pt.codes(6, 2), (0.0, -1e19), name="wl6", judge=True)
    batch = yaml.safe_load(path.read_text(encoding="utf-8"))
    assert len(batch["children"]) == len(list(tmp_path.glob("string6-*.yaml"))) == 64
    assert batch["pattern"] == {"states": [0.0, -1e19], "judge": True}


def test_write_read_check_batch(tmp_path: Path) -> None:
    """스윕·읽기 자식 섞인 목록: read_check 키는 준 레이블 그대로, 빈 order는 쓰지 않는다."""
    sweep = s.StringRule(3, (0.0, -1e19, 0.0), 1)
    read = s.StringRule(3, (0.0, -1e19, 0.0), 1, read=(1,))
    path = pt.write_read_check_batch(tmp_path, [(s.MACARONI, sweep), (s.MACARONI, read)], name="check",
                                     sweep=[("string3-s30-read-epe.read", "string3-s30-c1-epe.idvg")], order=[])
    batch = yaml.safe_load(path.read_text(encoding="utf-8"))
    assert batch["children"] == ["string3-s30-c1-epe.yaml", "string3-s30-read-epe.yaml"]
    assert batch["read_check"] == {"sweep": [{"read": "string3-s30-read-epe.read", "sweep": "string3-s30-c1-epe.idvg"}]}


@pytest.mark.parametrize(
    ("code", "states", "message"),
    [("124", STATES, "상태 번호"), ("12a", STATES, "상태 번호"), ("01", (0.0,), "둘 이상"), ("01", (0.0, 0.0), "둘 이상")],
)
def test_pattern_rule_rejects(code: str, states: tuple[float, ...], message: str) -> None:
    with pytest.raises(ValueError, match=message):
        pt.pattern_rule(s.MACARONI, code, states)


def test_write_pattern_batch_rejects_mixed_widths(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="WL 수"):
        pt.write_pattern_batch(tmp_path, s.MACARONI, ["01", "011"], (0.0, -1e19), name="bad")


AT = (0.59, 0.69)  # V_read 목록(식 S11), 입력 숫자


def test_pattern_rule_at() -> None:
    """at이 있으면 이름이 vread, solve read.at이 목록 그대로이고 구조 검사를 통과한다."""
    rule = pt.pattern_rule(s.MACARONI, "123", STATES, at=AT)
    assert rule.name == "string3-s30-vread-123" and rule.at == AT
    (step,) = s.string_structure(s.MACARONI, rule).solve
    assert step.read.at == list(AT)
    assert yaml.safe_load(s.string_yaml(s.MACARONI, rule))["solve"][0]["read"]["at"] == ["0.59 V", "0.69 V"]


def test_at_free_text_unchanged() -> None:
    """at이 없으면 구조 값이 at 자식에서 이름과 read.at만 뺀 것과 같고 머리에 V_read가 없다."""
    plain = pt.pattern_rule(s.MACARONI, "012", STATES)
    with_at = pt.pattern_rule(s.MACARONI, "012", STATES, at=AT)
    assert plain.at is None and plain.name == "string3-s30-read-012"
    raw_a, raw_b = s.string_raw(s.MACARONI, plain), s.string_raw(s.MACARONI, with_at)
    assert "at" not in raw_a["solve"][0]["read"]
    del raw_b["solve"][0]["read"]["at"]
    raw_b["name"] = raw_a["name"]
    assert raw_a == raw_b
    assert "V_read" not in s.string_yaml(s.MACARONI, plain)


def test_write_pattern_batch_at(tmp_path: Path) -> None:
    """모든 자식에 같은 at, 자식 파일 이름은 vread."""
    path = pt.write_pattern_batch(tmp_path, s.MACARONI, pt.codes(2, 2), (0.0, -1e19), name="qa", at=AT)
    batch = yaml.safe_load(path.read_text(encoding="utf-8"))
    assert batch["children"] == [f"string2-s30-vread-{c}.yaml" for c in pt.codes(2, 2)]
    for child in batch["children"]:
        raw = yaml.safe_load((tmp_path / child).read_text(encoding="utf-8"))
        assert raw["solve"][0]["read"]["at"] == ["0.59 V", "0.69 V"]


def test_pattern_rule_at_descending() -> None:
    with pytest.raises(ValueError, match="오름차순"):
        s.string_structure(s.MACARONI, pt.pattern_rule(s.MACARONI, "12", STATES, at=(0.69, 0.59)))
