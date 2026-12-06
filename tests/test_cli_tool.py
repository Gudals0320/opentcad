"""``sim tool`` 명령(노트 src/opentcad/tools/tools.md): ``--list``, 입력 거부, cache hit, 종료 코드, stdout 한 줄.

DEVSIM 없는 시험이다. ``cli.main``을 직접 불러 capsys로 stdout·stderr를 본다. 하위 프로세스 시험은 하나뿐이다.
"""

from __future__ import annotations

import io
import json
import subprocess
import sys
from pathlib import Path

import pytest

from opentcad import cli, tools
from opentcad.tools import cache
from opentcad.tools.evaluate import children_for, envelope, dumps
from opentcad.tools.models import DescribeOutput

SCHEMA = Path(tools.__file__).parent / "schema.json"
GOOD = {"spacing_nm": 25, "n_wl": 3, "cell": 1, "pattern": "330"}
GOOD_JSON = json.dumps(GOOD)


def run(capsys, *argv: str) -> tuple[int, str, str]:
    code = cli.main(list(argv))
    cap = capsys.readouterr()
    return code, cap.out, cap.err


def one_json_line(out: str) -> dict:
    assert out.endswith("\n") and out.count("\n") == 1
    return json.loads(out)


@pytest.fixture(scope="module")
def key_dir():
    """도구 캐시 키 폴더(식 TL-2)를 입력에서 다시 계산한다. 키는 입력만의 함수라 구조 생성은 모듈에서 한 번만 한다."""
    memo: dict[str, str] = {}

    def locate(out: Path, payload: dict) -> Path:
        text = json.dumps(payload, sort_keys=True)
        if text not in memo:
            model, errors = tools.validate_input("evaluate_interference", payload)
            assert not errors
            data = cache.normalized(model)
            memo[text] = cache.cache_key("evaluate_interference", data,
                                         [c.source_text for _, c, _ in children_for("evaluate_interference", data)])[:16]
        return out / "_tools" / "evaluate_interference" / memo[text]

    return locate


def test_list_is_schema_file_bytes(capsys):
    code = cli.main(["tool", "--list"])
    assert code == 0
    assert capsys.readouterr().out.encode("utf-8") == SCHEMA.read_bytes().replace(b"\r\n", b"\n")


def test_unknown_tool_is_usage_error(capsys):
    with pytest.raises(SystemExit) as exc:
        cli.main(["tool", "nope", "--json", "{}"])
    assert exc.value.code == 2
    assert capsys.readouterr().out == ""


def test_missing_json_is_usage_error(capsys):
    with pytest.raises(SystemExit) as exc:
        cli.main(["tool", "evaluate_interference"])
    assert exc.value.code == 2
    assert capsys.readouterr().out == ""


def test_list_with_name_is_usage_error(capsys):
    with pytest.raises(SystemExit) as exc:
        cli.main(["tool", "--list", "describe"])
    assert exc.value.code == 2


def test_out_of_range_input_is_one_json_line(capsys, tmp_path):
    code, out, _ = run(capsys, "tool", "evaluate_interference", "--json", json.dumps({**GOOD, "spacing_nm": 300}), "--out", str(tmp_path))
    assert code == 1
    env = one_json_line(out)
    assert env["status"] == "invalid_input" and env["exit_code"] == 1
    assert [(e["field"], e["code"]) for e in env["errors"]] == [("spacing_nm", "out_of_range")]
    assert not (tmp_path / "_tools").exists()


def test_missing_fields_are_all_reported(capsys, tmp_path):
    code, out, _ = run(capsys, "tool", "evaluate_interference", "--json", '{"spacing_nm": 300}', "--out", str(tmp_path))
    assert code == 1
    codes = {(e["field"], e["code"]) for e in one_json_line(out)["errors"]}
    assert ("spacing_nm", "out_of_range") in codes and ("n_wl", "missing") in codes


@pytest.mark.parametrize("text", ["{", "[1, 2]", "3"])
def test_bad_json(capsys, text):
    code, out, _ = run(capsys, "tool", "evaluate_interference", "--json", text)
    assert code == 1
    env = one_json_line(out)
    assert env["status"] == "invalid_input" and env["input"] is None
    assert [(e["field"], e["code"]) for e in env["errors"]] == [(None, "bad_json")]


def test_json_from_stdin(capsys, monkeypatch, tmp_path):
    monkeypatch.setattr(sys, "stdin", io.TextIOWrapper(io.BytesIO(json.dumps({**GOOD, "spacing_nm": 300}).encode())))
    code, out, _ = run(capsys, "tool", "evaluate_interference", "--json", "-", "--out", str(tmp_path))
    assert code == 1
    assert one_json_line(out)["errors"][0]["code"] == "out_of_range"


def test_json_stdin_not_utf8(capsys, monkeypatch):
    monkeypatch.setattr(sys, "stdin", io.TextIOWrapper(io.BytesIO(b'{"spacing_nm": "\xff"}')))
    code, out, err = run(capsys, "tool", "evaluate_interference", "--json", "-")
    assert code == 1
    env = one_json_line(out)
    assert [(e["field"], e["code"]) for e in env["errors"]] == [(None, "bad_json")]
    assert "Traceback" not in out


def test_json_deeply_nested(capsys):
    code, out, _ = run(capsys, "tool", "evaluate_interference", "--json", "[" * 100000)
    assert code == 1
    env = one_json_line(out)
    assert env["status"] == "invalid_input" and [e["code"] for e in env["errors"]] == ["bad_json"]
    assert "Traceback" not in out


def test_describe(capsys):
    code, out, _ = run(capsys, "tool", "describe", "--json", "{}")
    assert code == 0
    DescribeOutput.model_validate(one_json_line(out))


@pytest.mark.parametrize("exit_code", [0, 3, 4])
def test_cache_hit_bytes_and_exit_code(capsys, monkeypatch, tmp_path, key_dir, exit_code):
    """저장된 result.json 바이트를 그대로 stdout에 쓰고 저장된 exit_code로 끝난다(시뮬 없음)."""
    data = cache.normalized(tools.validate_input("evaluate_interference", GOOD)[0])
    status = "failed" if exit_code == 3 else "ok"
    stored = dumps(envelope("evaluate_interference", status, data, exit_code=exit_code,
                            result={"cell": "wl1", "pattern": "330", "reference_pattern": "030", "vth": None, "vth_ref": None,
                                    "dvth": None, "i_crit": None}))
    folder = key_dir(tmp_path, GOOD)
    folder.mkdir(parents=True)
    cache.write_result(folder, stored)

    def no_batch(*args, **kwargs):
        raise AssertionError("cache hit인데 run_batch를 불렀다")

    monkeypatch.setattr("opentcad.tools.evaluate.run_batch", no_batch)
    code, out, err = run(capsys, "tool", "evaluate_interference", "--json", GOOD_JSON, "--out", str(tmp_path))
    assert code == exit_code
    assert out.encode("utf-8") == stored
    assert f"cache hit {folder.name}" in err


def test_internal_error_is_json_line(capsys, monkeypatch):
    def boom(*args, **kwargs):
        raise RuntimeError("boom")

    monkeypatch.setattr(tools, "call", boom)
    code, out, err = run(capsys, "tool", "describe", "--json", "{}")
    assert code == 5
    env = one_json_line(out)
    assert env["status"] == "error" and env["errors"][0]["code"] == "internal"
    assert "RuntimeError" in err


def test_subprocess_stdout_bytes_and_no_devsim(tmp_path):
    """--list·describe·입력 거부는 devsim을 불러오지 않고, stdout 바이트에 CRLF가 없고 각 출력이 ``\\n``으로 끝난다."""
    code = (
        "import sys, json\n"
        "from opentcad import cli\n"
        "bad = json.dumps({'spacing_nm': 300, 'n_wl': 3, 'cell': 1, 'pattern': '330'})\n"
        "codes = [cli.main(['tool', '--list']), cli.main(['tool', 'describe', '--json', '{}']),\n"
        "         cli.main(['tool', 'evaluate_interference', '--json', bad])]\n"
        "print(codes, 'devsim' not in sys.modules, file=sys.stderr)\n"
    )
    result = subprocess.run([sys.executable, "-c", code], cwd=tmp_path, capture_output=True, check=False, stdin=subprocess.DEVNULL)
    assert result.returncode == 0, result.stderr
    assert result.stderr.decode("utf-8").splitlines()[-1] == "[0, 0, 1] True"
    schema = SCHEMA.read_bytes().replace(b"\r\n", b"\n")
    assert result.stdout.startswith(schema)
    assert b"\r\n" not in result.stdout
    tail = result.stdout[len(schema):]
    assert tail.endswith(b"\n")
    rest = tail.splitlines(keepends=True)
    assert len(rest) == 2 and all(line.endswith(b"\n") for line in rest)
    assert [json.loads(line)["tool"] for line in rest] == ["describe", "evaluate_interference"]
