"""배치 스케줄(계획 B-20, 할 일 26): LPT 시작 순서, 스레드 배분 함수, 풀의 동적 재분배, 자식의 공유 값 읽기.

배분 함수·LPT 순서·풀 재분배는 DEVSIM 없이 시험한다(풀은 가짜 spawn 컨텍스트, 끝나는 순서는 ``wait``를 바꿔 정한다).
자식 쪽 읽기(``run_structure(thread_value=...)``)는 작은 1D 다이오드를 같은 프로세스에서 풀어 본다.
E-4 바이트 불변은 tiny 배치를 고정 threads 1과 동적 배분으로 각각 돌려 본다.
"""

from __future__ import annotations

import dataclasses
import json
from pathlib import Path

import pytest
import yaml

from opentcad import batch, engine
from opentcad.batch import run_batch
from opentcad.engine import load_devsim
from opentcad.results import load_batch_meta
from opentcad.run import run_structure
from opentcad.structure import load_batch, validate_structure

TESTS = Path(__file__).resolve().parent
TINY_BATCH = TESTS / "data" / "stage4" / "tiny-batch.yaml"
DIODE = TESTS.parent / "examples" / "diode1d.yaml"
GIB = 2**30

# B = 12에서 균등 비용 n개가 돌 때의 배분(B-20 (b)): t = min(6, 12 // n), 남는 12 - n t를 앞 자식부터 +1(6 한도).
BUDGET_12 = {
    1: [6], 2: [6] * 2, 3: [4] * 3, 4: [3] * 4, 5: [3, 3, 2, 2, 2], 6: [2] * 6, 7: [2] * 5 + [1] * 2,
    8: [2] * 4 + [1] * 4, 9: [2] * 3 + [1] * 6, 10: [2] * 2 + [1] * 8, 11: [2] + [1] * 10, 12: [1] * 12,
    13: [1] * 13, 14: [1] * 14,
}


# 가용 메모리(물리 가용과 커밋 여유의 작은 값) ---------------------------------------------------


@pytest.mark.parametrize(
    ("status", "expected_gib"),
    [((10 * GIB, int(0.03 * GIB)), 0.03), ((2 * GIB, 9 * GIB), 2), ((3 * GIB, None), 3)],
)
def test_available_memory_is_smaller_of_physical_and_commit_headroom(monkeypatch, status, expected_gib):
    monkeypatch.setattr(batch, "_memory_status", lambda: status)
    assert batch.available_memory_gib() == pytest.approx(expected_gib)


def test_memory_jobs_stays_at_one_when_commit_headroom_is_nearly_gone(monkeypatch):
    monkeypatch.setattr(batch, "_memory_status", lambda: (10 * GIB, int(0.03 * GIB)))
    children = tiny_children(2)
    tasks = [
        batch._Task(c.label, "", c.structure, Path(c.label), "base", "primary", Path(f"{c.label}.error.txt"), nodes=1000)
        for c in children
    ]
    assert batch.memory_jobs(tasks, False)["jobs_mem"] == 1


# 배분 함수 -----------------------------------------------------------------------------------


@pytest.mark.parametrize("n", sorted(BUDGET_12))
def test_thread_distribution_table_for_budget_12(n):
    shares = batch.thread_distribution([1] * n, 12)
    assert shares == BUDGET_12[n]
    assert all(1 <= share <= 6 for share in shares)
    if n <= 12:
        assert sum(shares) <= 12  # n > B(명시 --jobs)만 합이 예산을 넘는다


@pytest.mark.parametrize(
    ("costs", "budget", "expected"),
    [
        ([10, 50, 30], 8, [2, 3, 3]),  # 남는 2는 비용이 큰 자식부터
        ([5, 5, 5], 8, [3, 3, 2]),  # 비용이 같으면 앞선(먼저 띄운) 자식부터
        ([7], 4, [4]),  # 하나 남으면 min(6, B)
        ([7], 5, [5]),
        ([7], 1, [1]),
        ([1, 9, 4], 4, [1, 2, 1]),
        ([1, 1], 1, [1, 1]),  # n > B이면 모두 1
    ],
)
def test_thread_distribution_gives_remainder_to_largest_and_caps_at_one_when_oversubscribed(costs, budget, expected):
    assert batch.thread_distribution(costs, budget) == expected


# LPT 시작 순서 -------------------------------------------------------------------------------


def tiny_children(count: int) -> list:
    """tiny 목록의 자식 하나를 구조 객체가 서로 다른 ``count``개로 복제한다(노드 수를 구조 객체로 구별하기 위해)."""
    base = load_batch(TINY_BATCH).children[0]
    return [
        dataclasses.replace(base, label=f"c{i}.idvg", structure=base.structure.model_copy(deep=True))
        for i in range(count)
    ]


def fake_nodes(monkeypatch, children, nodes):
    by_structure = {id(child.structure): n for child, n in zip(children, nodes, strict=True)}
    monkeypatch.setattr(batch, "_semiconductor_nodes", lambda structure, mesh: by_structure[id(structure)])
    monkeypatch.setattr(batch, "available_memory_gib", lambda: 64.0)


def capture_pool(monkeypatch):
    seen = []

    def fake_pool(tasks, jobs, threads):
        seen.append(([(task.label, task.role) for task in tasks], jobs, threads))
        for task in tasks:
            task.exitcode = 1  # 이 시험은 자식 계산 결과를 만들지 않는다

    monkeypatch.setattr(batch, "_run_pool", fake_pool)
    return seen


@pytest.mark.parametrize(
    ("mesh_check", "nodes", "expected"),
    [
        # 큰 것부터. 같은 비용은 지금 순서(mesh-half 먼저, 그다음 목록 순서)를 지킨다
        (False, [10, 30, 30, 20], ["c1", "c2", "c3", "c0"]),
        (True, [10, 30, 30, 20], ["c1.half", "c2.half", "c1", "c2", "c3.half", "c3", "c0.half", "c0"]),
    ],
)
def test_children_start_largest_first_and_batch_json_keeps_list_order(tmp_path, monkeypatch, mesh_check, nodes, expected):
    children = tiny_children(4)
    fake_nodes(monkeypatch, children, nodes)
    seen = capture_pool(monkeypatch)
    result = run_batch(children, tmp_path, name="lpt", jobs=2, threads=1, mesh_check=mesh_check)
    [(order, _, _)] = seen
    assert [f"c{label[1]}" + (".half" if role == "mesh-half" else "") for label, role in order] == expected
    assert [c["label"] for c in load_batch_meta(result.dir)["children"]] == [child.label for child in children]
    estimates = load_batch_meta(result.dir)["parallel"]["memory_jobs"]["task_estimates_gib"]
    assert len(estimates) == len(order)  # 메모리 어림은 지금처럼 작업 목록 순서(LPT 정렬 전)다
    listed = (nodes if mesh_check else []) + nodes  # 네 자식의 L이 같아 모두 mesh-half 대상이고 반분 작업이 먼저다
    models = children[0].structure.physics.models
    assert estimates == pytest.approx([batch.task_memory_gib(n, 2, models) for n in listed])


@pytest.mark.parametrize(
    ("jobs", "threads", "policy", "start", "pool_threads"),
    [(4, None, "dynamic", 3, None), (2, None, "dynamic", 6, None), (4, 2, "fixed", 2, 2)],
)
def test_batch_json_parallel_records_policy_and_first_wave_threads(
    tmp_path, monkeypatch, jobs, threads, policy, start, pool_threads
):
    children = tiny_children(4)
    fake_nodes(monkeypatch, children, [10, 20, 30, 40])
    monkeypatch.setattr(batch, "core_budget", lambda: 12)
    monkeypatch.setattr(engine, "core_budget", lambda: 12)  # default_threads는 engine의 예산을 읽는다
    seen = capture_pool(monkeypatch)
    result = run_batch(children, tmp_path, name="policy", jobs=jobs, threads=threads)
    parallel = load_batch_meta(result.dir)["parallel"]
    assert (parallel["jobs"], parallel["threads"], parallel["threads_policy"]) == (jobs, start, policy)
    assert [(call[1], call[2]) for call in seen] == [(jobs, pool_threads)]


def test_batch_json_threads_is_default_threads_not_largest_first_wave_share(tmp_path, monkeypatch):
    # B=12, jobs=5, 같은 비용: default_threads(5) = 2다. 나머지 2개의 +1 몫(3)은 자식의 배분값에만 쓰이고 batch.json에는 안 쓴다(B-20 (d))
    children = tiny_children(5)
    fake_nodes(monkeypatch, children, [10] * 5)
    monkeypatch.setattr(batch, "core_budget", lambda: 12)
    monkeypatch.setattr(engine, "core_budget", lambda: 12)
    capture_pool(monkeypatch)
    result = run_batch(children, tmp_path, name="threads-default", jobs=5)
    assert load_batch_meta(result.dir)["parallel"]["threads"] == engine.default_threads(5) == 2
    assert batch.thread_distribution([10] * 5, 12) == [3, 3, 2, 2, 2]


# 풀의 동적 재분배(가짜 spawn 컨텍스트) -----------------------------------------------------------


class SharedValue:
    """``multiprocessing.Value`` 대용: 값이 바뀐 이력을 남긴다."""

    def __init__(self, value: int) -> None:
        self._value = value
        self.history = [value]

    @property
    def value(self) -> int:
        return self._value

    @value.setter
    def value(self, new: int) -> None:
        self._value = new
        self.history.append(new)


class FakeProcess:
    count = 0

    def __init__(self, kwargs: dict) -> None:
        FakeProcess.count += 1
        self.sentinel = FakeProcess.count
        self.kwargs = kwargs
        self.exitcode = 0

    def start(self) -> None:
        pass

    def join(self) -> None:
        pass

    def close(self) -> None:
        pass


class FakeContext:
    def __init__(self) -> None:
        self.processes: list[FakeProcess] = []
        self.values: list[SharedValue] = []

    def Process(self, *, target, args, kwargs):  # noqa: N802 (multiprocessing 이름)
        self.processes.append(FakeProcess(kwargs))
        return self.processes[-1]

    def Value(self, typecode, value):  # noqa: N802
        assert typecode == "i"
        self.values.append(SharedValue(value))
        return self.values[-1]


def pool_tasks(*nodes: int) -> list:
    return [
        batch._Task(f"t{i}", "", None, Path(f"t{i}"), "base", "primary", Path(f"t{i}.error.txt"), nodes=n)
        for i, n in enumerate(nodes)
    ]


def drive_pool(monkeypatch, tasks, jobs, threads, budget):
    context = FakeContext()
    monkeypatch.setattr(batch.multiprocessing, "get_context", lambda method: context)
    monkeypatch.setattr(batch, "wait", lambda sentinels: [sentinels[0]])  # 먼저 띄운 프로세스가 먼저 끝난다
    monkeypatch.setattr(batch, "core_budget", lambda: budget)
    batch._run_pool(tasks, jobs, threads)
    return context


def test_pool_redistributes_threads_when_children_finish(monkeypatch):
    tasks = pool_tasks(30, 20, 10)
    context = drive_pool(monkeypatch, tasks, jobs=3, threads=None, budget=8)
    assert [p.kwargs["threads"] for p in context.processes] == [3, 3, 2]  # 처음 묶음은 셋을 넣어 한 번에 정한 값
    assert [p.kwargs["thread_value"] for p in context.processes] == context.values
    a, b, c = context.values
    assert a.history == [3]  # 먼저 끝난 자식
    assert b.history == [3, 4]  # 둘 남음: 8 // 2
    assert c.history == [2, 4, 6]  # 꼬리 자식 하나 남음: min(6, 8)
    assert [task.exitcode for task in tasks] == [0, 0, 0]


def test_pool_new_child_starts_with_value_that_includes_itself(monkeypatch):
    context = drive_pool(monkeypatch, pool_tasks(30, 20, 10), jobs=2, threads=None, budget=4)
    assert [p.kwargs["threads"] for p in context.processes] == [2, 2, 2]
    a, b, c = context.values
    assert (a.history, b.history, c.history) == ([2], [2], [2, 4])  # 둘이 남은 동안은 그대로, 꼬리만 커진다


def test_pool_with_fixed_threads_passes_no_shared_value(monkeypatch):
    context = drive_pool(monkeypatch, pool_tasks(30, 20, 10), jobs=2, threads=1, budget=12)
    assert [(p.kwargs["threads"], p.kwargs["thread_value"]) for p in context.processes] == [(1, None)] * 3
    assert context.values == []


# 자식의 공유 값 읽기(1D 다이오드, 같은 프로세스) -------------------------------------------------------


def short_diode(name: str):
    raw = yaml.safe_load(DIODE.read_text(encoding="utf-8"))
    raw["solve"] = [{"name": "forward", "sweep": {"contact": "anode", "from": "0 V", "to": "0.3 V", "step": "0.05 V"}}]
    return validate_structure(raw, name)


class Script:
    """읽을 때마다 차례로 값을 내는 공유 값 대용(마지막 값이 반복된다). 예외 값은 읽을 때 던진다."""

    def __init__(self, *values) -> None:
        self.values = list(values)
        self.reads = 0

    @property
    def value(self):
        item = self.values[min(self.reads, len(self.values) - 1)]
        self.reads += 1
        if isinstance(item, Exception):
            raise item
        return item


def e4_bytes(run_dir: Path) -> dict[str, bytes]:
    """E-4 바이트 불변 대상 자식 파일(이름 → 내용)."""
    paths = [*run_dir.glob("*.iv.csv"), *run_dir.glob("fields/**/*.npz"), run_dir / "mesh.npz", run_dir / "solver_log.csv"]
    return {p.relative_to(run_dir).as_posix(): p.read_bytes() for p in paths if p.is_file()}


def parallel_of(run_dir: Path) -> dict:
    return json.loads((run_dir / "run.json").read_text(encoding="utf-8"))["parallel"]


def test_child_reads_shared_value_before_every_solve_and_records_changes(tmp_path, monkeypatch):
    ds = load_devsim()
    applied = []
    real_set_parameter = ds.set_parameter

    def spy(**kwargs):
        if kwargs["name"] == "threads_available":
            applied.append(kwargs["value"])
        return real_set_parameter(**kwargs)

    monkeypatch.setattr(ds, "set_parameter", spy)
    structure = short_diode("shared-script")
    fixed = run_structure(structure, tmp_path / "fixed", source_text="", threads=1)
    assert applied == [1, 1]  # 시작 값, 끝의 되돌림
    assert set(parallel_of(fixed)) == {"threads", "mkl_num_threads", "jobs"}  # 공유 값이 없으면 thread_changes 키도 없다

    applied.clear()
    script = Script(1, 1, 2, 2, 2, 9, 0, 3)  # 9와 0은 1–6 밖이라 시작 값 1을 쓴다(9에서 2 -> 1, 0에서는 그대로)
    dynamic = run_structure(structure, tmp_path / "dynamic", source_text="", threads=1, thread_value=script)
    parallel = parallel_of(dynamic)
    assert parallel["threads"] == 1  # 시작 값은 그대로 남는다
    # solve 3은 점 0(0 V 복원)이고, 한 점에 solve 하나씩 풀리므로 solve 8은 점 5다
    assert parallel["thread_changes"] == [[3, 0, 2], [6, 3, 1], [8, 5, 3]]
    assert applied == [1, 2, 1, 3, 1]
    assert script.reads >= 8  # solve마다 한 번씩 읽는다
    fixed_bytes, dynamic_bytes = e4_bytes(fixed), e4_bytes(dynamic)
    assert {"mesh.npz", "solver_log.csv", "forward.iv.csv"} <= set(fixed_bytes)
    assert fixed_bytes == dynamic_bytes  # 스레드 수는 결과 바이트를 바꾸지 않는다(E-4)


def test_child_keeps_start_value_when_shared_value_is_unreadable_or_out_of_range(tmp_path):
    script = Script(OSError("읽지 못함"), 99, 0, -3)
    run = run_structure(short_diode("shared-bad"), tmp_path / "bad", source_text="", threads=2, thread_value=script)
    parallel = parallel_of(run)
    assert (parallel["threads"], parallel["thread_changes"]) == (2, [])  # 동적 실행이라 키는 있고 기록은 비어 있다


def test_child_returns_to_start_value_when_shared_value_turns_invalid_after_a_change(tmp_path, monkeypatch):
    ds = load_devsim()
    applied = []
    real_set_parameter = ds.set_parameter

    def spy(**kwargs):
        if kwargs["name"] == "threads_available":
            applied.append(kwargs["value"])
        return real_set_parameter(**kwargs)

    monkeypatch.setattr(ds, "set_parameter", spy)
    script = Script(4, 99, 99, OSError("읽지 못함"), 99)  # 4를 적용한 뒤 범위 밖·읽기 실패는 시작 값 2로 돌아간다(B-20 (c))
    run = run_structure(short_diode("shared-return"), tmp_path / "return", source_text="", threads=2, thread_value=script)
    parallel = parallel_of(run)
    assert parallel["threads"] == 2
    assert [change[2] for change in parallel["thread_changes"]] == [4, 2]
    assert applied == [2, 4, 2, 1]  # 시작 값, 4, 시작 값으로 복귀(한 번만), 끝의 되돌림


# 배치 E-4 불변(tiny 배치, DEVSIM) ------------------------------------------------------------------


def test_tiny_batch_bytes_equal_between_fixed_threads_and_dynamic(tmp_path, monkeypatch):
    spec = load_batch(TINY_BATCH)
    fixed = run_batch(spec.children, tmp_path / "fixed", name="fixed", jobs=2, threads=1, source_text=spec.source_text)
    monkeypatch.setattr(batch, "core_budget", lambda: 4)  # 둘이 도는 동안 2, 하나 남으면 4
    monkeypatch.setattr(engine, "core_budget", lambda: 4)  # batch.json threads = default_threads(2)
    dynamic = run_batch(spec.children, tmp_path / "dynamic", name="dynamic", jobs=2, source_text=spec.source_text)
    assert fixed.exit_code == dynamic.exit_code == 0
    fixed_meta, dynamic_meta = load_batch_meta(fixed.dir), load_batch_meta(dynamic.dir)
    assert (fixed_meta["parallel"]["threads_policy"], dynamic_meta["parallel"]["threads_policy"]) == ("fixed", "dynamic")
    assert dynamic_meta["parallel"]["threads"] == 2
    for child in spec.children:
        assert "thread_changes" not in parallel_of(fixed.dir / child.label)
        assert isinstance(parallel_of(dynamic.dir / child.label)["thread_changes"], list)
        assert e4_bytes(fixed.dir / child.label) == e4_bytes(dynamic.dir / child.label)
    for name in ("batch-extract.json", "verify.json"):
        assert (fixed.dir / name).read_bytes() == (dynamic.dir / name).read_bytes(), name
