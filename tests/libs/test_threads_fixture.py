"""tests/libs의 ``ds`` fixture가 리셋 뒤 모델 평가 스레드를 1로 정한다(B-16)."""

from __future__ import annotations


def test_libs_ds_fixture_sets_threads_to_one_after_reset(ds):
    assert ds.get_parameter(name="threads_available") == 1
