"""장채널 1D MOS Pao-Sah 계산(opentcad.paosah)의 S3-7 재현 시험.

기대값과 허용 폭의 근거는 docs/research/testing-basis.md "SS_ref 재현"이다.
"""

import dataclasses
import math

import numpy as np
import pytest

from opentcad.paosah import BASIS, basis_grid, drain_current, fit, reproduce, textbook_ss
from opentcad.paosah import mos1d


def test_S3_7_ss_ref_reproduction():
    """고정 입력·고정 격자로 SS_ref·V_th·μ_ext/μ·교과서 SS·V_g = 0 전류를 재현한다."""
    r = reproduce()
    assert r["ss"] == pytest.approx(79.77, abs=0.05)
    assert r["vth"] == pytest.approx(0.946, abs=0.001)
    assert r["mu_ratio"] == pytest.approx(0.954, abs=0.002)
    assert r["ss_points"] == 32
    assert r["ss_textbook"] == pytest.approx(76.37, abs=0.01)
    assert r["id_vg0"] == pytest.approx(1.3e-18, rel=0.10)


def test_basis_grid_shape():
    vg = basis_grid()
    assert len(vg) == 281
    assert vg[0] == 0.0
    assert vg[-1] == 2.5
    assert np.all(np.diff(vg) > 0)
    step = np.round(np.diff(vg), 6)
    assert set(step) == {0.005, 0.01}
    assert np.all(step[(vg[:-1] >= 0.6) & (vg[:-1] < 0.9)] == 0.005)


# 틀린 상수 하나 -> basis에 적힌 SS. 79.77 ± 0.05 밖이어야 S3-7이 그 오류를 잡는다.
WRONG_CONSTANTS = [
    pytest.param({"q": 1.602e-19}, 79.69, id="q"),
    pytest.param({"t_ox": 1.01e-6}, 79.96, id="t_ox"),
    pytest.param({"n_i": 1.45e10}, 80.07, id="n_i"),
    pytest.param({"eps_si_r": 11.7}, 80.25, id="eps_si"),
]


@pytest.mark.parametrize("change, expected", WRONG_CONSTANTS)
def test_S3_7_one_wrong_constant_moves_ss_out_of_band(change, expected):
    vg = basis_grid()
    p = dataclasses.replace(BASIS, **change)
    ss = fit(vg, drain_current(vg, p), p)["ss"]
    assert ss == pytest.approx(expected, abs=0.03)
    assert abs(ss - 79.77) > 0.05


@pytest.mark.parametrize("u", [1e-12, 1e-6, 1e-3, -1e-3, -1e-6, -1e-12, 60.0])
@pytest.mark.parametrize("v", [0.0, 0.05 / 0.025852])
def test_surface_field_positive_finite_at_small_u(u, v):
    """작은 u에서 e^{-u} + u - 1의 상쇄가 E를 음수·0·nan으로 만들지 않는다."""
    e = mos1d.surface_field(u, v, BASIS)
    assert math.isfinite(e)
    assert e > 0.0


def test_series_branch_is_continuous_at_switch():
    """급수와 정확식은 |u| = 1e-3에서 상대 1e-9 안으로 이어진다."""
    for u in (1e-3, -1e-3):
        assert mos1d._g_series(u) == pytest.approx(mos1d._g_exact(u), rel=1e-9)


def test_swing_grid_shift_stays_within_basis_tolerance():
    """스윕 격자를 2 mV 옮겨도 SS는 79.748-79.783 안이다(맞춤 구간에 드는 점이 바뀌는 흔들림)."""
    vg = basis_grid() + 0.002
    ss = fit(vg, drain_current(vg, BASIS), BASIS)["ss"]
    # basis의 범위는 소수 셋째 자리까지 적힌 값이라 같은 자리로 맞춰 비교한다(2 mV는 79.7834).
    assert 79.748 <= round(ss, 3) <= 79.783


def test_textbook_ss_basis():
    assert textbook_ss(BASIS) == pytest.approx(76.37, abs=0.01)
