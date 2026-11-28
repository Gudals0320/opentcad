"""속도 포화 S4-5 어림 함수 시험(노트 velocity_saturation.md 식 2의 손 계산 값, devsim 없음)."""

from __future__ import annotations

import subprocess
import sys

import pytest

from opentcad.physics.velocity_saturation import estimate_ion_change

L_0P50 = 0.5e-4  # cm
V_GT = 1.5 - 0.91356  # V_g − VTH_L0P50_LIN
MU, V_SAT = 400.0, 1.0e7  # params.py mu_n, vsat_e


def test_ion_change_matches_note_hand_calculation():
    # 노트 식 2: E_c = 2·1e7/400 = 5e4 V/cm, E_c·L = 2.5 V, I_vs/I_0 = 2.5/3.08644 = 0.80999
    assert estimate_ion_change(L_0P50, V_GT, MU, V_SAT) == pytest.approx(-0.19001, abs=5e-6)
    assert estimate_ion_change(L_0P50, V_GT, MU, V_SAT) == pytest.approx(-V_GT / (V_GT + 2.5), rel=1e-12)


def test_ion_change_limits_and_monotonic_in_each_input():
    base = estimate_ion_change(L_0P50, V_GT, MU, V_SAT)
    assert estimate_ion_change(1.0, V_GT, MU, V_SAT) == pytest.approx(0.0, abs=1e-4)  # 긴 채널: 포화가 없다
    assert estimate_ion_change(L_0P50, V_GT, MU, 1e15) == pytest.approx(0.0, abs=1e-6)  # v_sat → ∞
    assert estimate_ion_change(L_0P50 / 2, V_GT, MU, V_SAT) < base  # 짧은 채널일수록 더 줄어든다
    assert estimate_ion_change(L_0P50, 2 * V_GT, MU, V_SAT) < base  # 오버드라이브가 클수록 더 줄어든다
    assert base < 0.0


def test_estimate_is_importable_without_devsim():
    code = "import sys; import opentcad.physics.velocity_saturation; print('devsim' in sys.modules)"
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True, stdin=subprocess.DEVNULL)
    assert out.stdout.strip() == "False"
