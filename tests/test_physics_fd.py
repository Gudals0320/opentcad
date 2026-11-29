"""Fermi-Dirac 통계 시험: η(u) 근사와 DEVSIM 식, 손 도함수, S4-5 어림 함수, 1D n+ 1e20 작은 다이오드 열평형·BGN 조합.

기준 입력은 tests/data/stage4b/n20-small.yaml(노드 257개)이고 모델 목록과 스윕만 바꾼다. 열평형 V_bi와 −0.1 V 전류를 보려고
스윕은 0 → −0.1 V 한 걸음이다(점 0이 열평형). 정확한 η는 이 파일 안에서 scipy 수치 적분 F_{1/2}를 브렌트로 뒤집어 독립으로 구한다.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest
import yaml
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit

from opentcad.engine import set_precision
from opentcad.physics import fermi_dirac as fd
from opentcad.physics.models import check
from opentcad.physics.params import CONSTANTS
from opentcad.results import load_run
from opentcad.run import run_structure
from opentcad.structure import validate_structure

N20_SMALL = Path(__file__).resolve().parent / "data" / "stage4b" / "n20-small.yaml"
FD = "statistics.fermi_dirac"
BGN = "bandgap_narrowing.slotboom"
OFF_MODELS = ["poisson", "continuity", "srh", "mobility.constant"]
N_C, N_V = 2.8e19, 1.04e19  # 노트 4절 파라미터 표(Sze)
V_T = CONSTANTS["k"].value * 300.0 / CONSTANTS["q"].value


def _exact_eta(u: float) -> float:
    """u = F_{1/2}(η)의 정확한 역함수(scipy 수치 적분 + 브렌트)."""

    def fermi_half(eta: float) -> float:
        top = max(eta, 0.0) + 60.0
        points = [eta] if eta > 0.0 else None
        value = quad(lambda t: math.sqrt(t) * expit(eta - t), 0.0, top, points=points, limit=400, epsabs=1e-13, epsrel=1e-13)[0]
        return 2.0 / math.sqrt(math.pi) * value

    return brentq(lambda e: fermi_half(e) - u, -60.0, 80.0, xtol=1e-14, rtol=1e-14)


def _structure(models: list[str], sweep: dict | None = None):
    data = yaml.safe_load(N20_SMALL.read_text(encoding="utf-8"))
    data["physics"]["models"] = models
    data["solve"] = [{"name": "reverse", "sweep": sweep or {"contact": "anode", "from": "0 V", "to": "-0.1 V", "step": "0.1 V"}}]
    return validate_structure(data, "n20-small.yaml")


def _run(tmp_path_factory, name: str, structure):
    path = run_structure(structure, tmp_path_factory.mktemp(name) / "run", source_text="", threads=1)
    return load_run(path)


def _vbi(run) -> float:
    x = run.mesh.regions["si"].coords.ravel()
    psi = run.fields("reverse", 0).node["si"]["Potential"]
    return float(psi[np.argmax(x)] - psi[np.argmin(x)])


@pytest.fixture(scope="module")
def off_run(tmp_path_factory):
    return _run(tmp_path_factory, "fd-off", _structure(OFF_MODELS))


@pytest.fixture(scope="module")
def fd_run(tmp_path_factory):
    return _run(tmp_path_factory, "fd-on", _structure([*OFF_MODELS, FD]))


@pytest.fixture(scope="module")
def bgn_fd_run(tmp_path_factory):
    return _run(tmp_path_factory, "bgn-fd", _structure([*OFF_MODELS, BGN, FD]))


# (a) JD 근사의 정확도 ---------------------------------------------------------


def test_eta는_수치_적분_역함수와_정해진_한도_안에서_같다():
    low = np.array([1e-3, 1e-2, 0.1, 0.5, 1.0, 2.0, 3.7])
    assert np.max(np.abs(fd.eta(low) - [_exact_eta(u) for u in low])) <= 1e-4
    high = np.array([3.7, 5.9, 8.1, 8.45, 9.0, 10.3, 30.0, 50.0])
    assert np.max(np.abs(fd.eta(high) - [_exact_eta(u) for u in high])) <= 2e-2


def test_eta는_u_b에서_이어지고_범위_밖_입력에서도_유한하다():
    below, above = fd.eta(np.nextafter(fd.U_B, 0.0)), fd.eta(fd.U_B)
    assert abs(float(above - below)) <= 1e-12
    out_of_range = fd.eta(np.array([1e-30, 60.0, 1e3, 1e8]))
    assert np.all(np.isfinite(out_of_range))


# (b) S4-5 어림 -----------------------------------------------------------------


def test_S4_5_fd_어림은_노트_값_31p2988_mV이고_독립_수치_적분_합과_같다():
    structure = _structure([*OFF_MODELS, FD])
    estimate = fd.estimate_vbi_shift(structure)
    assert estimate == pytest.approx(31.2988e-3, rel=1e-4)  # 노트 식 6 표
    n_side = V_T * (_exact_eta(1e20 / N_C) - math.log(1e20 / N_C))
    p_side = V_T * (_exact_eta(1e17 / N_V) - math.log(1e17 / N_V))
    assert estimate == pytest.approx(n_side + p_side, rel=1e-6)
    assert (n_side, p_side) == pytest.approx((31.2108e-3, 0.0880e-3), rel=1e-3)
    assert estimate == fd.estimate_vbi_shift(_structure(OFF_MODELS))  # 끈 구조도 같은 값(모델과 무관)


# (c) 1D 열평형 ΔV_bi와 바뀌지 않을 곳 ------------------------------------------------


def test_FD_켬_열평형_수렴과_V_bi_이동이_어림의_0p3에서_3배(off_run, fd_run):
    assert fd_run.meta["status"] == "ok" and fd_run.sweeps["reverse"].status == "ok"
    estimate = fd.estimate_vbi_shift(_structure([*OFF_MODELS, FD]))
    shift = _vbi(fd_run) - _vbi(off_run)
    assert 0.3 * estimate <= shift <= 3.0 * estimate, (shift, estimate)


def test_FD_p쪽_중성_영역_ψ는_끔과_1_mV_안에서_같다(off_run, fd_run):
    x = off_run.mesh.regions["si"].coords.ravel()
    mask = fd.neutral_p_nodes(_structure([*OFF_MODELS, FD]), x)
    assert mask.sum() > 10 and x[mask].max() <= 0.35063e-4 + 1e-9  # 노트 식 7: x ≤ 0.35063 µm
    dpsi = fd_run.fields("reverse", 0).node["si"]["Potential"] - off_run.fields("reverse", 0).node["si"]["Potential"]
    assert np.max(np.abs(dpsi[mask])) <= 1e-3


# (d) 밴드갭 축소와의 허용 조합 ----------------------------------------------------


def test_BGN_FD_허용_조합은_규칙을_통과하고_열평형이_수렴한다(bgn_fd_run, fd_run):
    assert check([*OFF_MODELS, BGN, FD], 1) == [] and check([*OFF_MODELS, FD, BGN], 1) == []
    assert bgn_fd_run.meta["status"] == "ok" and bgn_fd_run.sweeps["reverse"].status == "ok"
    assert _vbi(bgn_fd_run) < _vbi(fd_run)  # 밴드갭 축소가 접합 전위를 줄이는 방향은 FD를 더해도 그대로다


# (e) DEVSIM 식과 numpy 값, 손 도함수 --------------------------------------------------

U = np.array([0.01, 0.1, 0.3, 1.0, 2.0, 3.5714285714285716, 5.9, 8.4, 8.5, 10.0, 20.0, 30.0, 50.0, 60.0, 100.0])


@pytest.fixture
def node_ds(ds):
    """노드 15개 1D 메쉬. 정밀도는 extended(계획의 시험 정밀도)이고 Electrons는 노드마다 u·N_c다."""
    set_precision(ds, True)
    ds.create_1d_mesh(mesh="m")
    ds.add_1d_mesh_line(mesh="m", pos=0.0, ps=1.0 / 14, tag="a")
    ds.add_1d_mesh_line(mesh="m", pos=1.0, ps=1.0 / 14, tag="b")
    ds.add_1d_contact(mesh="m", name="a", tag="a", material="metal")
    ds.add_1d_contact(mesh="m", name="b", tag="b", material="metal")
    ds.add_1d_region(mesh="m", material="Si", region="r", tag1="a", tag2="b")
    ds.finalize_mesh(mesh="m")
    ds.create_device(mesh="m", device="d")
    for name, value in (("N_c", N_C), ("N_v", N_V), ("V_t", V_T)):
        ds.set_parameter(device="d", region="r", name=name, value=value)
    for name, scale in (("Electrons", N_C), ("Holes", N_V)):
        ds.node_solution(device="d", region="r", name=name)
        ds.set_node_values(device="d", region="r", name=name, values=list(U * scale))
    return ds


def _close(actual, expected, rel: float) -> None:
    np.testing.assert_allclose(actual, expected, rtol=rel, atol=0.0)


def _values(ds, name: str) -> np.ndarray:
    return np.asarray(ds.get_node_model_values(device="d", region="r", name=name))


def test_eta_expression은_numpy_값과_상대_1e_12로_같다(node_ds):
    node_ds.node_model(device="d", region="r", name="eta", equation=fd.eta_expression("(Electrons/N_c)"))
    _close(_values(node_ds, "eta"), fd.eta(U), 1e-12)


def test_FD_노드_모델과_손_도함수는_ln_γ와_유한_차분에_맞는다(node_ds):
    fd.create_fermi_dirac(node_ds, "d", "r")
    lg = np.log(U) - fd.eta(U)
    _close(_values(node_ds, fd.LG_N), lg, 1e-12)
    _close(_values(node_ds, fd.LG_P), lg, 1e-12)  # 같은 u에서 정공도 같은 꼴
    _close(_values(node_ds, fd.G_N), np.exp(lg), 1e-12)
    _close(_values(node_ds, fd.D_N), V_T * lg, 1e-12)
    _close(_values(node_ds, fd.D_P), -V_T * lg, 1e-12)
    h = 1e-6 * U  # 중앙 차분: u_b를 가로지르는 점은 뺀다(두 가지의 기울기가 u_b에서 7자리 같아 8.4·8.5도 각 가지 안이다)
    slope = ((np.log(U + h) - fd.eta(U + h)) - (np.log(U - h) - fd.eta(U - h))) / (2 * h) / N_C
    _close(_values(node_ds, f"{fd.LG_N}:Electrons"), slope, 1e-6)
    _close(_values(node_ds, f"{fd.G_N}:Electrons"), _values(node_ds, fd.G_N) * _values(node_ds, f"{fd.LG_N}:Electrons"), 1e-12)
    _close(_values(node_ds, f"{fd.D_P}:Holes"), -V_T * _values(node_ds, f"{fd.LG_P}:Holes"), 1e-12)


# (f) 열평형 전류 ---------------------------------------------------------------


@pytest.mark.parametrize("which", ["fd_run", "bgn_fd_run"])
def test_FD_열평형_전류는_그_소자_역방향_0p1V_전류의_1e_3_아래이다(which, request):
    run = request.getfixturevalue(which)
    current = run.sweeps["reverse"].columns["I_anode"]
    assert abs(current[0]) <= 1e-3 * abs(current[-1]), current
    # 접촉 소수 캐리어·SRH의 γ가 빠지면 열평형이 어긋나 1e-14 A/cm² 안팎이 남는다(바른 식은 1e-25)
    assert abs(current[0]) <= 1e-9 * abs(current[-1]), current


# srh 끔 보존 --------------------------------------------------------------------


def test_FD_srh_끔은_모든_점에서_USRH가_0이다(tmp_path_factory, fd_run):
    sweep = {"contact": "anode", "from": "0 V", "to": "0.5 V", "step": "0.25 V"}
    run = _run(tmp_path_factory, "fd-no-srh", _structure(["poisson", "continuity", "mobility.constant", FD], sweep))
    assert run.sweeps["reverse"].status == "ok"
    points = run.sweeps["reverse"].columns["point"]
    assert len(points) == 3 and run.sweeps["reverse"].columns["V_anode"][-1] == pytest.approx(0.5)
    for k in points:
        assert np.all(run.fields("reverse", int(k)).node["si"]["USRH"] == 0.0), k
    assert np.max(np.abs(fd_run.fields("reverse", 1).node["si"]["USRH"])) > 0.0  # 대조: srh를 켠 같은 소자는 0이 아니다
