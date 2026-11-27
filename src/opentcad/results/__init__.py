"""결과 레이어: 1D·2D·3D 공통 결과 형식(명세는 format.md). Vth·SS·DIBL·Ion/Ioff 추출은 이후 단계."""

from opentcad.results.reader import Fields, Mesh, Region, ResultsError, Run, Sweep, load_run
from opentcad.results.writer import SCHEMA_VERSION, RunWriter, register_child

__all__ = [
    "SCHEMA_VERSION", "RunWriter", "register_child", "load_run", "Run", "Mesh", "Region", "Sweep", "Fields", "ResultsError",
]
