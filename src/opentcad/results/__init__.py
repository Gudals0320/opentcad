"""결과 레이어: 1D·2D·3D 공통 결과 형식(명세는 format.md)과 배치 결과(batch.json·batch-extract.json). Vth·SS·DIBL·Ion/Ioff 추출은 results.extraction."""

from opentcad.results.batch import (
    BATCH_EXTRACT_KIND,
    BATCH_KIND,
    MODEL_COMPARE_KIND,
    extract_batch,
    extract_comparisons,
    load_batch_meta,
    write_batch_extraction,
    write_batch_meta,
    write_comparison_extraction,
)
from opentcad.results.reader import Fields, Mesh, Region, ResultsError, Run, Sweep, load_run
from opentcad.results.writer import SCHEMA_VERSION, RunWriter, register_child

__all__ = [
    "SCHEMA_VERSION", "RunWriter", "register_child", "load_run", "Run", "Mesh", "Region", "Sweep", "Fields", "ResultsError",
    "BATCH_KIND", "BATCH_EXTRACT_KIND", "write_batch_meta", "load_batch_meta", "extract_batch", "write_batch_extraction",
    "MODEL_COMPARE_KIND", "extract_comparisons", "write_comparison_extraction",
]
