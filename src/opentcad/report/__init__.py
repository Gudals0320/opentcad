"""리포트 레이어: 실행·배치마다 단일 오프라인 HTML. devsim을 import하지 않는다."""

from opentcad.report.html import build_report
from opentcad.report.batch import build_batch_report

__all__ = ["build_batch_report", "build_report"]
