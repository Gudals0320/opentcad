"""장채널 1D MOS Pao-Sah 정밀 계산: 독립 기준점(numpy/scipy만, devsim·다른 opentcad 모듈 import 없음)."""

from opentcad.paosah.mos1d import BASIS, MosInputs, basis_grid, drain_current, fit, reproduce, textbook_ss

__all__ = ["BASIS", "MosInputs", "basis_grid", "drain_current", "fit", "reproduce", "textbook_ss"]
