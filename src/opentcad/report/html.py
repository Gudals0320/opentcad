"""실행 디렉터리 하나에서 오프라인 단일 report.html을 만든다.

입력은 run.json 계열(load_run)과 verify.json뿐이다(MOSFET은 추출 단계의 extract.json도 읽는다). 그림은 SVG를 base64 data URI
<img>로 넣고, JS·외부 링크·외부 파일이 없다. 동적 문장은 모두 html.escape를 거친다. 카드 값은 유효숫자 4자리 지수 표기(.3e)다.
소자 종류(run.json device)가 MOSFET이면 그림 묶음·추출값 표·경고 표시를 더하고, 다이오드 출력은 그대로다.
3D MOSFET(dimension 3)은 채널 가로 단면 맵 둘과 요약의 W·z 층을 더하고 전류 단위(A)는 run.json units에서 읽는다.
원통 MOSFET(device.coordinates cylindrical)은 단면 맵 축이 r·z이고 W는 W_eff = 2π·r(전류 A)이며, 고정 전하 영역이 있으면 고정 전하 맵을 더한다.
동작 시퀀스 실행(format.md "동작 시퀀스")은 V_th–log t·FN 그림 둘과 op별 표를 "동작 시퀀스" 절로 더한다.
"""

from __future__ import annotations

import base64
import html
import json
from pathlib import Path
from string import Template

from opentcad.report.figures import FIGURES, FigureData
from opentcad.report.figures import UM_PER_CM
from opentcad.report.figures_mosfet import CURVE_FIGURES, READ_NO_CURVE, MosfetFigureData, mosfet_figures
from opentcad.report.figures_sequence import fn_figure, vth_time_figure
from opentcad.results import Run, load_run

VERIFY_SCHEMA_VERSION = 1
IMG_WIDTH, IMG_HEIGHT = 384, 288  # px. 그림 288 x 216 pt의 4/3배

STATUS_LABEL = {True: ("pass", "통과"), False: ("fail", "실패"), None: ("na", "해당 없음")}
SWEEP_STATUS = {"ok": ("pass", "완료"), "failed": ("fail", "실패"), "running": ("na", "진행 중")}

# (alt, figcaption) 순서는 figures.FIGURES와 같다.
CAPTIONS = (
    ("순방향 |I_anode| 로그 그래프",
     "순방향 |I_anode|(로그). DEVSIM 실선, 참조 솔버 x, 세분 참조 삼각형. 점선은 I_floor와 1000·I_floor, 빈 원은 비교에서 제외한 점."),
    ("역방향 |I_anode| 로그 그래프",
     "역방향 |I_anode|(로그). 표식은 순방향 그림과 같다."),
    ("점별 상대 오차 로그 그래프",
     "점별 상대 오차 e_k(참조 솔버·세분 참조 대 DEVSIM, 로그). 점선은 허용치 1 %이고 제외한 점은 그리지 않는다."),
    ("열평형 전위 그래프", "열평형 전위 ψ(x). x는 µm. DEVSIM 실선, 참조 솔버 파선, 세분 참조 점선."),
    ("열평형 전자·정공 농도 로그 그래프", "열평형 전자 n(실선)·정공 p(파선) 농도(로그), DEVSIM."),
    ("점별 Newton 반복 수 그래프", "점별 Newton 반복 수(DEVSIM 실행). 스윕마다 한 선."),
    ("점별 마지막 rel_error 로그 그래프",
     "점별 마지막 반복의 rel_error(영역·방정식 중 최댓값, 로그, DEVSIM 실행)."),
)

# 동작 시퀀스 절의 그림 둘(figures_sequence 순서)
SEQUENCE_CAPTIONS = (
    ("V_th 대 시간 로그 그래프",
     "V_th(op 안 시각 t, 로그). op마다 선이고 점은 체크포인트(decade 읽기와 op 끝 읽기)다. 점선은 초기 상태의 V_th0."),
    ("FN 그림 ln(|I|/E²) 대 1/E 그래프",
     "첫 program op의 걸음별 ln(|I|/E²)–1/E(E는 게이트 가운데 r_a의 전계). 점선은 기울기 −B 직선(점 평균을 지난다)."),
)

CSS = """
:root{--bg:#f6f7f9;--surface:#fff;--fg:#1c2330;--muted:#556070;--line:#d6dce4;--accent:#1b4f8a;
--pass:#1b6b39;--pass-bg:#e2f3e8;--fail:#a1232a;--fail-bg:#fbe4e5;--na:#465160;--na-bg:#e9edf2;
--s1:4px;--s2:8px;--s3:12px;--s4:16px;--s5:24px;--radius:6px;
--fs-s:.8125rem;--fs-m:.9375rem;--fs-l:1.1875rem;--fs-xl:1.625rem;
--font:system-ui,"Segoe UI","Apple SD Gothic Neo","Malgun Gothic","Noto Sans KR",sans-serif}
*{box-sizing:border-box}
html{color-scheme:light}
body{margin:0;background:var(--bg);color:var(--fg);font:var(--fs-m)/1.5 var(--font);font-variant-numeric:tabular-nums}
main{max-width:960px;margin:auto;padding:var(--s3)}
header{padding:var(--s4) 0 var(--s2)}
h1{margin:0;font-size:var(--fs-xl);line-height:1.25;overflow-wrap:anywhere}
h2{margin:var(--s5) 0 var(--s3);padding-left:var(--s3);border-left:4px solid var(--accent);font-size:var(--fs-l)}
.sub{margin:var(--s1) 0 0;color:var(--muted);font-size:var(--fs-s)}
.stats{display:grid;grid-template-columns:repeat(auto-fit,minmax(120px,1fr));gap:var(--s2);margin-top:var(--s3)}
.stat{background:var(--surface);border:1px solid var(--line);border-radius:var(--radius);padding:var(--s2) var(--s3)}
.stat b{display:block;font-size:var(--fs-l)}
.stat span{color:var(--muted);font-size:var(--fs-s)}
.stat.fail{background:var(--fail-bg);border-color:var(--fail)}
.stat.pass{background:var(--pass-bg);border-color:var(--pass)}
table{border-collapse:collapse;width:100%;background:var(--surface);font-size:var(--fs-s)}
table.wide{min-width:36rem}
th,td{border:1px solid var(--line);padding:var(--s1) var(--s2);text-align:left;vertical-align:top;overflow-wrap:break-word}
thead th{background:var(--na-bg);white-space:nowrap}
tbody th{font-weight:600;white-space:nowrap}
td.num{text-align:right;white-space:nowrap}
td.title{min-width:10rem}
tr.fail td,tr.fail th{background:var(--fail-bg)}
.badge{display:inline-block;padding:0 var(--s2);border-radius:var(--radius);font-weight:600;white-space:nowrap}
.badge.pass{background:var(--pass-bg);color:var(--pass)}
.badge.fail{background:var(--fail);color:#fff}
.badge.na{background:var(--na-bg);color:var(--na)}
small{display:block;color:var(--muted)}
.figs{display:grid;grid-template-columns:repeat(auto-fit,minmax(320px,1fr));gap:var(--s4)}
figure{margin:0;background:var(--surface);border:1px solid var(--line);border-radius:var(--radius);padding:var(--s2)}
img{max-width:100%;height:auto;display:block;margin:auto}
figcaption{margin-top:var(--s2);color:var(--muted);font-size:var(--fs-s)}
"""

# MOSFET 리포트에만 더하는 스타일(다이오드 리포트의 바이트를 지키려고 CSS와 따로 둔다). warn은 severity warning 카드의 실패 표시다.
MOSFET_CSS = """:root{--warn:#7a4f00;--warn-bg:#fdf0d5;--warn-line:#c98a00}
.stat.warn{background:var(--warn-bg);border-color:var(--warn-line)}
tr.warn td,tr.warn th{background:var(--warn-bg)}
.badge.warn{background:var(--warn-bg);color:var(--warn);box-shadow:inset 0 0 0 1px var(--warn-line)}
.ext tbody th{white-space:normal}
.note{margin:var(--s1) 0 0;color:var(--warn);font-size:var(--fs-s)}
"""

# 동작 시퀀스 실행에만 더하는 스타일(공유 CSS의 바이트를 지키려고 따로 둔다)
SEQUENCE_CSS = """#sequence .figs{margin-bottom:var(--s4)}
#sequence td.num{white-space:nowrap}
"""

PAGE = Template("""<!doctype html>
<html lang="ko">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>$title</title>
<style>$css</style>
</head>
<body>
<main>
<header>
<h1>$title</h1>
<p class="sub">$subtitle</p>
<div class="stats">$stats</div>
</header>
<section id="cards">
<h2>검증 카드</h2>
<div style="overflow-x:auto">
<table class="wide">
<thead><tr><th>ID</th><th>제목</th><th>판정</th><th>값</th><th>허용</th><th>I_floor</th><th>제외한 점</th></tr></thead>
<tbody>
$cards
</tbody>
</table>
</div>
</section>$extraction
<section id="figures">
<h2>그림</h2>
<div class="figs">
$figures
</div>
</section>
<section id="sweeps">
<h2>스윕 상태</h2>
<div style="overflow-x:auto">
<table class="wide">
<thead><tr><th>스윕</th><th>전극</th><th>시작 (V)</th><th>끝 (V)</th><th>간격 (V)</th><th>요청 점</th><th>수렴 점</th><th>상태</th><th>실패 사유</th></tr></thead>
<tbody>
$sweeps
</tbody>
</table>
</div>
</section>
<section id="parameters">
<h2>파라미터</h2>
<div style="overflow-x:auto">
<table class="wide">
<thead><tr><th>재료</th><th>이름</th><th>값</th><th>단위</th><th>출처</th></tr></thead>
<tbody>
$parameters
</tbody>
</table>
</div>
</section>
<section id="environment">
<h2>실행 환경</h2>
<div style="overflow-x:auto">
<table>
<tbody>
$environment
</tbody>
</table>
</div>
</section>
</main>
</body>
</html>
""")


def _esc(value: object) -> str:
    return html.escape(str(value), quote=True)


def _sci(value: float | None) -> str:
    """유효숫자 4자리 지수 표기. 값이 없으면 -."""
    return "-" if value is None else f"{value:.3e}"


def _inline(value: object) -> str:
    """dict·list·실수를 한 줄 글로."""
    if value is None:
        return "-"
    if isinstance(value, dict):
        return ", ".join(f"{k}: {_inline(v)}" for k, v in value.items()) or "-"
    if isinstance(value, (list, tuple)):
        return ", ".join(_inline(v) for v in value) or "-"
    if isinstance(value, float):
        return f"{value:.4g}"
    return str(value)


def _badge(kind: str, label: str) -> str:
    return f'<span class="badge {kind}">{label}</span>'


# 섹션 -------------------------------------------------------------------------------------


def _is_warning(card: dict) -> bool:
    return card.get("severity", "error") == "warning"


def _card_row(card: dict) -> str:
    kind, label = STATUS_LABEL[card["passed"]]
    if card["passed"] is False and _is_warning(card):
        kind, label = "warn", "경고"
    details = card.get("details") or {}
    reason = f"<small>{_esc(details['reason'])}</small>" if details.get("reason") else ""
    if details.get("pointwise_floor"):
        floor = "점별 바닥"
    elif details.get("i_floor_a") is not None:
        floor = _sci(max(details["i_floor_a"], details["i_floor_b"]))
    else:
        floor = "-"
    notes = []
    for sweep in (details.get("sweeps") or {}).values():
        notes += sweep.get("excluded", [])
        notes += [f"누락 {name}" for name in sweep.get("missing", [])]
    return (
        f'<tr id="card-{_esc(card["id"])}" class="{kind}"><th scope="row">{_esc(card["id"])}</th>'
        f'<td class="title">{_esc(card["title"])}</td><td>{_badge(kind, label)}{reason}</td>'
        f'<td class="num">{_sci(card["value"])}</td><td class="num">{_sci(card["limit"])} {_esc(card["unit"])}</td>'
        f'<td class="num">{floor}</td><td>{_esc(", ".join(notes)) if notes else "-"}</td></tr>')


def _figure(svg: bytes, alt_caption: tuple[str, str], note: str = "") -> str:
    """note는 비운 그림의 까닭(MOSFET 그림 묶음). 있으면 figcaption 아래에 보인다."""
    uri = "data:image/svg+xml;base64," + base64.b64encode(svg).decode("ascii")
    alt, caption = alt_caption
    shown = f'<p class="note">그림 없음: {_esc(note)}</p>' if note else ""
    return (f'<figure><img src="{uri}" width="{IMG_WIDTH}" height="{IMG_HEIGHT}" alt="{_esc(alt)}">'
            f"<figcaption>{_esc(caption)}</figcaption>{shown}</figure>")


def _failure_text(failure: dict | None) -> str:
    if not failure:
        return "-"
    return (f"목표 {failure['target_bias']} V, 마지막 수렴 {failure['last_converged_bias']} V, "
            f"마지막 스텝 {failure['last_step']} V, 시도 {failure['attempts']}회, 사유 {failure['reason']}")


def _sweep_step(sweep: dict) -> object:
    """간격 열. 구간 스윕(step이 null)은 구간 목록이다."""
    if sweep["step"] is None and sweep.get("segments"):
        return "; ".join(f'{s["from"]:.6g} → {s["to"]:.6g} ({s["step"]:.6g})' for s in sweep["segments"])
    return sweep["step"]


def _sweep_row(sweep: dict) -> str:
    """스윕 표 한 행. 읽기 항목(format.md "셀 읽기(read)")은 전극·격자 칸 대신 읽는 셀과 평가점 수,
    동작 시퀀스 항목은 셀·op 차례·체크포인트 수와 실패 사유(있으면 details)다."""
    kind, label = SWEEP_STATUS[sweep["status"]]
    bias = sweep.get("bias")
    fixed = "<small>고정 " + ", ".join(f"{_esc(c)} {v:.6g} V" for c, v in bias.items()) + "</small>" if bias else ""
    if "read" in sweep:
        n_points = sum(r["n_points"] for r in sweep["read"]["results"])
        cells = f'<td colspan="4">읽기 {_esc(", ".join(sweep["read"]["cells"]))} · 평가 {n_points}점{fixed}</td>'
        requested = "-"
        failure = (f"실패 셀 {', '.join(sweep['failure']['details']['cells'])}(셀 읽기 표)"
                   if sweep["failure"] and "details" in sweep["failure"] else _failure_text(sweep["failure"]))
    elif "sequence" in sweep:
        sequence = sweep["sequence"]
        ops = " → ".join(op["op"] for op in sequence["ops"])
        cells = (f'<td colspan="4">시퀀스 {_esc(sequence["cell"])} · {_esc(ops)} · '
                 f'체크포인트 {len(sequence["checkpoints"])}{fixed}</td>')
        requested, failure = "-", "-"
        if sweep["failure"]:
            details = sweep["failure"].get("details") or {}
            failure = ", ".join([f"사유 {sweep['failure']['reason']}", *(f"{k} {v}" for k, v in details.items())])
    else:
        cells = (f"<td>{_esc(sweep['contact'])}{fixed}</td><td>{_esc(sweep['from'])}</td><td>{_esc(sweep['to'])}</td>"
                 f"<td>{_esc(_sweep_step(sweep))}</td>")
        requested, failure = sweep["n_requested"], _failure_text(sweep["failure"])
    return (f'<tr class="{kind if kind == "fail" else ""}"><th scope="row">{_esc(sweep["name"])}</th>{cells}'
            f'<td class="num">{requested}</td><td class="num">{sweep["n_converged"]}</td>'
            f'<td>{_badge(kind, label)}</td><td>{_esc(failure)}</td></tr>')


def _parameter_rows(run: Run) -> str:
    rows = []
    for material, params in (run.meta.get("parameters") or {}).items():
        for name, p in params.items():
            rows.append(f'<tr><th scope="row">{_esc(material)}</th><td>{_esc(name)}</td>'
                        f'<td class="num">{_sci(float(p["value"]))}</td><td>{_esc(p["unit"])}</td>'
                        f'<td>{_esc(p["source"])}</td></tr>')
    return "\n".join(rows) or '<tr><td colspan="5">기록된 파라미터가 없다</td></tr>'


def _environment_rows(run: Run, verify: dict) -> str:
    meta = run.meta
    provenance = meta.get("provenance") or {}
    floors = verify.get("noise_floor") or {}
    pairs = [
        ("솔버", meta["solver"]),
        ("역할", meta["role"]),
        ("전류 계산", meta["current_method"]),
        ("차원", meta["dimension"]),
        ("온도 (K)", meta.get("temperature")),
        ("정밀도", meta.get("precision")),
        ("솔버 설정", meta.get("solver_settings")),
        ("생성 시각", provenance.get("created")),
        ("걸린 시간 (s)", provenance.get("wall_time_s")),
        ("호스트", provenance.get("host")),
        ("버전", provenance.get("versions")),
        ("엔진", provenance.get("engine")),
        (f"I_floor ({meta.get('units', {}).get('terminal_current', 'A/cm^2')})", {k: _sci(v) for k, v in floors.items()}),
        ("진단", verify.get("diagnostics")),
    ]
    return "\n".join(f'<tr><th scope="row">{_esc(k)}</th><td>{_esc(_inline(v))}</td></tr>' for k, v in pairs)


def _summary(run: Run, cards: list[dict]) -> tuple[str, str]:
    counts = {passed: sum(1 for c in cards if c["passed"] is passed) for passed in (True, None)}
    warnings = sum(1 for c in cards if c["passed"] is False and _is_warning(c))
    failed = sum(1 for c in cards if c["passed"] is False) - warnings  # "카드 실패"는 error 등급만 센다
    run_kind = "pass" if run.meta["status"] == "ok" else "fail"
    tiles = [
        (run_kind, {"ok": "완료", "failed": "실패"}.get(run.meta["status"], run.meta["status"]), "실행 상태"),
        ("pass" if counts[True] == len(cards) else "", f"{counts[True]} / {len(cards)}", "카드 통과"),
        ("fail" if failed else "", str(failed), "카드 실패"),
        *([("warn", str(warnings), "경고")] if any(_is_warning(c) for c in cards) else []),  # 경고 등급 카드가 있을 때만(0건도 보인다)
        ("", str(counts[None]), "해당 없음"),
    ]
    stats = "".join(f'<div class="stat {kind}"><b>{_esc(value)}</b><span>{label}</span></div>' for kind, value, label in tiles)
    return stats, f'{_esc(run.meta["solver"])} · {_esc(run.meta["role"])} · {run.meta["dimension"]}D'


def _summary_3d(run: Run, data: MosfetFigureData) -> str:
    """3D MOSFET 요약 줄에 붙이는 W와 z 층. 단면을 못 구했으면(사면체 메쉬가 아니다) W만 보인다."""
    text = f" · W = {run.device['W'] * UM_PER_CM:.4g} µm"
    section = data.section_z
    if section is not None:
        text += f" · z 노드 층 {section.n_layers}개 중 z = {section.value * UM_PER_CM:.4g} µm 층의 x–y 단면"
    return text


def _num(value: float | int | None) -> str:
    """표의 값. 0.01~1e5는 유효숫자 4자리 일반 표기, 그 밖은 지수 표기."""
    if value is None:
        return "-"
    return f"{value:.4g}" if value == 0 or 1e-2 <= abs(value) < 1e5 else f"{value:.3e}"


def _extraction_section(run: Run, data: MosfetFigureData, cards: list[dict]) -> str:
    """MOSFET "추출값" 표 절. 값은 extract.json과 verify.json S3-1·S3-2·S3-6 details에서 읽기만 한다(D-27)."""

    def details(card_id: str) -> dict:
        return next((c.get("details") or {} for c in cards if c["id"] == card_id), {})

    s1, s2, s6 = details("S3-1"), details("S3-2"), details("S3-6")
    device, extract = run.device, data.extract or {}
    if run.meta["dimension"] == 3:
        width_note = f"W = z 폭: 3D 전류는 {data.unit}"
    elif device.get("coordinates") == "cylindrical":
        width_note = f"W_eff = 2π·r(반도체 바깥면 둘레): 원통 전류는 한 바퀴 전체({data.unit})다"
    else:
        width_note = "W = 1 cm: 2D 전류는 폭 1 cm당(A/cm)이다"

    def get(key: str, field: str = "value") -> float | int | None:
        entry = data.entry(key)
        return None if entry is None else entry.get(field)

    def why(key: str) -> str:
        entry = ((extract.get("sweeps") or {}).get(data.sweep) or {}).get(key) if data.sweep else None
        return f"추출 실패: {entry['error']}" if entry and "error" in entry else ""

    mu_in, ref_ratio = s2.get("mu_in"), s2.get("mu_ratio_ref")
    rows = [
        ("V_th", get("vth"), "V", why("vth") or "정전류법, I_d = I_crit"),
        ("SS", get("ss"), "mV/dec", why("ss") or "I_d ∈ [1e-3, 1e-1] I_crit 구간 최소제곱"),
        ("μ_ext", get("mu_ext"), "cm²/(V·s)", why("mu_ext") or "V_g = V_th + 1 V 점(k*)의 g_m"),
        ("μ_ext/μ_in", s2.get("ratio"),
         "", f"μ_in = {_num(mu_in)}, 같은 격자 Pao–Sah 비 {_num(ref_ratio)}" if mu_in is not None else ""),
        ("SS_ref (Pao–Sah)", s1.get("ss_ref"), "mV/dec", "같은 추출을 Pao–Sah 전류에 적용(S3-1)"),
        ("SS 교과서 식", s1.get("ss_textbook"), "mV/dec", "해석식(S3-1)"),
        ("V_th,ref", s6.get("vth_ref"), "V", f"Pao–Sah 전류의 V_th(S3-6), testing 기준값 {_num(s6.get('vth_testing'))}"
         if s6.get("vth_testing") is not None else "Pao–Sah 전류의 V_th(S3-6)"),
        ("V_th(최대 g_m 외삽, 참고)", get("vth_max_gm"), "V", why("vth_max_gm") or "참고값"),
        ("L", device["L"], "cm", ""),
        ("t_ox", device["t_ox"], "cm", ""),
        ("W", device["W"], "cm", width_note),
        ("C_ox", device["C_ox"], "F/cm²", ""),
        ("I_crit", extract.get("i_crit"), data.unit, "1e-7 A × W/L"),
        ("SS 점 수", get("ss", "n_points"), "", ""),
        ("I_floor", extract.get("i_floor"), data.unit, ""),
    ]
    if data.sweep is None:
        rows.insert(0, ("선형 게이트 스윕", None, "", "없음: 추출·해석식 비교 대상이 아니다"))
    elif data.kstar_reason:  # k*가 기록되지 않았거나 닿지 못했다: 선형 그림에 V_th + 1 V 표식이 없는 까닭
        rows.insert(3, ("k*", None, "", f"점 없음: {data.kstar_reason}"))
    body = "\n".join(
        f'<tr><th scope="row">{_esc(label)}</th><td class="num">{_num(value)}</td><td>{_esc(unit)}</td><td>{_esc(note)}</td></tr>'
        for label, value, unit, note in rows)
    return (f'\n<section id="extraction">\n<h2>추출값</h2>\n<div style="overflow-x:auto">\n<table class="ext">\n'
            f"<thead><tr><th>항목</th><th>값</th><th>단위</th><th>비고</th></tr></thead>\n<tbody>\n{body}\n</tbody>\n"
            f"</table>\n</div>\n</section>")


def _at_cell(entry: dict | None) -> str:
    """셀 읽기 표의 V_read 칸: 전류, 닿지 못했으면 그 까닭(extract.json `reads` 셀의 `at` 항목), 항목에 없는 V_read는 -."""
    if entry is None:
        return "-"
    return _esc(entry["error"]) if "error" in entry else _sci(entry["i_drain"])


def _reads_section(run: Run, data: MosfetFigureData) -> str:
    """읽기 실행의 "셀 읽기" 표 절(셀마다 한 행). V_th는 extract.json `reads`, 상태·평가점 수는 run.json에서 읽는다.
    `reads`가 없으면(스윕 실행) 빈 문자열이다."""
    reads = (data.extract or {}).get("reads")
    if not reads:
        return ""
    rows = []
    at_biases = sorted({v for decl in run.meta["sweeps"] if decl["name"] in reads for v in decl["read"].get("at", ())})
    for decl in run.meta["sweeps"]:
        if decl["name"] not in reads:
            continue
        for result, cell in zip(decl["read"]["results"], reads[decl["name"]]["cells"], strict=True):
            kind, label = STATUS_LABEL[result["status"] == "ok"]
            vth = cell["vth"]
            note = "" if result["status"] == "ok" else f"<small>{_esc(result['status'])}</small>"
            by_bias = {a["bias"]: a for a in cell.get("at", ())}
            at_cells = "".join(
                f'<td class="num">{_at_cell(by_bias.get(v))}</td>' for v in at_biases)
            rows.append(
                f'<tr class="{kind if kind == "fail" else ""}"><th scope="row">{_esc(cell["cell"])}<small>{_esc(decl["name"])}</small></th>'
                f'<td class="num">{_sci(cell["i_crit"])}</td>'
                f'<td class="num">{_num(vth["value"]) if "error" not in vth else _esc(vth["error"])}</td>'
                f'<td class="num">{result["n_points"]}</td>{at_cells}<td>{_badge(kind, label)}{note}</td></tr>')
    body = "\n".join(rows)
    at_heads = "".join(f"<th>I_d @ {v:g} V ({_esc(data.unit)})</th>" for v in at_biases)
    return (f'\n<section id="reads">\n<h2>셀 읽기</h2>\n<div style="overflow-x:auto">\n<table class="wide">\n'
            f"<thead><tr><th>셀</th><th>I_crit ({_esc(data.unit)})</th><th>V_th (V)</th><th>평가점 수</th>{at_heads}<th>상태</th></tr></thead>\n"
            f"<tbody>\n{body}\n</tbody>\n</table>\n</div>\n</section>")


def _end_vth(ops: list[dict], checkpoints: list[dict], k: int) -> float | None:
    """op k 끝의 V_th: read op는 자기 체크포인트, 그 밖은 바로 뒤 read op의 체크포인트. 없거나 읽지 못했으면 None."""
    read = k if ops[k]["op"] == "read" else k + 1
    if read >= len(ops) or ops[read]["op"] != "read":
        return None
    return next((c["vth"].get("value") for c in checkpoints if c["op_index"] == read and c["t_op"] is None), None)


def _sequence_section(run: Run, data: MosfetFigureData) -> str:
    """동작 시퀀스 항목의 "동작 시퀀스" 절: V_th–log t·FN 그림 둘과 op별 표(끝 V_th·창·유지 손실). 값은 extract.json `sequences`와
    seq.csv에서 읽기만 한다. 시퀀스 항목이 없거나 extract.json에 `sequences`가 없으면 빈 문자열이다."""
    sequences = (data.extract or {}).get("sequences")
    if not sequences:
        return ""
    parts = []
    for decl in run.meta["sweeps"]:
        if "sequence" not in decl or decl["name"] not in sequences:
            continue
        sequence, seq = decl["sequence"], sequences[decl["name"]]
        ops, checkpoints = sequence["ops"], seq["checkpoints"]
        series = run.sequence_series(decl["name"])
        first = next((k for k, op in enumerate(ops) if op["op"] == "program"), None)
        rows = series["op_index"] == (-1 if first is None else first)
        figures = (vth_time_figure(ops, checkpoints, seq["vth0"]),
                   fn_figure(series["e_center"][rows], series["i_total"][rows], sequence["model"]["B"]))
        figure_html = "\n".join(_figure(svg, caption) for svg, caption in zip(figures, SEQUENCE_CAPTIONS, strict=True))
        last = {kind: max((k for k, op in enumerate(ops) if op["op"] == kind), default=None) for kind in ("program", "erase")}
        first_retain = next((k for k, op in enumerate(ops) if op["op"] == "retain"), None)
        body = []
        for k, op in enumerate(ops):
            window = seq["window"].get(op["op"]) if last.get(op["op"]) == k else None
            loss = seq["retention_loss_ratio"] if k == first_retain else None
            body.append(
                f'<tr><th scope="row">{k} {_esc(op["op"])}</th><td class="num">{_num(op.get("gate"))}</td>'
                f'<td class="num">{_num(op.get("t"))}</td><td class="num">{_num(_end_vth(ops, checkpoints, k))}</td>'
                f'<td class="num">{_num(window)}</td><td class="num">{_num(loss)}</td></tr>')
        parts.append(
            f'\n<section id="sequence">\n<h2>동작 시퀀스 {_esc(decl["name"])}</h2>\n<div class="figs">\n{figure_html}\n</div>\n'
            f'<div style="overflow-x:auto">\n<table class="wide">\n'
            f"<thead><tr><th>op</th><th>gate (V)</th><th>t (s)</th><th>끝 V_th (V)</th><th>창 (V)</th><th>유지 손실</th></tr></thead>\n"
            f"<tbody>\n{chr(10).join(body)}\n</tbody>\n</table>\n</div>\n</section>")
    return "".join(parts)


def build_report(run_dir: Path) -> Path:
    """run_dir/report.html을 쓰고 경로를 돌려준다. run_dir에 run.json과 verify.json이 있어야 한다."""
    run_dir = Path(run_dir)
    run = load_run(run_dir)
    verify = json.loads((run_dir / "verify.json").read_text(encoding="utf-8"))
    if verify.get("schema_version") != VERIFY_SCHEMA_VERSION:
        raise ValueError(f"{run_dir / 'verify.json'}: 지원하지 않는 schema_version {verify.get('schema_version')!r}"
                         f"(지원: {VERIFY_SCHEMA_VERSION})")
    cards = verify["cards"]
    if run.device["kind"] == "mosfet":
        data = MosfetFigureData.from_run(run)
        figures, captions = mosfet_figures(
            run.meta["dimension"], fixed_charge=any(r.fixed_charge is not None for r in run.mesh.regions.values()),
            cylindrical=run.device.get("coordinates") == "cylindrical")
        notes, css = data.notes, CSS + MOSFET_CSS
        extraction = _extraction_section(run, data, cards) + _reads_section(run, data) + _sequence_section(run, data)
        if any("sequence" in s for s in run.meta["sweeps"]):
            css += SEQUENCE_CSS
        if data.is_read:  # 곡선·k* 그림 대신 한 줄(단면 맵은 점 0 필드)
            kept = [(fig, caption) for fig, caption in zip(figures, captions, strict=True) if fig.__name__ not in CURVE_FIGURES]
            figures, captions = tuple(f for f, _ in kept), tuple(c for _, c in kept)
    else:
        data, figures, captions = FigureData.from_run(run), FIGURES, CAPTIONS
        notes, css, extraction = {}, CSS, ""
    stats, subtitle = _summary(run, cards)
    if run.device["kind"] == "mosfet" and run.meta["dimension"] == 3:
        subtitle += _esc(_summary_3d(run, data))
    figure_html = "\n".join(_figure(fig(data), caption, notes.get(fig.__name__, ""))
                            for fig, caption in zip(figures, captions, strict=True))
    if run.device["kind"] == "mosfet" and data.is_read:
        # 격자 한 줄 전체를 쓴다(인라인 스타일: 공용 CSS를 바꾸면 스윕 리포트 바이트가 바뀐다)
        figure_html = f'<p class="note" style="grid-column:1/-1">{_esc(READ_NO_CURVE)}</p>\n{figure_html}'
    page = PAGE.substitute(
        title=_esc(run.meta["name"]), css=css, subtitle=subtitle, stats=stats, extraction=extraction,
        cards="\n".join(_card_row(c) for c in cards),
        figures=figure_html,
        sweeps="\n".join(_sweep_row(s) for s in run.meta["sweeps"]),
        parameters=_parameter_rows(run),
        environment=_environment_rows(run, verify),
    )
    path = run_dir / "report.html"
    with path.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(page)
    return path
