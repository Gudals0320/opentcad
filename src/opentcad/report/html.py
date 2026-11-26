"""실행 디렉터리 하나에서 오프라인 단일 report.html을 만든다.

입력은 run.json 계열(load_run)과 verify.json뿐이다. 그림은 SVG를 base64 data URI <img>로 넣고, JS·외부 링크·외부 파일이 없다.
동적 문장은 모두 html.escape를 거친다. 카드 값은 유효숫자 4자리 지수 표기(.3e)다.
"""

from __future__ import annotations

import base64
import html
import json
from pathlib import Path
from string import Template

from opentcad.report.figures import FIGURES, FigureData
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
</section>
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


def _card_row(card: dict) -> str:
    kind, label = STATUS_LABEL[card["passed"]]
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
        f'<td>{_esc(card["title"])}</td><td>{_badge(kind, label)}{reason}</td>'
        f'<td class="num">{_sci(card["value"])}</td><td class="num">{_sci(card["limit"])} {_esc(card["unit"])}</td>'
        f'<td class="num">{floor}</td><td>{_esc(", ".join(notes)) if notes else "-"}</td></tr>')


def _figure(svg: bytes, alt_caption: tuple[str, str]) -> str:
    uri = "data:image/svg+xml;base64," + base64.b64encode(svg).decode("ascii")
    alt, caption = alt_caption
    return (f'<figure><img src="{uri}" width="{IMG_WIDTH}" height="{IMG_HEIGHT}" alt="{_esc(alt)}">'
            f"<figcaption>{_esc(caption)}</figcaption></figure>")


def _failure_text(failure: dict | None) -> str:
    if not failure:
        return "-"
    return (f"목표 {failure['target_bias']} V, 마지막 수렴 {failure['last_converged_bias']} V, "
            f"마지막 스텝 {failure['last_step']} V, 시도 {failure['attempts']}회, 사유 {failure['reason']}")


def _sweep_row(sweep: dict) -> str:
    kind, label = SWEEP_STATUS[sweep["status"]]
    cells = "".join(f"<td>{_esc(sweep[key])}</td>" for key in ("contact", "from", "to", "step"))
    return (f'<tr class="{kind if kind == "fail" else ""}"><th scope="row">{_esc(sweep["name"])}</th>{cells}'
            f'<td class="num">{sweep["n_requested"]}</td><td class="num">{sweep["n_converged"]}</td>'
            f'<td>{_badge(kind, label)}</td><td>{_esc(_failure_text(sweep["failure"]))}</td></tr>')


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
        ("I_floor (A/cm^2)", {k: _sci(v) for k, v in floors.items()}),
        ("진단", verify.get("diagnostics")),
    ]
    return "\n".join(f'<tr><th scope="row">{_esc(k)}</th><td>{_esc(_inline(v))}</td></tr>' for k, v in pairs)


def _summary(run: Run, cards: list[dict]) -> tuple[str, str]:
    counts = {passed: sum(1 for c in cards if c["passed"] is passed) for passed in (True, False, None)}
    run_kind = "pass" if run.meta["status"] == "ok" else "fail"
    tiles = [
        (run_kind, {"ok": "완료", "failed": "실패"}.get(run.meta["status"], run.meta["status"]), "실행 상태"),
        ("pass" if counts[True] == len(cards) else "", f"{counts[True]} / {len(cards)}", "카드 통과"),
        ("fail" if counts[False] else "", str(counts[False]), "카드 실패"),
        ("", str(counts[None]), "해당 없음"),
    ]
    stats = "".join(f'<div class="stat {kind}"><b>{_esc(value)}</b><span>{label}</span></div>' for kind, value, label in tiles)
    return stats, f'{_esc(run.meta["solver"])} · {_esc(run.meta["role"])} · {run.meta["dimension"]}D'


def build_report(run_dir: Path) -> Path:
    """run_dir/report.html을 쓰고 경로를 돌려준다. run_dir에 run.json과 verify.json이 있어야 한다."""
    run_dir = Path(run_dir)
    run = load_run(run_dir)
    verify = json.loads((run_dir / "verify.json").read_text(encoding="utf-8"))
    if verify.get("schema_version") != VERIFY_SCHEMA_VERSION:
        raise ValueError(f"{run_dir / 'verify.json'}: 지원하지 않는 schema_version {verify.get('schema_version')!r}"
                         f"(지원: {VERIFY_SCHEMA_VERSION})")
    cards = verify["cards"]
    data = FigureData.from_run(run)
    stats, subtitle = _summary(run, cards)
    page = PAGE.substitute(
        title=_esc(run.meta["name"]), css=CSS, subtitle=subtitle, stats=stats,
        cards="\n".join(_card_row(c) for c in cards),
        figures="\n".join(_figure(fig(data), caption) for fig, caption in zip(FIGURES, CAPTIONS, strict=True)),
        sweeps="\n".join(_sweep_row(s) for s in run.meta["sweeps"]),
        parameters=_parameter_rows(run),
        environment=_environment_rows(run, verify),
    )
    path = run_dir / "report.html"
    with path.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(page)
    return path
