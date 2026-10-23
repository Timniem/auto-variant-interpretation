"""A standalone, interactive HTML report for one interpreted variant.

One file with its styles and script inline, so it can be saved, mailed or
archived. It shows the classification under each rule set (tabs), every
criterion with its rationale and its sources (link, data release and when it
was accessed), the literature, the predictor scores and a table of all sources
that can be filtered and downloaded as CSV. "Print / PDF" uses the browser's
print dialog; the print styles open every section and drop the controls.
"""

import json
from datetime import datetime, timezone
from html import escape
from typing import Any, Dict, Iterable, List, Optional

from services.acmg_rules import FRAMEWORKS, SOURCE_NAMES

STRENGTH = {"supporting": "Supporting", "moderate": "Moderate", "strong": "Strong", "very_strong": "Very strong",
            "stand_alone": "Stand-alone"}
CLASS_TONE = {"pathogenic": "path", "likely pathogenic": "lpath", "uncertain significance": "vus",
              "likely benign": "lben", "benign": "ben"}


def _e(value: Any) -> str:
    return escape("" if value is None else str(value))


def _url(value: Any) -> Optional[str]:
    text = str(value or "")
    return text if text.startswith(("https://", "http://")) else None


def _link(url: Any, text: Any) -> str:
    safe = _url(url)
    return f'<a href="{escape(safe)}" target="_blank" rel="noopener">{_e(text)}</a>' if safe else _e(text)


def _date(value: Any) -> str:
    """"2026-10-09 14:35 UTC" from an ISO timestamp; the text itself when it is not one."""
    if not value:
        return ""
    try:
        return datetime.fromisoformat(str(value).replace("Z", "+00:00")).strftime("%Y-%m-%d %H:%M UTC")
    except ValueError:
        return str(value)


def _tone(classification: Any) -> str:
    return CLASS_TONE.get(str(classification or "").lower(), "vus")


def _source_chip(s: Dict[str, Any]) -> str:
    meta = " · ".join(x for x in (s.get("version"), _date(s.get("accessed")) and f"accessed {_date(s.get('accessed'))}") if x)
    title = f' title="{_e(s.get("title"))}"' if s.get("title") else ""
    return (f'<li class="src"{title}>{_link(s.get("url"), s.get("name") or "source")}'
            + (f'<span class="meta">{_e(meta)}</span>' if meta else "") + "</li>")


def all_sources(result: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Every source behind the result, once: each criterion's sources, then each tool that ran."""
    seen, out = set(), []

    def add(s: Dict[str, Any], used_for: str) -> None:
        key = (s.get("name"), s.get("url"))
        if key in seen:
            for row in out:
                if (row["name"], row["url"]) == key and used_for not in row["used_for"]:
                    row["used_for"].append(used_for)
            return
        seen.add(key)
        out.append({"name": s.get("name") or "", "url": _url(s.get("url")), "version": s.get("version") or "",
                    "accessed": s.get("accessed") or "", "used_for": [used_for]})

    for fw in FRAMEWORKS:
        acmg = (result.get("acmg_by_framework") or {}).get(fw) or {}
        for c in acmg.get("criteria") or []:
            for s in c.get("sources") or []:
                add(s, c["code"])
    clinvar = (result.get("acmg") or {}).get("clinvar") or {}
    if clinvar.get("source"):
        add(clinvar["source"], "ClinVar classification")
    for call in (result.get("acmg") or {}).get("lovd") or []:
        if call.get("source"):
            add(call["source"], "LOVD classification")
    tools = set()
    for ev in result.get("evidence") or []:
        name = SOURCE_NAMES.get(ev.get("source"), ev.get("source"))
        if ev.get("data", {}).get("pmid") or ev.get("source") in tools:
            continue  # one row per tool; papers are listed through the criteria and the literature section
        tools.add(ev.get("source"))
        if any(row["name"] == name for row in out):
            continue  # already listed through a criterion
        add({"name": name, "url": (ev.get("links") or [None])[0], "version": ev.get("version"),
             "accessed": ev.get("accessed")}, "tool result")
    return out


def _lovd(calls: List[Dict[str, Any]]) -> str:
    """LOVD's entries for this variant: each entry's clinical classification and effect, with who submitted it."""
    if not calls:
        return ""
    out = []
    for call in calls:
        classes = ", ".join(f"{_e(x.get('label'))} ×{int(x.get('count') or 0)}"
                            + (f" ({_e(', '.join(x.get('methods') or []))})" if x.get("methods") else "")
                            for x in call.get("classifications") or [])
        classes = classes or '<span class="muted">clinical classification on the LOVD website (not in its API)</span>' 
        effects = ", ".join(f"{_e(x.get('label'))} ({_e(x.get('short'))}) ×{int(x.get('count') or 0)}" for x in call.get("concluded") or [])

        def cls(r: Dict[str, Any]) -> str:
            c = r.get("classification") or {}
            return _e(" ".join(x for x in (c.get("label"), f"({c['note']})" if c.get("note") else "") if x))

        rows = "".join(
            f"<tr><td>{_link(r.get('url'), r.get('id') or 'entry')}</td><td>{_e(', '.join(r.get('dna') or []))}</td>"
            f"<td>{cls(r)}</td><td>{_e((r.get('classification') or {}).get('method'))}</td>"
            f"<td>{_e(', '.join(x.get('short') or x.get('label') or '' for x in r.get('concluded') or []))}</td>"
            f"<td>{_e(', '.join(x.get('short') or x.get('label') or '' for x in r.get('reported') or []))}</td>"
            f"<td>{_e(r.get('times_reported'))}</td><td>{_e(', '.join(r.get('owned_by') or []))}</td>"
            f"<td>{_e((r.get('created') or '')[:10])}</td></tr>" for r in call.get("records") or [])
        src = call.get("source") or {}
        conflict = ' · <span class="agree-differs">conflicting</span>' if call.get("consensus") == "conflicting" else ""
        out.append(f'<p><b>{_link(src.get("url"), call.get("instance") or "LOVD")}:</b> {classes}{conflict}<br>'
                   f'<span class="muted small">{int(call.get("entries") or 0)} entr{"y" if call.get("entries") == 1 else "ies"}, '
                   f'reported {int(call.get("times_reported") or 0)} time(s); concluded effect {effects or "none"}</span></p>'
                   f'<details><summary class="muted small">Entries</summary><div class="tablewrap"><table>'
                   f'<tr><th>Entry</th><th>DNA</th><th>Classification</th><th>Method</th><th>Effect concluded</th>'
                   f'<th>Effect reported</th><th>Times</th><th>Owner</th><th>Created</th></tr>'
                   f'{rows}</table></div></details>')
    return "".join(out)


def _criteria(acmg: Dict[str, Any]) -> str:
    rows = []
    for c in acmg.get("criteria") or []:
        sources = c.get("sources") or []
        src_html = (f'<ul class="srcs">{"".join(_source_chip(s) for s in sources)}</ul>' if sources
                    else '<p class="muted">No source recorded (scored before sources were tracked).</p>')
        departure = (f'<p class="dep"><b>Departs from the guideline:</b> {_e(c["departure"])}</p>'
                     if c.get("departure") else "")
        benign = c["code"].startswith("B")
        origin = " · ".join(x for x in (f"From {_e(c['source'])}" if c.get("source") else "", _e(c.get("ref"))) if x)
        rows.append(f"""
<details class="crit {'benign' if benign else 'patho'}" open>
  <summary><span class="code">{_e(c['code'])}</span><span class="strength">{_e(STRENGTH.get(c.get('strength'), c.get('strength') or ''))}</span>
    <span class="why">{_e(c.get('rationale'))}</span></summary>
  <div class="body">
    {f'<p class="muted">{origin}</p>' if origin else ''}{departure}
    <h4>Sources</h4>{src_html}
  </div>
</details>""")
    return "".join(rows) or '<p class="muted">No criteria met.</p>'


def _framework_panel(fw: str, acmg: Dict[str, Any], active: bool) -> str:
    notes = "".join(f"<li>{_e(n)}</li>" for n in acmg.get("notes") or [])
    points = acmg.get("points")
    return f"""
<section class="panel" data-fw="{_e(fw)}" {'' if active else 'hidden'}>
  <div class="verdict tone-{_tone(acmg.get('classification'))}">
    <span class="cls">{_e(acmg.get('classification') or 'Not classified')}</span>
    <span class="muted">{_e(FRAMEWORKS.get(fw, fw))}{f' · {points:g} points' if isinstance(points, (int, float)) else ''}{
        f' · expert-panel class in ClinVar; rules alone: {_e(acmg.get("rules_classification"))}' if acmg.get("classified_by") == "clinvar_expert" else ''}</span>
  </div>
  <div class="toolbar"><button type="button" data-toggle>Collapse all</button></div>
  {_criteria(acmg)}
  {f'<h3>Notes</h3><ul class="notes">{notes}</ul>' if notes else ''}
  <p class="muted small">{_e(acmg.get('rationale'))}</p>
</section>"""


def _queries(queries: Iterable[Dict[str, Any]]) -> str:
    rows = []
    for q in queries:
        translation = q.get("translation")
        expanded = f'<div class="muted small">searched as: {_e(translation)}</div>' if translation and translation != q.get("query") else ""
        label = "LitVar2 variant" if q.get("source") == "LitVar2" else f"{_e(q.get('source') or 'PubMed')} query"
        note = f", {_e(q['note'])}" if q.get("note") else ""
        rows.append(f"<li>{label}: {_link(q.get('link'), q.get('query'))} ({_e(q.get('count'))} papers{note}){expanded}</li>")
    return f'<ul class="small">{"".join(rows)}</ul>' if rows else ""


def _literature(papers: Iterable[Dict[str, Any]]) -> str:
    rows = []
    for p in papers:
        title = p.get("title") or f"PMID {p.get('pmid')}"
        cite = ", ".join(_e(x) for x in (p.get("journal"), p.get("year")) if x)
        rows.append(f"""<li><div>{_link(p.get('link'), title)}</div>
  <div class="muted small">PMID {_e(p.get('pmid'))}{' · ' + cite if cite else ''}
  {(' · accessed ' + _e(_date(p.get('accessed')))) if p.get('accessed') else ''}</div></li>""")
    return f'<ol class="papers">{"".join(rows)}</ol>' if rows else '<p class="muted">No papers found.</p>'


def _scores(scores: Iterable[Dict[str, Any]]) -> str:
    rows = "".join(f"<tr><td>{_e(s.get('tool'))}</td><td>{_e(s.get('name'))}</td><td>{_e(s.get('display'))}</td>"
                   f"<td>{_e(s.get('direction') or '')}</td><td>{_e(s.get('threshold') or '')}</td></tr>" for s in scores)
    return (f'<table><thead><tr><th>Tool</th><th>Measure</th><th>Value</th><th>Points</th><th>Threshold</th></tr></thead>'
            f'<tbody>{rows}</tbody></table>') if rows else '<p class="muted">No scores.</p>'


def _sources_table(sources: List[Dict[str, Any]]) -> str:
    rows = "".join(
        f"<tr><td>{_link(s['url'], s['name'])}</td><td>{_e(s['version']) or '<span class=muted>not reported</span>'}</td><td>{_e(_date(s['accessed']))}</td>"
        f"<td>{_e(', '.join(s['used_for']))}</td></tr>" for s in sources)
    return (f'<table id="sources"><thead><tr><th>Source</th><th>Release</th><th>Accessed</th><th>Used for</th></tr></thead>'
            f'<tbody>{rows}</tbody></table>')


def render(result: Dict[str, Any], job: Optional[Dict[str, Any]] = None, rule_set: Optional[str] = None) -> str:
    v = result.get("variant") or {}
    ann = result.get("annotations") or {}
    by_fw = result.get("acmg_by_framework") or {}
    if not by_fw and result.get("acmg"):
        by_fw = {(result["acmg"].get("framework") or "clingen"): result["acmg"]}
    active = rule_set if rule_set in by_fw else next(iter(by_fw), "clingen")
    gene = ann.get("gene") or "Intergenic"
    hgvs = " ".join(_e(x.split(":", 1)[-1]) for x in (ann.get("hgvsc"), ann.get("hgvsp")) if x)
    variant_id = f"{v.get('chrom')}-{v.get('pos')}-{v.get('ref')}-{v.get('alt')}"
    transcript = " / ".join(x for x in (ann.get("mane_select") or ann.get("mane_plus_clinical"), ann.get("transcript")) if x)
    basis = ann.get("transcript_basis")
    mane = ann.get("mane") or {}
    mane_html = ""
    if mane.get("transcript"):  # the interpretation is on another transcript than MANE Select
        mane_hgvs = " ".join(_e(x.split(":", 1)[-1]) for x in (mane.get("hgvsc"), mane.get("hgvsp")) if x)
        mane_html = (f"\n  <dt>MANE Select</dt><dd>{_e(' / '.join(x for x in (mane.get('refseq'), mane['transcript']) if x))}"
                     f"{(' · ' + mane_hgvs) if mane_hgvs else ''}"
                     f" · {_e(', '.join(mane.get('consequence') or ['no consequence']).replace('_', ' '))}</dd>")
    clinvar = (result.get("acmg") or {}).get("clinvar") or {}
    sources = all_sources(result)
    generated = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    tabs = "".join(f'<button type="button" role="tab" data-fw="{_e(fw)}" aria-selected="{str(fw == active).lower()}">'
                   f'{_e(FRAMEWORKS.get(fw, fw))}<span class="pill tone-{_tone(a.get("classification"))}">'
                   f'{_e(a.get("classification"))}</span></button>' for fw, a in by_fw.items())
    panels = "".join(_framework_panel(fw, a, fw == active) for fw, a in by_fw.items())
    failed = result.get("failed_tools") or []
    failed_html = ("<div class=\"warn\"><b>Tools that failed</b> (their evidence is missing from the criteria): "
                   + "; ".join(f"{_e(f.get('skill'))}: {_e(f.get('error'))}" for f in failed) + "</div>") if failed else ""
    clinvar_html = ""
    if clinvar.get("classification"):
        agreement = {"same": "agrees", "same_direction": "same direction", "differs": "differs"}.get(clinvar.get("agreement"), "")
        src = clinvar.get("source") or {}
        clinvar_html = (f'<p><b>ClinVar:</b> {_link(src.get("url"), clinvar.get("classification"))} '
                        f'({"★" * int(clinvar.get("stars") or 0) or "no stars"}, {_e(clinvar.get("review_status"))})'
                        + (f' · <span class="agree-{_e(clinvar.get("agreement"))}">{_e(agreement)}</span>' if agreement else "")
                        + "</p>")
    lovd_html = _lovd((result.get("acmg") or {}).get("lovd") or [])
    csv_rows = [["source", "url", "release", "accessed", "used_for"]] + [
        [s["name"], s["url"] or "", s["version"], s["accessed"], "; ".join(s["used_for"])] for s in sources]
    payload = json.dumps({"sources_csv": csv_rows, "result": result}, default=str).replace("<", "\\u003c")
    title = f"{gene} {ann.get('hgvsc', '').split(':', 1)[-1] or variant_id} report"

    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>{_e(title)}</title>
<style>
:root {{ --bg:#fff; --fg:#18181b; --muted:#71717a; --line:#e4e4e7; --card:#fafafa; --accent:#2563eb;
  --path:#b91c1c; --lpath:#ea580c; --vus:#a16207; --lben:#0d9488; --ben:#047857; --warn-bg:#fffbeb; --warn:#92400e; }}
@media (prefers-color-scheme: dark) {{ :root {{ --bg:#0b0b0d; --fg:#f4f4f5; --muted:#a1a1aa; --line:#27272a; --card:#141417;
  --accent:#60a5fa; --path:#f87171; --lpath:#fb923c; --vus:#facc15; --lben:#2dd4bf; --ben:#34d399; --warn-bg:#2a1f05; --warn:#fcd34d; }} }}
* {{ box-sizing:border-box }}
body {{ margin:0; background:var(--bg); color:var(--fg); font:14px/1.5 system-ui,-apple-system,Segoe UI,Roboto,sans-serif }}
main {{ max-width:960px; margin:0 auto; padding:24px 16px 64px }}
a {{ color:var(--accent) }}
h1 {{ font-size:22px; margin:0 }} h2 {{ font-size:17px; margin:32px 0 8px; border-bottom:1px solid var(--line); padding-bottom:4px }}
h3 {{ font-size:15px; margin:16px 0 4px }} h4 {{ font-size:12px; margin:8px 0 4px; text-transform:uppercase; letter-spacing:.04em; color:var(--muted) }}
.muted {{ color:var(--muted) }} .small {{ font-size:12px }}
header {{ display:grid; grid-template-columns:minmax(0,1fr) auto; gap:12px; align-items:start }}
.actions {{ display:flex; gap:8px; flex-wrap:wrap }}
button {{ font:inherit; font-size:13px; border:1px solid var(--line); background:var(--card); color:var(--fg); border-radius:6px; padding:4px 10px; cursor:pointer }}
button:hover {{ border-color:var(--muted) }}
dl {{ display:grid; grid-template-columns:max-content minmax(0,1fr); gap:2px 12px; margin:12px 0 }} dt {{ color:var(--muted) }} dd {{ margin:0; overflow-wrap:anywhere }}
[role=tablist] {{ display:flex; gap:6px; flex-wrap:wrap; margin:12px 0 }}
[role=tab] {{ display:flex; gap:8px; align-items:center }} [role=tab][aria-selected=true] {{ border-color:var(--fg); font-weight:600 }}
.pill {{ font-size:11px; border-radius:999px; padding:0 8px; border:1px solid currentColor }}
.tone-path {{ color:var(--path) }} .tone-lpath {{ color:var(--lpath) }} .tone-vus {{ color:var(--vus) }} .tone-lben {{ color:var(--lben) }} .tone-ben {{ color:var(--ben) }}
.verdict {{ display:flex; flex-wrap:wrap; gap:4px 12px; align-items:baseline; border-left:4px solid currentColor; padding:8px 12px; background:var(--card); border-radius:6px }}
.verdict .cls {{ font-size:18px; font-weight:700 }} .verdict .muted {{ color:var(--muted) }}
.toolbar {{ display:flex; justify-content:flex-end; margin:8px 0 }}
details.crit {{ border:1px solid var(--line); border-radius:8px; margin:6px 0; background:var(--card) }}
details.crit > summary {{ cursor:pointer; padding:8px 12px; display:grid; grid-template-columns:auto auto minmax(0,1fr); gap:10px; align-items:baseline; list-style:none }}
details.crit > summary::-webkit-details-marker {{ display:none }}
.code {{ font-weight:700; font-family:ui-monospace,monospace }} .patho .code {{ color:var(--path) }} .benign .code {{ color:var(--ben) }}
.strength {{ font-size:12px; color:var(--muted); white-space:nowrap }}
.crit .body {{ padding:0 12px 10px }}
.dep {{ color:var(--warn); font-size:13px }}
ul.srcs {{ list-style:none; padding:0; margin:0; display:flex; flex-direction:column; gap:2px }}
.src .meta {{ color:var(--muted); font-size:12px; margin-left:8px }}
.warn {{ background:var(--warn-bg); color:var(--warn); border-radius:6px; padding:8px 12px; margin:12px 0 }}
.agree-differs {{ color:var(--path); font-weight:600 }}
table {{ width:100%; border-collapse:collapse; font-size:13px }} th, td {{ text-align:left; padding:4px 8px; border-bottom:1px solid var(--line); vertical-align:top; overflow-wrap:break-word }}
th {{ color:var(--muted); font-weight:500 }}
.tablewrap {{ overflow-x:auto }}
input[type=search] {{ font:inherit; border:1px solid var(--line); background:var(--bg); color:var(--fg); border-radius:6px; padding:4px 8px; width:100%; max-width:320px; margin-bottom:8px }}
ol.papers li {{ margin-bottom:8px }}
footer {{ margin-top:40px; font-size:12px; color:var(--muted) }}
@media print {{
  .actions, .toolbar, [role=tablist], input[type=search] {{ display:none !important }}
  body {{ background:#fff; color:#000 }} main {{ max-width:none; padding:0 }}
  details.crit {{ break-inside:avoid }} a {{ color:#000 }}
  a[href^="http"]::after {{ content:" (" attr(href) ")"; font-size:10px; color:#555; overflow-wrap:anywhere }}
  section.panel[hidden] {{ display:none }}
}}
</style></head>
<body><main>
<header>
  <div>
    <h1>{_e(gene)} {hgvs or _e(variant_id)}</h1>
    <div class="muted">{_e(v.get('build'))} {_e(variant_id)}</div>
  </div>
  <div class="actions">
    <button type="button" id="print">Print / PDF</button>
    <button type="button" id="csv">Sources CSV</button>
    <button type="button" id="json">Result JSON</button>
  </div>
</header>
<dl>
  <dt>Input</dt><dd>{_e(v.get('input') or (job or {}).get('input'))}</dd>
  <dt>Transcript interpreted</dt><dd>{_e(transcript) or '<span class="muted">not reported</span>'}{(' · ' + _e(basis)) if basis else ''}</dd>{mane_html}
  <dt>Consequence</dt><dd>{_e(', '.join(ann.get('consequence') or []).replace('_', ' '))}</dd>
  <dt>Report generated</dt><dd>{generated}</dd>
</dl>
{clinvar_html}
{lovd_html}
{failed_html}

<h2>Classification and criteria</h2>
<div role="tablist">{tabs}</div>
{panels}

<h2>Literature</h2>
{_queries(result.get('literature_queries') or [])}
{_literature(result.get('literature') or [])}

<h2>Predictor scores</h2>
<div class="tablewrap">{_scores(result.get('scores') or [])}</div>

<h2>All sources</h2>
<p class="muted small">Every database and paper behind this result, with the data release where the source reports one and when it was accessed.</p>
<input type="search" id="filter" placeholder="Filter sources" aria-label="Filter sources">
<div class="tablewrap">{_sources_table(sources)}</div>

<footer>Generated by the auto variant interpreter (research prototype). Criteria come from fixed rules over public
databases and any evidence added by hand; review the evidence before clinical use.</footer>
</main>
<script type="application/json" id="data">{payload}</script>
<script>
(() => {{
  const data = JSON.parse(document.getElementById('data').textContent);
  const tabs = document.querySelectorAll('[role=tab]');
  tabs.forEach(t => t.addEventListener('click', () => {{
    tabs.forEach(x => x.setAttribute('aria-selected', String(x === t)));
    document.querySelectorAll('section.panel').forEach(p => p.hidden = p.dataset.fw !== t.dataset.fw);
  }}));
  document.querySelectorAll('[data-toggle]').forEach(b => b.addEventListener('click', () => {{
    const items = b.closest('section').querySelectorAll('details.crit');
    const open = b.textContent === 'Expand all';
    items.forEach(d => d.open = open);
    b.textContent = open ? 'Collapse all' : 'Expand all';
  }}));
  const save = (name, type, text) => {{
    const a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([text], {{ type }}));
    a.download = name; a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  }};
  const base = document.title.replace(/[^A-Za-z0-9._-]+/g, '_');
  document.getElementById('csv').addEventListener('click', () => save(base + '_sources.csv', 'text/csv',
    data.sources_csv.map(r => r.map(c => '"' + String(c ?? '').replace(/"/g, '""') + '"').join(',')).join('\\n')));
  document.getElementById('json').addEventListener('click', () => save(base + '.json', 'application/json',
    JSON.stringify(data.result, null, 2)));
  document.getElementById('print').addEventListener('click', () => window.print());
  let opened = [];
  window.addEventListener('beforeprint', () => {{
    opened = [...document.querySelectorAll('details.crit:not([open])')]; opened.forEach(d => d.open = true);
  }});
  window.addEventListener('afterprint', () => opened.forEach(d => d.open = false));
  document.getElementById('filter').addEventListener('input', e => {{
    const q = e.target.value.toLowerCase();
    document.querySelectorAll('#sources tbody tr').forEach(r => r.hidden = q && !r.textContent.toLowerCase().includes(q));
  }});
}})();
</script>
</body></html>"""
