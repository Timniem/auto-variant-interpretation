"""A finished analysis as one file for colleagues (jobs.py GET /jobs/{id}/share, POST /jobs/import): every tool
result the job holds, so the colleague sees it without running any tool again.

The file is a zip:
  analysis.json        the job: its results (curator evidence counted, as the sender saw them), each variant's
                       case, the scoring tools' results, the Toolbox runs (with their arguments) and the steps.
                       "Open shared analysis" in the app reads it back as a job in the history.
  index.html           the variants and their classes, linking to
  reports/*.html       each variant's report (services/report.py) and a page with every tool's result,
                       so the analysis can be read without the app.
  README.txt

Curator comments, evidence notes, a manual class's reason and the case's HPO terms can hold patient context, so
they are only written when asked for (as in the Variants export); the curator's criteria and manual class are
still counted, without their notes. The VCF is kept without its sample columns (genotypes) either way.
"""

import io
import json
import re
import time
import zipfile
from copy import deepcopy
from datetime import datetime, timezone
from html import escape
from typing import Any, Dict, List, Optional, Tuple

from services import report
from services.manual_evidence import OVERRIDE_PREFIX

FORMAT = "auto-variant-interpreter/analysis"
VERSION = 1
ANALYSIS = "analysis.json"
MAX_BYTES = 200 * 1024 * 1024
VCF_FIXED = 8  # CHROM .. INFO; FORMAT and the samples are left out
CURATOR_NOTE = "Added by a curator (note not shared)."


class ShareError(ValueError):
    """The file is not a shared analysis this version can read."""


def _date(ts: Optional[float]) -> str:
    return datetime.fromtimestamp(ts or time.time(), timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _strip_assessment(a: Dict[str, Any]) -> Dict[str, Any]:
    a = deepcopy(a)
    for c in a.get("criteria") or []:
        if c.get("manual"):
            c["rationale"], c["ref"] = CURATOR_NOTE, ""
    if a.get("override"):
        a["override"]["reason"] = ""
    a["notes"] = [f"{OVERRIDE_PREFIX} set to {a['classification']} by a curator; the evidence gives {a['override']['computed']}."
                  if str(n).startswith(OVERRIDE_PREFIX) and a.get("override") else n for n in a.get("notes") or []]
    return a


def strip_notes(result: Dict[str, Any]) -> Dict[str, Any]:
    """A result without the curator's comment, notes and manual class reason; their criteria and class stay counted."""
    out = {k: v for k, v in result.items() if k != "database"}
    if out.get("acmg"):
        out["acmg"] = _strip_assessment(out["acmg"])
    if out.get("acmg_by_framework"):
        out["acmg_by_framework"] = {fw: _strip_assessment(a) for fw, a in out["acmg_by_framework"].items()}
    return out


def _vcf_line(line: Any) -> Any:
    return "\t".join(line.split("\t")[:VCF_FIXED]) if isinstance(line, str) and line.count("\t") >= VCF_FIXED else line


def _vcf(vcf: Optional[Dict[str, Any]]) -> Optional[Dict[str, Any]]:
    """The VCF without its sample columns and sample header lines."""
    if not vcf:
        return vcf
    return {**vcf, "header": [h for h in vcf.get("header") or [] if not h.startswith(("##SAMPLE", "##PEDIGREE"))],
            "columns": _vcf_line(vcf.get("columns")), "records": [_vcf_line(r) for r in vcf.get("records") or []]}


def _event(e: Dict[str, Any], final: Dict[str, Dict[str, Any]]) -> Dict[str, Any]:
    e = dict(e)
    if e.get("type") in ("variant_result", "variant_rescored") and e.get("variant_id") in final:
        e["result"] = final[e["variant_id"]]  # the result as exported, so replaying the steps shows it
    if isinstance(e.get("input"), str):
        e["input"] = _vcf_line(e["input"])
    return e


def bundle(job: Dict[str, Any], results: List[Dict[str, Any]], include_notes: bool = False) -> Dict[str, Any]:
    """The analysis.json of a job: `job` as the history saves it, `results` as the app shows them now."""
    results = [r if include_notes else strip_notes(r) for r in results]
    final = {(r.get("variant") or {}).get("variant_id"): r for r in results}
    cases = deepcopy(job.get("cases") or {})
    if not include_notes:
        for case in cases.values():
            case["hpo_terms"] = []
    return {
        "format": FORMAT, "version": VERSION, "exported_at": _date(None), "includes_notes": include_notes,
        "job": {k: job.get(k) for k in ("id", "kind", "chain", "input", "status", "created_at")},
        "results": results,
        "cases": cases,
        "prefetch": job.get("prefetch") or {},
        "tools": job.get("tools") or {},
        "events": [_event(e, final) for e in job.get("events") or []],
        "vcf": _vcf(job.get("vcf")),
        "shared": job.get("shared"),  # a shared analysis shared again keeps where it came from
    }


def read(raw: bytes) -> Dict[str, Any]:
    """The analysis in a shared zip (or its analysis.json on its own). ShareError when it is not one."""
    if len(raw) > MAX_BYTES:
        raise ShareError("the file is larger than 200 MB")
    text: Optional[bytes] = raw
    if raw[:2] == b"PK":
        try:
            with zipfile.ZipFile(io.BytesIO(raw)) as z:
                name = next((n for n in z.namelist() if n == ANALYSIS or n.endswith("/" + ANALYSIS)), None)
                if not name:
                    raise ShareError(f"the zip has no {ANALYSIS}; is it an analysis exported with Share?")
                if z.getinfo(name).file_size > MAX_BYTES:
                    raise ShareError("the analysis is larger than 200 MB")
                text = z.read(name)
        except zipfile.BadZipFile:
            raise ShareError("the file is not a readable zip")
    try:
        data = json.loads(text)
    except ValueError:
        raise ShareError("the file is neither a shared analysis zip nor its analysis.json")
    if not isinstance(data, dict) or data.get("format") != FORMAT:
        raise ShareError("the file is not an analysis exported with Share")
    if not isinstance(data.get("version"), int) or data["version"] > VERSION:
        raise ShareError("the analysis was exported by a newer version of the app; update the app to open it")
    if not isinstance(data.get("results"), list) or not data["results"]:
        raise ShareError("the analysis has no variant result")
    return data


def _slug(text: Any) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(text or "")).strip("_")[:80] or "variant"


def _name(result: Dict[str, Any]) -> str:
    ann, v = result.get("annotations") or {}, result.get("variant") or {}
    return _slug(f"{ann.get('gene') or 'variant'}_{v.get('variant_id')}")


def file_name(job: Dict[str, Any], results: List[Dict[str, Any]]) -> str:
    if job.get("kind") == "vcf":
        stem = re.sub(r"(\.vcf)?(\.gz)?$", "", job.get("input") or "", flags=re.I)
    else:
        stem = _name(results[0]) if results else job.get("input")
    return f"{_slug(stem)}.analysis.zip"


# The readable pages ----------------------------------------------------------------------------------------------

_e = report._e
_STYLE = """
:root { --bg:#fff; --fg:#18181b; --muted:#71717a; --line:#e4e4e7; --card:#fafafa; --accent:#2563eb; --mark:#ea580c; }
@media (prefers-color-scheme: dark) { :root { --bg:#0b0b0d; --fg:#f4f4f5; --muted:#a1a1aa; --line:#27272a; --card:#141417;
  --accent:#60a5fa; --mark:#fb923c; } }
* { box-sizing:border-box }
body { margin:0; background:var(--bg); color:var(--fg); font:14px/1.5 system-ui,-apple-system,Segoe UI,Roboto,sans-serif }
main { max-width:960px; margin:0 auto; padding:24px 16px 64px }
a { color:var(--accent) } h1 { font-size:22px; margin:0 0 4px } h2 { font-size:17px; margin:32px 0 8px; border-bottom:1px solid var(--line); padding-bottom:4px }
h3 { font-size:15px; margin:0 } .muted { color:var(--muted) } .small { font-size:12px }
section.tool { border:1px solid var(--line); border-radius:8px; background:var(--card); padding:12px; margin:10px 0 }
section.tool.failed h3 { color:var(--muted) }
.view { margin-top:12px } .view h4 { font-size:13px; margin:0 0 4px } .view .caption { font-size:12px; color:var(--muted) }
table { width:100%; border-collapse:collapse; font-size:13px } th, td { text-align:left; padding:4px 12px 4px 0; border-bottom:1px solid var(--line); vertical-align:top }
th { color:var(--muted); font-weight:500; font-size:12px; white-space:nowrap } .tablewrap { overflow-x:auto }
td.num { font:12px/1.5 ui-monospace,monospace } td.short { white-space:nowrap } td.long { min-width:16em; overflow-wrap:break-word }
.clamp { display:-webkit-box; -webkit-box-orient:vertical; -webkit-line-clamp:2; overflow:hidden }
.more { font-size:12px; color:var(--muted); text-decoration:underline; text-underline-offset:2px; background:none; border:0; padding:0; margin-top:2px; cursor:pointer }
.more:hover { color:var(--fg) }
@media print { .clamp { display:block; -webkit-line-clamp:none } .more { display:none } }
img { max-width:100% } iframe { width:100%; border:1px solid var(--line); border-radius:6px; background:#fff }
pre { font:12px/1.4 ui-monospace,monospace; overflow-x:auto; background:var(--bg); border:1px solid var(--line); border-radius:6px; padding:8px }
.hl { color:var(--mark); font-weight:700 }
.aln { overflow-x:auto } .aln table { font:12px/20px ui-monospace,monospace; width:100% } .aln td { border:0; padding:0 12px 0 0; white-space:nowrap }
.aln td.seq { width:100%; padding:0 } .aln .grid { display:grid } .aln .grid span { text-align:center }
.aln .ends { display:flex; justify-content:space-between } .aln .at { background:var(--line) } .aln .b { font-weight:700 }
.aln .mut { font-weight:700; text-decoration:underline } .aln .name { font-family:system-ui,sans-serif } .aln .ruler, .aln .pct { color:var(--muted) }
.aa-h { color:#2563eb } .aa-p { color:#059669 } .aa-a { color:#c026d3 } .aa-b { color:#dc2626 } .aa-s { color:#d97706 }
@media (prefers-color-scheme: dark) { .aa-h { color:#60a5fa } .aa-p { color:#34d399 } .aa-a { color:#e879f9 } .aa-b { color:#f87171 } .aa-s { color:#fbbf24 } } .args { font-family:ui-monospace,monospace; font-size:12px; color:var(--muted) }
footer { margin-top:40px; font-size:12px; color:var(--muted) }
"""


def _page(title: str, body: str) -> str:
    return (f'<!doctype html>\n<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">'
            f"<title>{_e(title)}</title><style>{_STYLE}</style></head><body><main>{body}"
            f"<script>{_SCRIPT}</script>"
            "<footer>Exported from the auto variant interpreter (research prototype). Open the zip with “Open shared analysis” "
            "in the app to see every view interactively.</footer></main></body></html>")


# Laid out as the app's Toolbox tables (frontend Views.tsx TableView): the first column as text, the others in a small
# monospace; short values on one line, and long text (e.g. SAE feature descriptions) clamped to two lines with
# "Show more", so it does not squeeze the other columns.
LONG = 110
SHORT = 24
_SCRIPT = r"""document.querySelectorAll('button.more').forEach(b => b.addEventListener('click', () => {
  const t = b.previousElementSibling; const open = t.classList.toggle('clamp');
  b.textContent = open ? 'Show more' : 'Show less'; }));
const AA = {}; [['AVLIMFWC', 'h'], ['STNQ', 'p'], ['DE', 'a'], ['KRH', 'b'], ['GPY', 's']].forEach(([s, c]) => [...s].forEach(a => AA[a] = 'aa-' + c));
const esc = t => t.replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
function drawAln(box) {
  const d = JSON.parse(box.dataset.aln), ref = d.rows[0].seq, total = ref.length, markAt = d.mark - d.start;
  box.innerHTML = '<table><tbody><tr><td class="name"></td><td class="pct"></td><td class="seq"></td></tr></tbody></table>';
  const names = box.querySelector('.name'); names.textContent = d.rows.reduce((a, r) => r.name.length > a.length ? r.name : a, '');
  const width = box.querySelector('td.seq').getBoundingClientRect().width - 40;
  const fit = Math.max(11, Math.floor(width / 13.2));
  const from = Math.max(0, Math.min(markAt - Math.floor(fit / 2), total - fit)), to = Math.min(total, from + fit), col = markAt - from;
  const grid = `style="grid-template-columns:repeat(${to - from}, minmax(1.1em, 1fr))"`;
  const r0 = ref.slice(from, to);
  let ruler = '';
  for (let i = 0; i < to - from; i++) { const n = d.start + from + i;
    ruler += `<span class="${i === col ? 'at b' : ''}">${i === col ? '▼' : n % 10 === 0 ? '|' : n % 5 === 0 ? '·' : ''}</span>`; }
  let html = `<tr class="ruler"><td></td><td></td><td class="seq"><div class="grid" ${grid}>${ruler}</div></td></tr>`;
  d.rows.forEach((row, r) => {
    const cells = [...row.seq.slice(from, to)].map((aa, i) => {
      const at = i === col, mut = r > 0 && at && aa === d.mutant, same = r === 0 || aa === r0[i];
      return `<span class="${at ? 'at ' : ''}${mut ? 'mut' : (AA[aa] || 'pct') + (same ? '' : ' b')}">${esc(aa)}</span>`; }).join('');
    html += `<tr><td class="name">${esc(row.name)}</td><td class="pct">${esc(row.identity)}</td><td class="seq"><div class="grid" ${grid}>${cells}</div></td></tr>`;
  });
  html += `<tr class="ruler"><td></td><td></td><td class="seq"><div class="ends"><span>${d.start + from}</span><span>${d.start + to - 1}</span></div></td></tr>`;
  box.innerHTML = `<table><tbody>${html}</tbody></table>`;
}
const alns = document.querySelectorAll('.aln[data-aln]');
alns.forEach(drawAln);
let resized; addEventListener('resize', () => { clearTimeout(resized); resized = setTimeout(() => alns.forEach(drawAln), 100); });"""


def _cell(value: Any, first: bool) -> str:
    text = "–" if value is None else str(value)
    if len(text) > LONG:
        return f'<td class="long"><div class="clamp">{_e(text)}</div><button type="button" class="more">Show more</button></td>'
    classes = " ".join(c for c in ("" if first else "num", "short" if len(text) <= SHORT else "") if c)
    return f'<td class="{classes}">{_e(text)}</td>' if classes else f"<td>{_e(text)}</td>"


def _table(columns: List[Any], rows: List[List[Any]]) -> str:
    head = "".join(f"<th>{_e(c)}</th>" for c in columns)
    body = "".join("<tr>" + "".join(_cell(c, j == 0) for j, c in enumerate(r)) + "</tr>" for r in rows)
    return f'<div class="tablewrap"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


def _alignment(d: Dict[str, Any]) -> str:
    """As the app draws it (frontend Views.tsx AlignmentView): the first row is the reference (human, or the native
    sequence), residues that differ from it in bold, the variant's column shaded and the mutant residue underlined,
    and as many columns as fit the card, centred on the variant (the script below sizes the window)."""
    rows = [r for r in d.get("rows") or [] if r.get("seq")]
    if not rows:
        return '<p class="small muted">No sequences.</p>'
    start, mark = int(d.get("start") or 1), d.get("mark")
    spec = {"start": start, "mark": mark if isinstance(mark, int) else start, "mutant": d.get("mutant") or "",
            "rows": [{"name": str(r.get("name") or ""), "seq": str(r["seq"]),
                      "identity": "" if i == 0 or r.get("identity") is None else f"{r['identity']}%"} for i, r in enumerate(rows)]}
    # Without the script: the sequences as text, scrolling sideways.
    fallback = "\n".join(f"{_e(r['name'])}  {_e(r['identity'])}  {_e(r['seq'])}" for r in spec["rows"])
    return (f'<div class="aln" data-aln="{escape(json.dumps(spec), quote=True)}"><pre>{fallback}</pre></div>')


def _view(view: Dict[str, Any]) -> str:
    kind, data = view.get("kind"), view.get("data") or {}
    if kind == "table":
        inner = _table(data.get("columns") or [], data.get("rows") or [])
    elif kind == "image" and data.get("base64"):
        inner = f'<img alt="{_e(view.get("title"))}" src="data:{_e(data.get("mime") or "image/png")};base64,{_e(data["base64"])}">'
    elif kind == "html" and data.get("html"):
        inner = (f'<iframe sandbox="allow-scripts" loading="lazy" style="height:{int(data.get("height") or 420)}px" '
                 f'title="{_e(view.get("title"))}" srcdoc="{escape(data["html"], quote=True)}"></iframe>')
    elif kind == "bars":
        inner = _table(["", data.get("y_label") or "value"],
                       [[("▶ " if i.get("highlight") or i.get("role") == "variant" else "") + str(i.get("label")), i.get("value")]
                        for i in data.get("items") or []])
    elif kind == "alignment":
        inner = _alignment(data)
    elif kind == "track":
        inner = _table(["Track", "Feature", "From", "To"], [[t.get("label"), f.get("name"), f.get("start"), f.get("end")]
                                                           for t in data.get("tracks") or [] for f in t.get("features") or []])
    else:  # charts, genome tracks, lollipops: drawn by the app
        inner = '<p class="small muted">A plot; open the analysis in the app to see it.</p>'
    caption = f'<p class="caption">{_e(view.get("caption"))}</p>' if view.get("caption") else ""
    return f'<div class="view"><h4>{_e(view.get("title"))}</h4>{inner}{caption}</div>'


def _tool(name: str, result: Dict[str, Any], args: Optional[Dict[str, Any]] = None) -> str:
    label = f"<h3>{_e(name.replace('_', ' '))}</h3>" + (f'<div class="args">{_e(json.dumps(args))}</div>' if args else "")
    if not result.get("ok"):
        return f'<section class="tool failed">{label}<p class="small">Failed: {_e(result.get("error"))}</p></section>'
    parts = []
    for ev in result.get("evidence") or []:
        meta = " · ".join(x for x in (ev.get("version"), ev.get("accessed") and f"accessed {report._date(ev.get('accessed'))}") if x)
        parts.append(f"<p>{_e(ev.get('summary'))}</p>" + (f'<p class="small muted">{_e(meta)}</p>' if meta else ""))
        if ev.get("scores"):
            parts.append(_table(["Measure", "Value", "Direction", "Threshold"],
                                [[f"{s.get('tool')}: {s.get('name')}", s.get("display"), s.get("direction") or "", s.get("threshold") or ""]
                                 for s in ev["scores"]]))
        parts.extend(_view(v) for v in ev.get("views") or [])
        links = [report._link(link, link.split("/")[2] if "//" in link else link) for link in ev.get("links") or []]
        if links:
            parts.append(f'<p class="small">{" · ".join(links)}</p>')
    return f'<section class="tool">{label}{"".join(parts)}</section>'


def _toolbox_runs(tools: Dict[str, Any], variant_id: str) -> List[Tuple[str, Dict[str, Any], Dict[str, Any]]]:
    runs = []
    for key, result in tools.items():
        vid, _, rest = key.partition("|")
        name, _, args = rest.partition("|")
        if vid == variant_id:
            try:
                runs.append((name, json.loads(args or "{}"), result))
            except ValueError:
                runs.append((name, {}, result))
    return runs


def tools_page(result: Dict[str, Any], prefetch: Dict[str, Any], tools: Dict[str, Any]) -> str:
    vid = (result.get("variant") or {}).get("variant_id")
    ann = result.get("annotations") or {}
    title = f"{ann.get('gene') or 'Variant'} {(ann.get('hgvsc') or '').split(':', 1)[-1] or vid} tool results"
    scoring = "".join(_tool(name, r) for name, r in prefetch.items())
    # Toolbox runs with default arguments repeat a scoring tool's result; those are shown once, above.
    toolbox = "".join(_tool(name, r, args) for name, args, r in _toolbox_runs(tools, vid) if args or name not in prefetch)
    body = (f"<h1>{_e(title)}</h1><p class='muted'>{_e(vid)} · <a href='{_e(_name(result))}_report.html'>Report</a> · "
            f"<a href='../index.html'>All variants</a></p>"
            f"<h2>Scoring tools</h2>{scoring or '<p class=muted>None.</p>'}"
            f"<h2>Toolbox</h2>{toolbox or '<p class=muted>No Toolbox analysis was run.</p>'}")
    return _page(title, body)


def _index(data: Dict[str, Any]) -> str:
    job = data.get("job") or {}
    rows = []
    for r in data["results"]:
        v, ann, acmg = r.get("variant") or {}, r.get("annotations") or {}, r.get("acmg") or {}
        n = _name(r)
        rows.append(f"<tr><td>{_e(ann.get('gene'))}</td><td>{_e(v.get('build_variant_id') or v.get('variant_id'))}</td>"
                    f"<td>{_e((ann.get('hgvsc') or '').split(':', 1)[-1])} {_e((ann.get('hgvsp') or '').split(':', 1)[-1])}</td>"
                    f"<td>{_e(acmg.get('classification'))}</td>"
                    f"<td><a href='reports/{_e(n)}_report.html'>report</a> · <a href='reports/{_e(n)}_tools.html'>tool results</a></td></tr>")
    notes = "with curator notes" if data.get("includes_notes") else "without curator notes"
    body = (f"<h1>{_e(job.get('input') or 'Shared analysis')}</h1>"
            f"<p class='muted'>Analysed {_e(_date(job.get('created_at')))[:10]} · exported {_e(data['exported_at'])[:10]} · {notes}</p>"
            "<div class='tablewrap'><table><thead><tr><th>Gene</th><th>Variant</th><th>HGVS</th><th>Class</th><th></th></tr></thead>"
            f"<tbody>{''.join(rows)}</tbody></table></div>")
    return _page(job.get("input") or "Shared analysis", body)


README = """Shared analysis from the auto variant interpreter
==================================================

Open index.html in a browser to read it: each variant's report (classification, criteria, sources, papers,
scores) and every tool's result.

To see it in the app as it was analysed, with the Toolbox views: click "Open shared analysis" in the sidebar
and pick this zip. Nothing is run again and your variant database is not changed.

analysis.json holds everything the app needs ({notes}).
"""


def package(data: Dict[str, Any]) -> bytes:
    """The zip: analysis.json, README.txt, index.html and the readable pages of each variant."""
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr(ANALYSIS, json.dumps(data, default=str, ensure_ascii=False))
        z.writestr("README.txt", README.format(notes="curator notes included" if data.get("includes_notes") else
                                               "curator notes and HPO terms left out"))
        z.writestr("index.html", _index(data))
        job = data.get("job") or {}
        for r in data["results"]:
            vid, n = (r.get("variant") or {}).get("variant_id"), _name(r)
            z.writestr(f"reports/{n}_report.html", report.render(r, job))
            z.writestr(f"reports/{n}_tools.html", tools_page(r, (data.get("prefetch") or {}).get(vid) or {}, data.get("tools") or {}))
    return buffer.getvalue()
