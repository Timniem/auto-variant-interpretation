"""Submissions in LOVD: the Global Variome shared LOVD (databases.lovd.nl/shared).

Uses the LOVD2-style REST API every LOVD3 installation serves (src/api.php):

  GET {base}/api/rest.php/variants/{GENE}?search_position=g.{start}[_{end}]
      &position_match=exact|partial&show_variant_effect=1&format=application/json
  GET {base}/api/rest.php/variants/{GENE}?search_Variant/DNA=c.{...}&...

Each record is one submitted variant entry (vog.id) with its transcript and genomic
descriptions, how often it was reported (Times_reported), and the variant effect
the submitter reported and the curator concluded: "Affects function" (+),
"Probably affects function" (+?), "Effect unknown" (?), "Probably does not affect
function" (-?), "Does not affect function" (-) and "Not classified" (.).

The clinical classification of each entry (pathogenic, likely pathogenic, VUS,
likely benign, benign, with the method: ACMG, ENIGMA, curator, ...) lives in the
custom columns VariantOnGenome/ClinicalClassification and .../Method, which the
REST API does not return. It is read from LOVD's public variant listing instead,
the same table the website shows:

  GET {base}/variants/in_gene?search_geneid="GENE"&search_VariantOnTranscript/DNA="c.{...}"&page_size=1000

Its header cells name each column (data-fieldname) and each row's id starts with
the entry's vog.id, so the classifications join onto the REST API records. All of
it is shown next to the classification, like ClinVar's, and not counted.

The genomic position is searched on the instance's own build: the shared LOVD
runs on hg19 and also reports hg38 positions. So a variant is searched by its
position on each build known (GRCh37 when the input was lifted from it) and by
its c. description on the MANE transcript, and every hit is checked against the
variant before it counts as this variant.
"""

import re
from html.parser import HTMLParser
from typing import Any, Dict, List, Optional, Tuple
from urllib.parse import urlparse

import httpx

from .base import CaseContext, Score, Skill, SkillError, SkillResult

SHARED = "https://databases.lovd.nl/shared"
MAX_LISTED = 10

# LOVD's API effect names ($_SETT['var_effect_api']) with the descriptions and short codes LOVD shows.
EFFECTS = {
    "functionAffected": ("Affects function", "+", "pathogenic"),
    "functionProbablyAffected": ("Probably affects function", "+?", "pathogenic"),
    "unknown": ("Effect unknown", "?", "neutral"),
    "functionProbablyNotAffected": ("Probably does not affect function", "-?", "benign"),
    "functionNotAffected": ("Does not affect function", "-", "benign"),
    "notClassified": ("Not classified", ".", None),
}
# LOVD's ClinicalClassification values, as the five ACMG classes; anything else (association, drug response, ...) is kept as is.
CLASSES = {
    "pathogenic": ("Pathogenic", "pathogenic"), "likely pathogenic": ("Likely pathogenic", "pathogenic"),
    "vus": ("Uncertain significance", "neutral"), "uncertain significance": ("Uncertain significance", "neutral"),
    "likely benign": ("Likely benign", "benign"), "benign": ("Benign", "benign"),
}
NOT_CLASSIFIED = {"", "-", "na", "unclassified", "not classified"}
_GENOMIC = re.compile(r"^(?:chr)?([0-9XYM]+|MT):g\.(\d+)(?:_(\d+))?(.*)$")
_BUILD_KEY = {"hg19": "GRCh37", "hg38": "GRCh38", "GRCh37": "GRCh37", "GRCh38": "GRCh38"}


def instances() -> List[str]:
    """The LOVD searched: the Global Variome shared LOVD, the main LOVD3 installation (fixed on purpose)."""
    return [SHARED]


def instance_name(base: str) -> str:
    if base.rstrip("/") == SHARED:
        return "Global Variome shared LOVD"
    parsed = urlparse(base)
    return f"LOVD {parsed.netloc}{parsed.path}".rstrip("/")


def effect(name: str) -> Dict[str, Optional[str]]:
    description, short, direction = EFFECTS.get(name, (name, None, None))
    return {"code": name, "label": description, "short": short, "direction": direction}


def classification(raw: str, method: Optional[str] = None) -> Optional[Dict[str, Optional[str]]]:
    """{"raw", "label", "direction", "note", "method"} from e.g. "pathogenic (dominant)"; None when not classified."""
    raw = (raw or "").strip()
    if raw.lower() in NOT_CLASSIFIED:
        return None
    m = re.match(r"^(.*?)\s*\(([^)]*)\)$", raw)
    term, note = (m.group(1), m.group(2)) if m else (raw, None)
    label, direction = CLASSES.get(term.lower(), (term[:1].upper() + term[1:], None))
    method = (method or "").strip()
    return {"raw": raw, "label": label, "direction": direction,
            "note": {"!": "exception, see the entry"}.get(note or "", note), "method": None if method in ("", "-") else method}


class _ViewList(HTMLParser):
    """Rows of an LOVD view list (viewlistTable_...) as {fieldname: text}, with the row id under "_row_id"."""

    def __init__(self) -> None:
        super().__init__(convert_charrefs=True)
        self.fields: List[str] = []
        self.rows: List[Dict[str, str]] = []
        self._in_table = 0
        self._row: Optional[Dict[str, str]] = None
        self._cell: Optional[List[str]] = None
        self._col = 0

    def handle_starttag(self, tag: str, attrs: List[Tuple[str, Optional[str]]]) -> None:
        a = dict(attrs)
        if tag == "table" and (a.get("id") or "").startswith("viewlistTable_"):
            self._in_table += 1
        elif not self._in_table:
            return
        elif tag == "table":
            self._in_table += 1
        elif tag == "th" and a.get("data-fieldname"):
            self.fields.append(a["data-fieldname"] or "")
        elif tag == "tr" and "data" in (a.get("class") or "").split():
            self._row = {"_row_id": a.get("id") or "", "_href": a.get("data-href") or ""}
            self._col = 0
        elif tag == "td" and self._row is not None:
            self._cell = []

    def handle_endtag(self, tag: str) -> None:
        if not self._in_table:
            return
        if tag == "table":
            self._in_table -= 1
        elif tag == "td" and self._row is not None and self._cell is not None:
            if self._col < len(self.fields):
                self._row[self.fields[self._col]] = " ".join("".join(self._cell).split())
            self._col += 1
            self._cell = None
        elif tag == "tr" and self._row is not None:
            self.rows.append(self._row)
            self._row = None

    def handle_data(self, data: str) -> None:
        if self._cell is not None:
            self._cell.append(data)


def parse_view_list(html: str) -> Tuple[List[str], List[Dict[str, str]]]:
    """(column ids, rows) of the first LOVD view list in the page."""
    parser = _ViewList()
    parser.feed(html)
    return parser.fields, parser.rows


def _vog_id(value: Any) -> Optional[int]:
    m = re.match(r"\s*0*(\d+)", str(value or ""))
    return int(m.group(1)) if m else None


def _effects(values: Any) -> List[str]:
    if isinstance(values, str):
        values = values.split(";")
    return [v for v in (values or []) if v]


def _span(pos: int, ref: str, alt: str) -> Tuple[int, int, str]:
    """(start, end, kind) of a VCF-style allele in HGVS genomic positions."""
    if len(ref) == len(alt) == 1:
        return pos, pos, f"{ref}>{alt}"
    if len(ref) > 1 and len(alt) == 1 and ref[0] == alt[0]:
        return pos + 1, pos + len(ref) - 1, "del"
    if len(ref) == 1 and len(alt) > 1 and ref[0] == alt[0]:
        return pos, pos + 1, "ins"  # LOVD may call it a dup further along, so indels match by c. or by overlap
    return pos, pos + len(ref) - 1, "delins"


def _strip_version(acc: str) -> str:
    return acc.split(".")[0]


def _our_c(ann: Dict[str, Any]) -> Optional[Tuple[Optional[str], str]]:
    """(RefSeq accession without version or None, "c.5266dup") for this variant, from VEP."""
    hgvsc = ann.get("hgvsc") or ""
    if ":c." not in hgvsc:
        return None
    acc, c = hgvsc.split(":", 1)
    if acc.startswith(("NM_", "NR_")):
        return _strip_version(acc), c
    if ann.get("mane_select"):  # the MANE Ensembl and RefSeq transcripts are identical, so is the c.
        return _strip_version(ann["mane_select"]), c
    return None, c


def _record(base: str, raw: Dict[str, Any]) -> Dict[str, Any]:
    vot = raw.get("variants_on_transcripts") or {}
    dna = raw.get("Variant/DNA") or []
    if isinstance(dna, str):
        dna = [dna]
    reported, concluded = _effects(raw.get("effect_reported")), _effects(raw.get("effect_concluded"))
    try:
        times = int(raw.get("Times_reported") or 0)
    except (TypeError, ValueError):
        times = 0
    rid = str(raw.get("id") or "")
    return {
        "id": rid,
        "url": f"{base}/variants/{rid}" if rid else f"{base}/genes/{raw.get('symbol', '')}",
        "gene": raw.get("symbol"),
        "transcripts": {tx: (v or {}).get("DNA") for tx, v in vot.items()} if isinstance(vot, dict) else {},
        "dna": dna,
        "protein": [(v or {}).get("protein") for v in vot.values() if (v or {}).get("protein")] if isinstance(vot, dict) else [],
        "genomic": raw.get("variant_genomic") or {},
        "dbid": raw.get("Variant/DBID"),
        "times_reported": times,
        "reported": [effect(e) for e in reported],
        "concluded": [effect(e) for e in concluded],
        "classification": None,  # filled from the view list
        "owned_by": raw.get("owned_by") or [],
        "created": raw.get("created_date"),
        "edited": raw.get("edited_date"),
    }


def _match(record: Dict[str, Any], coords: Dict[str, Tuple[str, int, str, str]], c: Optional[Tuple[Optional[str], str]]) -> Optional[str]:
    """"exact", "position" or None for a record against this variant on every build we know."""
    if c:
        acc, want = c
        for tx, dna in record["transcripts"].items():
            if dna == want and (acc is None or _strip_version(tx) == acc):
                return "exact"
    overlap = False
    for key, text in (record["genomic"] or {}).items():
        build = _BUILD_KEY.get(key)
        m = _GENOMIC.match(str(text or ""))
        if not build or build not in coords or not m:
            continue
        chrom, pos, ref, alt = coords[build]
        if m.group(1).replace("MT", "M") != chrom.replace("MT", "M"):
            continue
        start, end, kind = _span(pos, ref, alt)
        r_start, r_end = int(m.group(2)), int(m.group(3) or m.group(2))
        if len(ref) == len(alt) == 1 and (r_start, r_end, m.group(4)) == (start, end, kind):
            return "exact"
        if kind in ("del", "delins") and (r_start, r_end) == (start, end) and m.group(4).startswith(kind):
            return "exact"
        if r_start <= end and r_end >= start:
            overlap = True
    return "position" if overlap else None


def tally(records: List[Dict[str, Any]], field: str) -> List[Dict[str, Any]]:
    """[{label, short, direction, count}]: how many entries give each effect in `field`, most first."""
    counts: Dict[str, Dict[str, Any]] = {}
    for r in records:
        for e in r[field]:
            row = counts.setdefault(e["code"], {**e, "count": 0})
            row["count"] += 1
    return sorted(counts.values(), key=lambda x: -x["count"])


def tally_classes(records: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """[{label, direction, methods, count}]: how many entries give each clinical classification, most first."""
    counts: Dict[str, Dict[str, Any]] = {}
    for r in records:
        c = r.get("classification")
        if c:
            row = counts.setdefault(c["label"], {"label": c["label"], "direction": c["direction"], "methods": [], "count": 0})
            row["count"] += 1
            if c.get("method") and c["method"] not in row["methods"]:
                row["methods"].append(c["method"])
    return sorted(counts.values(), key=lambda x: -x["count"])


def _consensus(concluded: List[Dict[str, Any]]) -> Optional[str]:
    directions = {e["direction"] for e in concluded if e.get("direction") in ("pathogenic", "benign")}
    return directions.pop() if len(directions) == 1 else ("conflicting" if len(directions) > 1 else None)


class Lovd(Skill):
    name = "lovd"
    source_name = "LOVD"
    source_version = "LOVD3 live database"
    description = (
        "Look up the Global Variome shared LOVD for "
        "submitted entries of this variant: each entry's clinical classification (pathogenic ... benign, with the "
        "method, e.g. ACMG), the variant effect the submitter reported and the curator concluded, and how often "
        "it was reported."
    )
    prefetchable = True

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        gene = ctx.annotations.get("gene")
        if not gene:
            return self.ok(self.evidence("No gene for this variant; LOVD lists variants by gene.", {"found": False}))
        coords = await self._coords(ctx)
        c = _our_c(ctx.annotations)
        evidence, errors, searched = [], [], []
        for base in instances():
            try:
                exact, nearby, known = await self._search(http, base, gene, coords, c)
            except httpx.HTTPError as exc:
                errors.append(f"{instance_name(base)}: {exc}")
                continue
            searched.append(base)
            evidence.extend(self._evidence(base, gene, exact, nearby, known))
        if not searched:
            raise SkillError("LOVD unreachable: " + "; ".join(errors))
        if errors:
            evidence.append(self.evidence("Not searched: " + "; ".join(errors), {"match": "error", "errors": errors}))
        if not any(e.data.get("match") == "exact" for e in evidence):
            evidence.insert(0, self.evidence(f"This exact variant is not in LOVD ({', '.join(map(instance_name, searched))}).",
                                             {"found": False, "instances": searched}))
        return self.ok(*evidence)

    async def _coords(self, ctx: CaseContext) -> Dict[str, Tuple[str, int, str, str]]:
        """This variant on its own build, plus GRCh37 when the input was lifted from it: the shared LOVD searches on hg19.
        No extra liftover call: the c. search on the MANE transcript finds a GRCh38 variant in an hg19 LOVD."""
        v = ctx.variant
        coords = {v.build: (v.chrom, v.pos, v.ref, v.alt)}
        if v.lifted_from:
            build, rest = v.lifted_from.split(":", 1)
            chrom, pos, ref, alt = rest.split("-", 3)
            coords[build] = (chrom, int(pos), ref, alt)
        return coords

    async def _get(self, http: httpx.AsyncClient, base: str, gene: str, params: Dict[str, str]) -> Optional[List[Dict[str, Any]]]:
        """The variant records, [] when none match, None when the gene is not in this LOVD."""
        response = await http.get(f"{base}/api/rest.php/variants/{gene}",
                                  params={**params, "show_variant_effect": "1", "format": "application/json"},
                                  headers={"Accept": "application/json"})
        if response.status_code == 404:
            try:
                data = response.json()
            except ValueError:
                return None  # "This gene does not exist."
            return data if isinstance(data, list) else []
        response.raise_for_status()
        data = response.json()
        return [data] if isinstance(data, dict) else data or []

    async def _search(self, http, base, gene, coords, c):
        seen: Dict[str, Dict[str, Any]] = {}
        known = True
        queries = []
        for build in ("GRCh37", "GRCh38"):  # each instance searches positions on its own build; matches are checked below
            if build in coords:
                _, pos, ref, alt = coords[build]
                start, end, _ = _span(pos, ref, alt)
                snv = len(ref) == len(alt) == 1
                queries.append({"search_position": f"g.{start}" if start == end else f"g.{start}_{end}",
                                "position_match": "exact" if snv else "partial"})
        if c:
            queries.append({"search_Variant/DNA": c[1]})
        for params in dict.fromkeys(tuple(sorted(q.items())) for q in queries):
            rows = await self._get(http, base, gene, dict(params))
            if rows is None:
                known = False
                break
            for raw in rows:
                record = _record(base, raw)
                seen.setdefault(record["id"] or str(len(seen)), record)
        exact, nearby = [], []
        if known and seen:
            await self._classify(http, base, gene, list(seen.values()), c)
        for record in seen.values():
            match = _match(record, coords, c)
            if match == "exact":
                exact.append(record)
            elif match == "position":
                nearby.append(record)
        return exact, nearby, known

    async def _classify(self, http: httpx.AsyncClient, base: str, gene: str, records: List[Dict[str, Any]],
                        c: Optional[Tuple[Optional[str], str]]) -> None:
        """Add each entry's clinical classification from the public view list; left empty when it can't be read."""
        dnas = list(dict.fromkeys(([c[1]] if c else []) + [d for r in records for d in r["dna"] if d]))[:3]
        by_id = {_vog_id(r["id"]): r for r in records if _vog_id(r["id"]) is not None}
        for dna in dnas:
            try:
                response = await http.get(f"{base}/variants/in_gene", params={
                    "search_geneid": f'="{gene}"', "search_VariantOnTranscript/DNA": f'="{dna}"', "page_size": "1000"},
                    headers={"Accept": "text/html"})
                if response.status_code != 200:
                    continue
                fields, rows = parse_view_list(response.text)
            except (httpx.HTTPError, ValueError):
                continue
            if "VariantOnGenome/ClinicalClassification" not in fields:
                continue  # this LOVD has no classification column (or hides it)
            for row in rows:
                record = by_id.get(_vog_id(row["_row_id"].split(":")[0]))
                if record is not None and not record.get("classification_read"):
                    record["classification"] = classification(row.get("VariantOnGenome/ClinicalClassification", ""),
                                                              row.get("VariantOnGenome/ClinicalClassification/Method"))
                    record["classification_read"] = True

    def _evidence(self, base, gene, exact, nearby, known):
        name = instance_name(base)
        if not known:
            return [self.evidence(f"{gene} is not in {name}.", {"match": "no_gene", "instance": base, "instance_name": name})]
        out = []
        if exact:
            reported, concluded, classes = tally(exact, "reported"), tally(exact, "concluded"), tally_classes(exact)
            times = sum(max(1, r["times_reported"]) for r in exact)
            classes_read = any(r.get("classification_read") for r in exact)
            # The clinical classifications decide agreement when there are any; otherwise the concluded effects.
            consensus = _consensus(classes) if classes else _consensus([e for r in exact for e in r["concluded"]])
            text = lambda rows: ", ".join(f"{e['label']} ({e['short']}) ×{e['count']}" for e in rows) or "none"
            class_text = ", ".join(f"{x['label']} ×{x['count']}" + (f" ({', '.join(x['methods'])})" if x["methods"] else "")
                                   for x in classes) or ("none given" if classes_read else "not available")
            summary = (f"{name}: {len(exact)} entr{'y' if len(exact) == 1 else 'ies'}, reported {times} time(s). "
                       f"Clinical classification: {class_text}. "
                       f"Concluded effect: {text(concluded)}. Reported effect: {text(reported)}.")
            direction = {"pathogenic": "pathogenic", "benign": "benign"}.get(consensus or "", "neutral")
            scores = [Score(tool="LOVD", name="clinical classification", value=class_text, display=class_text, direction=direction,
                            threshold="classifications submitted to LOVD; shown, not counted")] if classes else []
            scores.append(Score(tool="LOVD", name="concluded effect", value=", ".join(e["short"] or "" for e in concluded) or None,
                                display=text(concluded), direction=direction if not classes else None,
                                threshold="LOVD effect: + affects, +? probably affects, ? unknown, -? probably not, - does not affect function"))
            out.append(self.evidence(summary, {
                "match": "exact", "instance": base, "instance_name": name, "gene": gene, "entries": len(exact),
                "times_reported": times, "classifications": classes, "classifications_read": classes_read,
                "reported": reported, "concluded": concluded, "consensus": consensus,
                "records": exact[:MAX_LISTED * 5],
            }, [r["url"] for r in exact[:MAX_LISTED]], scores))
        if nearby:
            listed = "; ".join(f"{', '.join(r['dna'][:1]) or r['id']}: "
                               + ((r["classification"] or {}).get("label")
                                  or ", ".join(e["short"] or "" for e in r["concluded"]) or "no effect") for r in nearby[:5])
            out.append(self.evidence(f"Other {name} entries at this position: {listed}",
                                     {"match": "position", "instance": base, "instance_name": name, "records": nearby[:MAX_LISTED]},
                                     [r["url"] for r in nearby[:3]]))
        return out
