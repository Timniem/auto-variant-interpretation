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

Only this REST API is used, never the website's pages, as LOVD's terms of service ask: one request per
variant (the fewest that answer the question), at most 5 requests per second, an identifying User-Agent,
and answers kept for 4 hours, "does not exist" included (skills/_polite.py does the last three for every
service). The clinical classification of each entry (pathogenic ... benign, with the method) lives in
custom columns the REST API does not return, so it is not shown here; each entry links to LOVD, where
it is.

The search is the one request that finds this variant: by genomic position (partial match, so other
entries at the same position come back too) when the GRCh37 position is known, since the shared LOVD
runs on hg19; otherwise by the c. description on the MANE transcript. Every hit is checked against the
variant before it counts as this variant.
"""

import re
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
        "classification": None,  # not in the REST API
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
                exact, nearby, known, searchable = await self._search(http, base, gene, coords, c)
            except httpx.HTTPError as exc:
                errors.append(f"{instance_name(base)}: {exc}")
                continue
            if not searchable:
                return self.ok(self.evidence("Not searched in LOVD: no c. description and no GRCh37 position for this variant.",
                                             {"found": False, "searched": False}))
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
        """One request: the GRCh37 position (also returns other entries there), else the c. description."""
        if "GRCh37" in coords:
            _, pos, ref, alt = coords["GRCh37"]
            start, end, _ = _span(pos, ref, alt)
            params = {"search_position": f"g.{start}" if start == end else f"g.{start}_{end}", "position_match": "partial"}
        elif c:
            params = {"search_Variant/DNA": c[1]}
        else:
            return [], [], True, False
        rows = await self._get(http, base, gene, params)
        if rows is None:
            return [], [], False, True
        exact, nearby, seen = [], [], set()
        for raw in rows:
            record = _record(base, raw)
            if record["id"] and record["id"] in seen:
                continue
            seen.add(record["id"])
            match = _match(record, coords, c)
            if match == "exact":
                exact.append(record)
            elif match == "position":
                nearby.append(record)
        return exact, nearby, True, True

    def _evidence(self, base, gene, exact, nearby, known):
        name = instance_name(base)
        if not known:
            return [self.evidence(f"{gene} is not in {name}.", {"match": "no_gene", "instance": base, "instance_name": name})]
        out = []
        if exact:
            reported, concluded, classes = tally(exact, "reported"), tally(exact, "concluded"), tally_classes(exact)
            times = sum(max(1, r["times_reported"]) for r in exact)
            classes_read = any(r.get("classification") for r in exact)
            # The clinical classifications decide agreement when there are any; otherwise the concluded effects.
            consensus = _consensus(classes) if classes else _consensus([e for r in exact for e in r["concluded"]])
            text = lambda rows: ", ".join(f"{e['label']} ({e['short']}) ×{e['count']}" for e in rows) or "none"
            class_text = ", ".join(f"{x['label']} ×{x['count']}" + (f" ({', '.join(x['methods'])})" if x["methods"] else "")
                                   for x in classes)
            summary = (f"{name}: {len(exact)} entr{'y' if len(exact) == 1 else 'ies'}, reported {times} time(s). "
                       + (f"Clinical classification: {class_text}. " if classes else "")
                       + f"Concluded effect: {text(concluded)}. Reported effect: {text(reported)}.")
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
