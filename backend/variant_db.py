"""The variant database: every interpreted variant with its annotations, so a variant asked about again is
answered from here instead of calling every service again.

One row per variant (by its GRCh38 variant_id), in SQLite at backend/.local/variants.sqlite
(VARIANT_INTERPRETER_VARIANT_DB overrides), next to the history and, like it, git-ignored. A row keeps:
  - the result the rules gave, the tool results (prefetch) and the case, so the Toolbox and reruns work on it;
  - when it was first and last annotated (updated_at). Older than the stale_after_days setting, it is
    marked stale (an exclamation mark in the app); a rerun annotates it again;
  - a curator's comment and clinical evidence (services/manual_evidence.py), which survive reruns.
The result, the case and the comment can hold patient context, so they are encrypted with the same key as the
history (settings.encrypt). Gene, HGVS and class stay readable, for the dashboard's filters.
"""

import json
import logging
import sqlite3
import threading
import time
from contextlib import contextmanager
from pathlib import Path
from typing import Any, Dict, Iterator, List, Optional

import settings
from appenv import env
from services import manual_evidence
from settings import SETTINGS_PATH

log = logging.getLogger("variant_interpreter.variant_db")
_lock = threading.Lock()
DAY = 86400.0
EVIDENCE_KIND = {"CNV": "points", "SV": "points", "Repeat": "none"}  # which clinical evidence a variant type takes

SCHEMA = """
CREATE TABLE IF NOT EXISTS variants (
    variant_id TEXT PRIMARY KEY,
    build_variant_id TEXT,
    variant_type TEXT,          -- SNV, MNV, Indel, CNV, SV or Repeat
    sv_type TEXT,
    gene TEXT,
    hgvsc TEXT,
    hgvsp TEXT,
    consequence TEXT,
    classification TEXT,        -- under the default rule set, manual evidence counted
    auto_classification TEXT,   -- the rules' own
    classifications TEXT,       -- JSON: rule set -> class, manual evidence counted
    criteria TEXT,              -- JSON: rule set -> codes counted
    clinvar TEXT,               -- JSON: ClinVar's class, stars and agreement, or null
    failed_tools INTEGER DEFAULT 0,
    genes TEXT,                 -- JSON: protein-coding genes (a CNV's overlapped genes, an SV's cut genes; else the gene)
    length INTEGER,             -- CNVs and SVs: affected bases (insertions: inserted bases)
    computed_classification TEXT, -- the class the rules and clinical evidence give, before a manual class
    override_class TEXT,        -- a class the curator set by hand, kept through reruns
    override_reason TEXT,       -- encrypted; required with override_class
    override_at REAL,
    chain TEXT,
    job_id TEXT,
    created_at REAL,
    updated_at REAL,
    data TEXT,                  -- encrypted JSON: result, case, prefetch
    comment TEXT,               -- encrypted
    comment_updated_at REAL
);
CREATE TABLE IF NOT EXISTS evidence (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    variant_id TEXT NOT NULL REFERENCES variants(variant_id) ON DELETE CASCADE,
    code TEXT NOT NULL,
    strength TEXT,
    points REAL,
    note TEXT,                  -- encrypted
    reference TEXT,
    created_at REAL,
    updated_at REAL
);
CREATE INDEX IF NOT EXISTS evidence_variant ON evidence(variant_id);
CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT);
"""


def db_path() -> Path:
    return Path(env("VARIANT_DB", SETTINGS_PATH.parent / "variants.sqlite"))


@contextmanager
def _db() -> Iterator[sqlite3.Connection]:
    path = db_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    with _lock:
        con = sqlite3.connect(path, timeout=10)
        try:
            con.row_factory = sqlite3.Row
            con.execute("PRAGMA foreign_keys = ON")
            con.executescript(SCHEMA)
            have = {r[1] for r in con.execute("PRAGMA table_info(variants)")}
            for column, kind in (("genes", "TEXT"), ("length", "INTEGER"), ("computed_classification", "TEXT"),
                                 ("override_class", "TEXT"), ("override_reason", "TEXT"), ("override_at", "REAL")):
                # databases made before these columns
                if column not in have:
                    con.execute(f"ALTER TABLE variants ADD COLUMN {column} {kind}")
            yield con
            con.commit()
        finally:
            con.close()


def _enc(value: Optional[str]) -> Optional[str]:
    return settings.encrypt(value) if value else value


def _dec(value: Optional[str]) -> Optional[str]:
    return settings.decrypt(value) if value else value


def stale_after_days() -> int:
    try:
        return int(settings.load().get("stale_after_days") or 0)
    except (TypeError, ValueError):
        return 0


def is_stale(updated_at: Optional[float], days: Optional[int] = None) -> bool:
    days = stale_after_days() if days is None else days
    return bool(days) and bool(updated_at) and time.time() - updated_at > days * DAY


def variant_type(variant: Dict[str, Any]) -> str:
    kind = variant.get("kind")
    if kind == "cnv":
        return "CNV"
    if kind == "tr":
        return "Repeat"
    if kind == "sv":
        return "SV"
    ref, alt = variant.get("ref") or "", variant.get("alt") or ""
    if len(ref) == 1 and len(alt) == 1:
        return "SNV"
    return "MNV" if len(ref) == len(alt) else "Indel"


def _summary(result: Dict[str, Any]) -> Dict[str, Any]:
    """The readable columns of a (curated) result."""
    variant, ann, acmg = result.get("variant") or {}, result.get("annotations") or {}, result.get("acmg") or {}
    by_fw = result.get("acmg_by_framework") or {}
    counted = lambda a: [c["code"] for c in a.get("criteria") or []]  # noqa: E731
    clinvar = acmg.get("clinvar") or None
    consequence = ann.get("consequence")
    return {
        "build_variant_id": variant.get("build_variant_id"),
        "variant_type": variant_type(variant),
        "sv_type": variant.get("sv_type"),
        "gene": ann.get("gene"),
        "hgvsc": ann.get("hgvsc"),
        "hgvsp": ann.get("hgvsp"),
        "consequence": ", ".join(consequence) if isinstance(consequence, list) else consequence,
        "classification": acmg.get("classification"),
        "auto_classification": (acmg.get("auto") or {}).get("classification") or (acmg.get("override") or {}).get("computed")
        or acmg.get("classification"),
        "computed_classification": (acmg.get("override") or {}).get("computed") or acmg.get("classification"),
        "classifications": json.dumps({fw: a.get("classification") for fw, a in by_fw.items()}),
        "criteria": json.dumps({fw: counted(a) for fw, a in by_fw.items()}),
        "clinvar": json.dumps({k: clinvar.get(k) for k in ("classification", "stars", "agreement")}) if clinvar else None,
        "failed_tools": len(result.get("failed_tools") or []),
        "genes": json.dumps(_genes(ann)),
        "length": _length(variant),
    }


def _genes(ann: Dict[str, Any]) -> List[str]:
    """Protein-coding genes the variant touches: all of a CNV's, the ones an SV cuts, else the annotated gene."""
    if ann.get("cnv_genes"):
        genes = [g.get("symbol") for g in ann["cnv_genes"] if g.get("biotype") == "protein_coding"]
    elif ann.get("sv_breakpoints"):
        genes = [g.get("symbol") for p in ann["sv_breakpoints"] for g in p.get("genes") or [] if g.get("biotype") == "protein_coding"]
    else:
        genes = [ann.get("gene")]
    return list(dict.fromkeys(g for g in genes if g))


def _length(variant: Dict[str, Any]) -> Optional[int]:
    if variant.get("kind") not in ("cnv", "sv") or variant.get("sv_type") == "BND":
        return None
    if variant.get("sv_type") == "INS":
        return variant.get("svlen")
    return variant["end"] - variant["pos"] + 1 if variant.get("end") and variant.get("pos") else None


def _evidence(con: sqlite3.Connection, variant_id: str) -> List[Dict[str, Any]]:
    rows = con.execute("SELECT * FROM evidence WHERE variant_id = ? ORDER BY id", (variant_id,)).fetchall()
    return [{"id": r["id"], "code": r["code"], "strength": r["strength"], "points": r["points"], "note": _dec(r["note"]) or "",
             "reference": r["reference"] or "", "created_at": r["created_at"], "updated_at": r["updated_at"]} for r in rows]


def _override(row: Optional[sqlite3.Row]) -> Optional[Dict[str, Any]]:
    """The curator's manual class of a stored variant, or None."""
    if not row or not row["override_class"]:
        return None
    return {"classification": row["override_class"], "reason": _dec(row["override_reason"]) or "", "updated_at": row["override_at"]}


def _row(con: sqlite3.Connection, variant_id: str) -> Optional[sqlite3.Row]:
    return con.execute("SELECT * FROM variants WHERE variant_id = ?", (variant_id,)).fetchone()


def _data(row: sqlite3.Row) -> Optional[Dict[str, Any]]:
    text = _dec(row["data"])
    if text is None:
        log.warning("stored variant %s cannot be decrypted (the secret key changed); it will be annotated again", row["variant_id"])
        return None
    try:
        return json.loads(text)
    except ValueError:
        return None


def _info(row: sqlite3.Row, evidence: List[Dict[str, Any]], days: Optional[int] = None) -> Dict[str, Any]:
    """What the variant card shows about the stored record."""
    days = stale_after_days() if days is None else days
    return {"created_at": row["created_at"], "updated_at": row["updated_at"], "stale": is_stale(row["updated_at"], days),
            "stale_after_days": days, "chain": row["chain"], "job_id": row["job_id"],
            "comment": _dec(row["comment"]) or "", "comment_updated_at": row["comment_updated_at"], "evidence": evidence,
            "override": _override(row)}


def store(result: Dict[str, Any], case: Dict[str, Any], prefetch: Dict[str, Any], chain: str, job_id: str,
          updated_at: Optional[float] = None) -> None:
    """Save a variant's freshly computed result (the rules' own, without manual evidence). A comment and
    evidence already stored are kept and counted again."""
    result = _canonical(result, case)
    variant_id = (result.get("variant") or {}).get("variant_id")
    if not variant_id:
        return
    now = updated_at or time.time()
    blob = _enc(json.dumps({"result": manual_evidence.apply(result, None), "case": case, "prefetch": prefetch}, default=str))
    with _db() as con:
        existing = _row(con, variant_id)
        if existing and updated_at and (existing["updated_at"] or 0) >= updated_at:
            return  # importing an older copy
        summary = _summary(manual_evidence.apply(result, _evidence(con, variant_id), _override(existing)))
        cols = {**summary, "chain": chain, "job_id": job_id, "updated_at": now, "data": blob}
        if existing:
            con.execute(f"UPDATE variants SET {', '.join(f'{k} = ?' for k in cols)} WHERE variant_id = ?",
                        (*cols.values(), variant_id))
        else:
            cols.update(variant_id=variant_id, created_at=now)
            con.execute(f"INSERT INTO variants ({', '.join(cols)}) VALUES ({', '.join('?' * len(cols))})", tuple(cols.values()))


def _canonical(result: Dict[str, Any], case: Optional[Dict[str, Any]]) -> Dict[str, Any]:
    """The result keyed by the variant's id as the current code writes it. A result saved by an older version can
    carry an older spelling (e.g. tandem repeats before their id held the motif and count); keyed by that, a
    rerun of the same variant would make a second row."""
    from skills import CaseContext

    try:
        v = CaseContext.model_validate(case).variant
    except Exception:
        return result
    variant = result.get("variant") or {}
    if variant.get("variant_id") == v.variant_id and variant.get("build_variant_id") == v.build_variant_id:
        return result
    return {**result, "variant": {**variant, "variant_id": v.variant_id, "build_variant_id": v.build_variant_id}}


def merge_duplicates() -> int:
    """Re-key rows stored under an older spelling of their variant's id, merging rows that turn out to be the same
    variant: the newest annotations are kept, comments are joined and clinical evidence is combined (exact repeats
    once). Also fills the genes and length columns of rows stored before they existed. Returns how many rows were
    merged away or re-keyed."""
    with _db() as con:
        rows = con.execute("SELECT * FROM variants ORDER BY updated_at").fetchall()
        groups: Dict[str, List[tuple]] = {}
        for row in rows:
            data = _data(row)
            if not data:
                continue
            result = _canonical(data["result"], data.get("case"))
            groups.setdefault(result["variant"]["variant_id"], []).append((row, {**data, "result": result}))
        changed = 0
        for key, members in groups.items():
            if len(members) == 1 and members[0][0]["variant_id"] == key:
                row, data = members[0]
                if row["genes"] is None or row["computed_classification"] is None:  # stored before these columns
                    summary = _summary(manual_evidence.apply(data["result"], _evidence(con, key), _override(row)))
                    con.execute("UPDATE variants SET genes = ?, length = ?, computed_classification = ? WHERE variant_id = ?",
                                (summary["genes"], summary["length"], summary["computed_classification"], key))
                continue
            newest_row, newest = members[-1]  # ordered by updated_at
            comments: List[str] = []
            for row, _ in members:
                c = (_dec(row["comment"]) or "").strip()
                if c and c not in comments:
                    comments.append(c)
            seen, evidence = set(), []
            for row, _ in members:
                for e in _evidence(con, row["variant_id"]):
                    sig = (e["code"], e["strength"], e["points"], e["note"], e["reference"])
                    if sig not in seen:
                        seen.add(sig)
                        evidence.append(e)
            comment_at = max((r["comment_updated_at"] or 0 for r, _ in members), default=0) or None
            created = min(r["created_at"] or r["updated_at"] for r, _ in members)
            for row, _ in members:
                con.execute("DELETE FROM evidence WHERE variant_id = ?", (row["variant_id"],))
                con.execute("DELETE FROM variants WHERE variant_id = ?", (row["variant_id"],))
            for e in evidence:
                con.execute("INSERT INTO evidence (variant_id, code, strength, points, note, reference, created_at, updated_at) "
                            "VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
                            (key, e["code"], e["strength"], e["points"], _enc(e["note"]), e["reference"], e["created_at"], e["updated_at"]))
            overridden = next((r for r, _ in reversed(members) if r["override_class"]), None)  # the newest manual class
            summary = _summary(manual_evidence.apply(newest["result"], evidence, _override(overridden)))
            cols = {**summary, "variant_id": key, "chain": newest_row["chain"], "job_id": newest_row["job_id"],
                    "created_at": created, "updated_at": newest_row["updated_at"],
                    "data": _enc(json.dumps(newest, default=str)),
                    "comment": _enc("\n\n".join(comments)) if comments else None, "comment_updated_at": comment_at if comments else None,
                    **({"override_class": overridden["override_class"], "override_reason": overridden["override_reason"],
                        "override_at": overridden["override_at"]} if overridden else {})}
            con.execute(f"INSERT INTO variants ({', '.join(cols)}) VALUES ({', '.join('?' * len(cols))})", tuple(cols.values()))
            changed += sum(row["variant_id"] != key for row, _ in members)
        if changed:
            log.info("variant database: merged or re-keyed %d rows stored under an older variant id", changed)
        return changed


def lookup(variant_id: str, chain: Optional[str] = None) -> Optional[Dict[str, Any]]:
    """The stored result, case and tool results of a variant ({result, case, prefetch, chain, updated_at});
    None when it is not stored, was run with another chain, or cannot be read."""
    with _db() as con:
        row = _row(con, variant_id)
        if not row or (chain and row["chain"] != chain):
            return None
        data = _data(row)
        if not data:
            return None
        return {**data, "chain": row["chain"], "job_id": row["job_id"], "updated_at": row["updated_at"]}


def curated(result: Dict[str, Any], reused: bool = False) -> Dict[str, Any]:
    """A result as the app shows it: the curator's evidence counted and the stored record's dates, comment
    and evidence under "database". A variant not in the database comes back as it is."""
    variant_id = (result.get("variant") or {}).get("variant_id") if result else None
    if not variant_id:
        return result
    try:
        with _db() as con:
            row = _row(con, variant_id)
            if not row:
                return result
            evidence = _evidence(con, variant_id)
    except sqlite3.Error as exc:
        log.warning("variant database not readable: %s", exc)
        return result
    out = manual_evidence.apply(result, evidence, _override(row))
    out["database"] = {**_info(row, evidence), "reused": reused, "evidence_kind": manual_evidence.kind(result)}
    return out


def get(variant_id: str) -> Optional[Dict[str, Any]]:
    """The stored variant for the dashboard and the card: its listing entry and the curated result."""
    with _db() as con:
        row = _row(con, variant_id)
        if not row:
            return None
        evidence = _evidence(con, variant_id)
        data = _data(row)
    entry = _entry(row, evidence)
    if data:
        entry["result"] = curated(data["result"])
    return entry


def _entry(row: sqlite3.Row, evidence: List[Dict[str, Any]], days: Optional[int] = None) -> Dict[str, Any]:
    load = lambda v: json.loads(v) if v else None  # noqa: E731
    return {"variant_id": row["variant_id"], "build_variant_id": row["build_variant_id"], "variant_type": row["variant_type"],
            "sv_type": row["sv_type"], "gene": row["gene"], "hgvsc": row["hgvsc"], "hgvsp": row["hgvsp"],
            "consequence": row["consequence"], "classification": row["classification"],
            "auto_classification": row["auto_classification"],
            "computed_classification": row["computed_classification"] or row["classification"], "classifications": load(row["classifications"]) or {},
            "criteria": load(row["criteria"]) or {}, "clinvar": load(row["clinvar"]), "failed_tools": row["failed_tools"] or 0,
            "genes": load(row["genes"]) or ([row["gene"]] if row["gene"] else []), "length": row["length"],
            "evidence_kind": EVIDENCE_KIND.get(row["variant_type"], "acmg"), **_info(row, evidence, days)}


def listing() -> Dict[str, Any]:
    days = stale_after_days()
    with _db() as con:
        rows = con.execute("SELECT * FROM variants ORDER BY updated_at DESC").fetchall()
        evidence: Dict[str, List[Dict[str, Any]]] = {}
        for e in con.execute("SELECT variant_id FROM evidence").fetchall():
            evidence.setdefault(e["variant_id"], [])
        for vid in evidence:
            evidence[vid] = _evidence(con, vid)
        return {"stale_after_days": days, "variants": [_entry(r, evidence.get(r["variant_id"], []), days) for r in rows]}


def export_records(variant_ids: Optional[List[str]] = None) -> List[Dict[str, Any]]:
    """Stored variants for an export (services/export.py), newest first: each one's listing entry, curated result,
    case and tool results. `variant_ids`: only these, in this order (None: all). Rows that cannot be read are left out."""
    days = stale_after_days()
    with _db() as con:
        if variant_ids is None:
            rows = con.execute("SELECT * FROM variants ORDER BY updated_at DESC").fetchall()
        else:
            found = {r["variant_id"]: r for r in con.execute(
                f"SELECT * FROM variants WHERE variant_id IN ({', '.join('?' * len(variant_ids))})", variant_ids).fetchall()} \
                if variant_ids else {}
            rows = [found[v] for v in dict.fromkeys(variant_ids) if v in found]
        out = []
        for row in rows:
            data = _data(row)
            if not data:
                continue
            evidence = _evidence(con, row["variant_id"])
            out.append({"entry": _entry(row, evidence, days), "evidence": evidence, "override": _override(row), "data": data})
    return [{"entry": r["entry"], "result": manual_evidence.apply(r["data"]["result"], r["evidence"], r["override"]),
             "case": r["data"].get("case"), "prefetch": r["data"].get("prefetch")} for r in out]


_KEEP: Any = object()


def set_curation(variant_id: str, comment: Optional[str], evidence: Optional[List[Dict[str, Any]]],
                 override: Any = _KEEP) -> Dict[str, Any]:
    """Replace a variant's comment (None: keep it), clinical evidence (None: keep it) and manual class
    ({classification, reason}; None or an empty class removes it; not given: keep it). Everything is checked
    first; ValueError names what cannot be used. Returns the curated result. KeyError: not stored."""
    clean_override = _KEEP if override is _KEEP else manual_evidence.check_override(override)
    with _db() as con:
        row = _row(con, variant_id)
        if not row:
            raise KeyError(variant_id)
        data = _data(row)
        if not data:
            raise KeyError(variant_id)
        result = data["result"]
        now = time.time()
        if evidence is not None:
            evidence_kind = manual_evidence.kind(result)
            clean = [manual_evidence.check(e, evidence_kind) for e in evidence]
            old = {e["id"]: e for e in _evidence(con, variant_id)}
            con.execute("DELETE FROM evidence WHERE variant_id = ?", (variant_id,))
            for item, e in zip(clean, evidence):
                before = old.get(e.get("id"))
                unchanged = before and all(before.get(k) == item.get(k) for k in ("code", "strength", "points", "note", "reference"))
                con.execute("INSERT INTO evidence (variant_id, code, strength, points, note, reference, created_at, updated_at) "
                            "VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
                            (variant_id, item["code"], item["strength"], item["points"], _enc(item["note"]), item["reference"],
                             before["created_at"] if before else now, before["updated_at"] if unchanged else now))
        if comment is not None and comment.strip() != (_dec(row["comment"]) or ""):
            con.execute("UPDATE variants SET comment = ?, comment_updated_at = ? WHERE variant_id = ?",
                        (_enc(comment.strip()), now if comment.strip() else None, variant_id))
        if clean_override is not _KEEP:
            before = _override(row)
            same = bool(before and clean_override) and all(before[k] == clean_override[k] for k in ("classification", "reason"))
            con.execute("UPDATE variants SET override_class = ?, override_reason = ?, override_at = ? WHERE variant_id = ?",
                        (clean_override["classification"], _enc(clean_override["reason"]),
                         before["updated_at"] if same else now, variant_id) if clean_override else (None, None, None, variant_id))
        summary = _summary(manual_evidence.apply(result, _evidence(con, variant_id), _override(_row(con, variant_id))))
        con.execute(f"UPDATE variants SET {', '.join(f'{k} = ?' for k in summary)} WHERE variant_id = ?",
                    (*summary.values(), variant_id))
    return curated(result)


def delete(variant_id: str) -> bool:
    with _db() as con:
        con.execute("DELETE FROM evidence WHERE variant_id = ?", (variant_id,))
        return con.execute("DELETE FROM variants WHERE variant_id = ?", (variant_id,)).rowcount > 0


def import_history() -> int:
    """Fill the database once from the saved jobs (the sidebar history), so variants interpreted before the
    database existed are in it too, dated by their job. Returns how many variants were imported."""
    import history

    with _db() as con:
        if con.execute("SELECT value FROM meta WHERE key = 'history_imported'").fetchone():
            return 0
        con.execute("INSERT OR REPLACE INTO meta (key, value) VALUES ('history_imported', ?)", (str(time.time()),))
    if not history.HISTORY_DIR.exists():
        return 0
    count = 0
    for path in sorted(history.HISTORY_DIR.glob("*.json"), key=lambda p: p.stat().st_mtime):
        record = history.load(path.stem)
        if not record or record.get("shared"):  # a colleague's shared analysis is not this instance's annotation
            continue
        for result in record.get("results") or []:
            vid = (result.get("variant") or {}).get("variant_id")
            case = (record.get("cases") or {}).get(vid)
            if not vid or not case:
                continue
            try:
                store(result, case, (record.get("prefetch") or {}).get(vid) or {}, record.get("chain") or "default",
                      record["id"], updated_at=record.get("created_at") or path.stat().st_mtime)
                count += 1
            except Exception as exc:  # one unreadable job does not stop the rest
                log.warning("could not import %s from saved job %s: %s", vid, record.get("id"), exc)
    return count


def classes() -> Dict[str, tuple]:
    """variant_id -> (class under the default rule set, class per rule set), manual evidence counted."""
    with _db() as con:
        rows = con.execute("SELECT variant_id, classification, classifications FROM variants").fetchall()
    return {r["variant_id"]: (r["classification"], json.loads(r["classifications"] or "{}")) for r in rows}
