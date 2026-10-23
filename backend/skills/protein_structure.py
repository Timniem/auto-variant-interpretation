"""Where the change sits in the folded protein, and whether it refolds.

1. The AlphaFold DB model of the whole protein, with the residue highlighted
   and its pLDDT (model confidence) reported.
2. ESMFold (the ESM protein language model, from EvolutionaryScale, now part of
   Biohub) folds a window of sequence around the residue twice, wildtype and
   mutant. The mutant is superposed on the wildtype so both can be overlaid,
   with the RMSD and the change in pLDDT. With BIOHUB_API_KEY set (and the
   `esm` package installed) this is ESMFold2 on the Biohub Platform; otherwise
   the public ESM Atlas ESMFold API. The ESMFOLD_URL environment variable, a
   server that takes a sequence and returns a PDB, overrides both.

Both are drawn with py3Dmol. `structure_view()` returns the py3Dmol view, so
the same picture can be made in a notebook:

    from skills.protein_structure import structure_view
    structure_view([("wildtype", wt_pdb, "#9ca3af"), ("mutant", mut_pdb, "#f97316")], highlight=1667).show()
"""

import asyncio
import os
from typing import Any, Dict, List, Optional, Tuple

import httpx

import settings

from . import biohub
from ._isoform import map_position
from .base import CaseContext, Score, Skill, SkillError, SkillResult, View
from .protein_change import NAMES, check_residue, parse_change, protein_sequence, sequence_note

ALPHAFOLD_API = "https://alphafold.ebi.ac.uk/api/prediction/{acc}"
ESMFOLD_URL = "https://api.esmatlas.com/foldSequence/v1/pdb/"
# AlphaFold DB pLDDT colours (very low, low, confident, very high).
PLDDT_COLOURS = [(0, "#FF7D45", "very low (< 50)"), (50, "#FFDB13", "low (50-70)"), (70, "#65CBF3", "confident (70-90)"),
                 (90, "#0053D6", "very high (> 90)")]
HIGHLIGHT = "#a1a1aa"  # light grey
FOLD_WINDOW = 50  # residues either side folded by ESMFold
LOCAL = 5  # residues either side for the local RMSD


Atom = Tuple[int, str, float, float, float, float]  # residue number, atom name, x, y, z, B-factor


def atoms(pdb: str) -> List[Atom]:
    out = []
    for line in pdb.splitlines():
        if line.startswith("ATOM"):
            out.append((int(line[22:26]), line[12:16].strip(), float(line[30:38]), float(line[38:46]),
                        float(line[46:54]), float(line[60:66] or 0)))
    return out


def plddt_by_residue(pdb: str) -> Dict[int, float]:
    """B-factor of each CA; scaled to 0-100 when a server writes 0-1."""
    values = {res: b for res, name, _, _, _, b in atoms(pdb) if name == "CA"}
    if values and max(values.values()) <= 1.0:
        values = {k: v * 100 for k, v in values.items()}
    return values


def renumber(pdb: str, offset: int) -> str:
    """Shift residue numbers so a folded window carries the protein's own numbering."""
    lines = []
    for line in pdb.splitlines():
        if line.startswith(("ATOM", "HETATM", "TER")) and len(line) >= 26 and line[22:26].strip().lstrip("-").isdigit():
            line = f"{line[:22]}{int(line[22:26]) + offset:>4}{line[26:]}"
        lines.append(line)
    return "\n".join(lines)


def superpose(fixed: str, moving: str) -> Tuple[str, float]:
    """Kabsch-superpose `moving` onto `fixed` on CA atoms; returns moved PDB text and CA RMSD."""
    import numpy as np

    ca_f = {r: (x, y, z) for r, n, x, y, z, _ in atoms(fixed) if n == "CA"}
    ca_m = {r: (x, y, z) for r, n, x, y, z, _ in atoms(moving) if n == "CA"}
    common = sorted(set(ca_f) & set(ca_m))
    if len(common) < 3:
        raise SkillError("the two folds share too few residues to superpose")
    P, Q = np.array([ca_m[r] for r in common]), np.array([ca_f[r] for r in common])
    pc, qc = P.mean(0), Q.mean(0)
    u, _, vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(u @ vt))
    rot = u @ np.diag([1, 1, d]) @ vt

    def move(xyz: Any) -> Any:
        return (np.asarray(xyz) - pc) @ rot + qc

    rmsd = float(np.sqrt(((move(P) - Q) ** 2).sum(1).mean()))
    lines = []
    for line in moving.splitlines():
        if line.startswith(("ATOM", "HETATM")):
            x, y, z = move([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            line = f"{line[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{line[54:]}"
        lines.append(line)
    return "\n".join(lines), rmsd


def local_rmsd(a: str, b: str, centre: int, half: int = LOCAL) -> Optional[float]:
    import numpy as np

    ca_a = {r: (x, y, z) for r, n, x, y, z, _ in atoms(a) if n == "CA" and abs(r - centre) <= half}
    ca_b = {r: (x, y, z) for r, n, x, y, z, _ in atoms(b) if n == "CA" and abs(r - centre) <= half}
    common = sorted(set(ca_a) & set(ca_b))
    if not common:
        return None
    d = np.array([ca_a[r] for r in common]) - np.array([ca_b[r] for r in common])
    return float(np.sqrt((d ** 2).sum(1).mean()))


Residues = List[Tuple[str, List[int]]]  # (colour, residue numbers)


def structure_view(models: List[Tuple[str, str, Optional[str]]], highlight: Optional[int] = None,
                   color_by: str = "model", zoom_around: Optional[float] = None, width: Any = 640, height: Any = 420,
                   regions: Optional[Residues] = None, sites: Optional[Residues] = None) -> Any:
    """A py3Dmol view of (name, PDB text, colour) models with one residue marked.

    color_by "plddt" colours the cartoon by B-factor in AlphaFold's bands;
    "model" gives each model its own colour; "regions" draws the cartoon light
    grey and colours the given residue ranges (e.g. UniProt domains). `sites`
    are drawn as sticks in their colour. zoom_around (Å) zooms to the residues
    within that distance of the highlighted one.
    """
    import py3Dmol

    view = py3Dmol.view(width=width, height=height)
    for i, (_, pdb, colour) in enumerate(models):
        view.addModel(pdb, "pdb")
        if color_by == "plddt":
            # One style per AlphaFold confidence band, so each keeps its colour.
            bands: Dict[str, List[int]] = {}
            for res, value in plddt_by_residue(pdb).items():
                colour_for = next(c for cut, c, _ in reversed(PLDDT_COLOURS) if value > cut or cut == 0)
                bands.setdefault(colour_for, []).append(res)
            for band_colour, residues in bands.items():
                view.setStyle({"model": i, "resi": residues}, {"cartoon": {"color": band_colour}})
        elif color_by == "regions":
            view.setStyle({"model": i}, {"cartoon": {"color": "#e5e7eb"}})
            for region_colour, residues in regions or []:
                view.setStyle({"model": i, "resi": residues}, {"cartoon": {"color": region_colour}})
        else:
            view.setStyle({"model": i}, {"cartoon": {"color": colour or "#9ca3af", "opacity": 0.85 if i == 0 and len(models) > 1 else 1}})
        for site_colour, residues in sites or []:
            view.addStyle({"model": i, "resi": residues}, {"stick": {"color": site_colour, "radius": 0.2}})
        if highlight is not None:
            mark = colour if color_by == "model" and colour else HIGHLIGHT
            view.addStyle({"model": i, "resi": highlight}, {"stick": {"color": mark, "radius": 0.25}})
            view.addStyle({"model": i, "resi": highlight, "atom": "CA"}, {"sphere": {"color": mark, "radius": 1.1}})
    if highlight is not None and zoom_around:
        view.zoomTo({"within": {"distance": zoom_around, "sel": {"resi": highlight}}})
    else:
        view.zoomTo()
    return view


def view_html(view: Any) -> str:
    """A standalone page for the view, filling its frame (the Toolbox shows it in an iframe)."""
    return ("<!doctype html><html><head><meta charset=\"utf-8\"><style>html,body{margin:0;height:100%;background:#fff}"
            "</style></head><body>" + view._make_html() + "</body></html>")


def confidence(plddt: float) -> str:
    return "very high" if plddt > 90 else "confident" if plddt > 70 else "low" if plddt > 50 else "very low (likely disordered)"


class ProteinStructure(Skill):
    name = "protein_structure"
    description = (
        "Show where this missense change sits in the folded protein: the AlphaFold DB model with the residue "
        "highlighted and its pLDDT confidence, and ESMFold folds of the surrounding region for wildtype and "
        "mutant, superposed, with RMSD and pLDDT change. Context only; predicted structures are not ACMG evidence."
    )
    optional_secrets = [biohub.SECRET]
    required_packages = {"numpy": "numpy", "py3Dmol": "py3Dmol"}
    toolbox = True
    applies_to = ["missense"]
    needs = ["ensembl_vep"]
    timeout = 180.0

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        ref, pos, alt = parse_change(ctx.annotations)
        seq = await protein_sequence(ctx, http)
        check_residue(seq, ref, pos, ctx)
        label = f"p.{NAMES[ref]}{pos}{NAMES[alt]}"
        views: List[View] = []
        notes: List[str] = []
        scores: List[Score] = []
        data: Dict[str, Any] = {"change": label, "position": pos}
        links: List[str] = []

        af = await self._alphafold(ctx, http, ref, pos)
        if isinstance(af, str):
            notes.append(af)
        else:
            pdb, entry, af_pos = af
            plddt = plddt_by_residue(pdb).get(af_pos)
            data["alphafold"] = {"entry": entry.get("entryId"), "plddt": plddt, "position": af_pos}
            links.append(f"https://alphafold.ebi.ac.uk/entry/{ctx.annotations['uniprot']}")
            caption = f"AlphaFold DB {entry.get('entryId', '')}, coloured by pLDDT; {label} in light grey."
            if af_pos != pos:
                caption += f" The model is of UniProt's canonical isoform, where this is residue {af_pos}."
                notes.append(f"residue {pos} of this transcript is residue {af_pos} of the AlphaFold model (canonical isoform)")
            if plddt is not None:
                caption += f" pLDDT at {af_pos}: {plddt:.0f} ({confidence(plddt)})."
                notes.append(f"AlphaFold pLDDT at {af_pos} is {plddt:.0f} ({confidence(plddt)})")
                scores.append(Score(tool="AlphaFold DB", name="pLDDT at residue", value=round(plddt, 1),
                                    display=f"{plddt:.0f} ({confidence(plddt)})",
                                    threshold="> 90 very high, > 70 confident, < 50 likely disordered"))
            view = structure_view([("AlphaFold", pdb, None)], highlight=af_pos, color_by="plddt", zoom_around=15,
                                  width="100%", height="100%")
            views.append(View(kind="html", title="AlphaFold model",
                              caption=caption + " Zoomed to 15 Å around the residue; scroll to zoom out.",
                              data={"html": view_html(view), "height": 420,
                                    "legend": [[c, label] for _, c, label in reversed(PLDDT_COLOURS)] + [[HIGHLIGHT, "variant"]]}))

        lo, hi = max(0, pos - 1 - FOLD_WINDOW), min(len(seq), pos + FOLD_WINDOW)
        wt_seq = seq[lo:hi]
        mut_seq = wt_seq[: pos - 1 - lo] + alt + wt_seq[pos - lo:]
        fold_name = self._fold_name()
        try:
            wt_pdb = renumber(await self._esmfold(http, wt_seq), lo)
            mut_pdb = renumber(await self._esmfold(http, mut_seq), lo)
        except (httpx.HTTPError, SkillError) as exc:
            notes.append(f"{fold_name} unavailable ({exc.__class__.__name__}: {exc})")
        else:
            mut_pdb, rmsd = superpose(wt_pdb, mut_pdb)
            near = local_rmsd(wt_pdb, mut_pdb, pos)
            wt_pl, mut_pl = plddt_by_residue(wt_pdb), plddt_by_residue(mut_pdb)
            mean = lambda d: sum(d.values()) / len(d) if d else float("nan")  # noqa: E731
            data["esmfold"] = {"window": [lo + 1, hi], "rmsd": rmsd, "local_rmsd": near,
                               "plddt_wildtype": mean(wt_pl), "plddt_mutant": mean(mut_pl),
                               "plddt_site_wildtype": wt_pl.get(pos), "plddt_site_mutant": mut_pl.get(pos)}
            notes.append(f"{fold_name} of residues {lo + 1}-{hi}: CA RMSD {rmsd:.2f} Å"
                         + (f" ({near:.2f} Å within {LOCAL} residues)" if near is not None else "")
                         + f", mean pLDDT {mean(wt_pl):.0f} wildtype vs {mean(mut_pl):.0f} mutant")
            scores.append(Score(tool=fold_name, name="CA RMSD mutant vs wildtype", value=round(rmsd, 2),
                                display=f"{rmsd:.2f} Å" + (f" (local {near:.2f} Å)" if near is not None else ""),
                                threshold="< 1 Å is essentially the same fold; single substitutions rarely refold a domain"))
            view = structure_view([("wildtype", wt_pdb, "#9ca3af"), ("mutant", mut_pdb, "#f97316")], highlight=pos,
                                  width="100%", height="100%")
            views.append(View(kind="html", title=f"{fold_name}, residues {lo + 1}-{hi}: wildtype vs mutant",
                              caption=f"Superposed on CA atoms; {label} as sticks.",
                              data={"html": view_html(view), "height": 420,
                                    "legend": [["#9ca3af", "wildtype"], ["#f97316", "mutant"]]}))
            x = list(range(lo + 1, hi + 1))
            views.append(View(kind="chart", title=f"{fold_name} confidence per residue",
                              caption="pLDDT of the wildtype and mutant folds; a drop around the change suggests local destabilisation.",
                              data={"x_label": "residue", "y_label": "pLDDT",
                                    "series": [{"name": "wildtype", "x": x, "y": [round(wt_pl.get(r, 0), 1) for r in x]},
                                               {"name": "mutant", "x": x, "y": [round(mut_pl.get(r, 0), 1) for r in x]}],
                                    "mark_x": pos}))

        if not views:
            raise SkillError("; ".join(notes) or "no structure available")
        data["protein"] = ctx.annotations.get("protein_source")
        return self.ok(self.evidence(f"{label}: " + "; ".join(notes) + "." + sequence_note(ctx), data, links, scores, views))

    async def _alphafold(self, ctx: CaseContext, http: httpx.AsyncClient, ref: str, pos: int) -> Any:
        """(PDB text, entry, the residue's number in the model) or a note saying why there is none. `pos` is
        the residue's number in the transcript's protein."""
        acc = ctx.annotations.get("uniprot")
        if not acc:
            return "no UniProt accession for this transcript, so no AlphaFold DB model"
        r = await http.get(ALPHAFOLD_API.format(acc=acc))
        if r.status_code == 404:
            return f"AlphaFold DB has no model for {acc}"
        r.raise_for_status()
        entries = r.json()
        entry = next((e for e in entries if e.get("uniprotAccession") == acc), entries[0] if entries else None)
        if not entry or not entry.get("pdbUrl"):
            return f"AlphaFold DB has no model for {acc}"
        af_seq = entry.get("uniprotSequence") or entry.get("sequence") or ""
        af_pos = pos
        if af_seq:
            # The model is of UniProt's canonical isoform: find the residue there when the transcript is another isoform.
            try:
                seq = await protein_sequence(ctx, http)
            except SkillError:
                seq = None
            if seq and seq != af_seq:
                af_pos = await asyncio.to_thread(map_position, seq, af_seq, pos)
                if af_pos is None:
                    return (f"residue {pos} of this transcript lies in a stretch the AlphaFold model of {acc} (canonical "
                            "isoform) does not have, so it is not shown")
            if af_pos > len(af_seq) or af_seq[af_pos - 1] != ref:
                return f"the AlphaFold model of {acc} has a different residue at {af_pos} (isoform mismatch), so it is not shown"
        pdb = await http.get(entry["pdbUrl"])
        pdb.raise_for_status()
        return pdb.text, entry, af_pos

    @staticmethod
    def _use_biohub() -> bool:
        from .registry import _importable

        return not os.environ.get("ESMFOLD_URL") and bool(settings.get_secret(biohub.SECRET)) \
            and all(_importable(m) for m in biohub.PACKAGES)

    def _fold_name(self) -> str:
        return "ESMFold2 (Biohub)" if self._use_biohub() else "ESMFold"

    async def _esmfold(self, http: httpx.AsyncClient, sequence: str) -> str:
        if self._use_biohub():
            return await asyncio.to_thread(biohub.fold, sequence)
        url = os.environ.get("ESMFOLD_URL") or ESMFOLD_URL
        r = await http.post(url, content=sequence, headers={"Content-Type": "text/plain"}, timeout=90)
        r.raise_for_status()
        if "ATOM" not in r.text:
            raise SkillError("ESMFold returned no structure")
        return r.text
