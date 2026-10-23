"""What a missense change does to the protein, computed with Biopython.

Compares the wildtype and mutant residue (Grantham distance, BLOSUM62, size,
charge, hydropathy, polarity) and a window of sequence around it (pI, net
charge, GRAVY, instability, helix/turn/sheet propensity), and draws the
Kyte-Doolittle hydropathy profile of both.
"""

import re
from typing import Any, Dict, List, Optional, Tuple

import httpx

from .base import CaseContext, Score, Skill, SkillError, SkillResult, View

ENSEMBL_SEQUENCE_URL = "{server}/sequence/id/{id}"
ENSEMBL_SERVERS = {"GRCh38": "https://rest.ensembl.org", "GRCh37": "https://grch37.rest.ensembl.org"}
UNIPROT_FASTA_URL = "https://rest.uniprot.org/uniprotkb/{acc}.fasta"
WINDOW = 15  # residues either side for the window properties
PROFILE_WINDOW = 60  # residues either side shown in the hydropathy profile
SMOOTHING = 9  # Kyte-Doolittle sliding window

THREE = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H",
         "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
         "Tyr": "Y", "Val": "V"}
NAMES = {one: three for three, one in THREE.items()}

# Grantham (1974) composition, polarity and volume; the distance formula below
# reproduces his published matrix to within 1.
GRANTHAM = {"S": (1.42, 9.2, 32), "R": (0.65, 10.5, 124), "L": (0, 4.9, 111), "P": (0.39, 8.0, 32.5),
            "T": (0.71, 8.6, 61), "A": (0, 8.1, 31), "V": (0, 5.9, 84), "G": (0.74, 9.0, 3), "I": (0, 5.2, 111),
            "F": (0, 5.2, 132), "Y": (0.20, 6.2, 136), "C": (2.75, 5.5, 55), "H": (0.58, 10.4, 96),
            "Q": (0.89, 10.5, 85), "N": (1.33, 11.6, 56), "K": (0.33, 11.3, 119), "D": (1.38, 13.0, 54),
            "E": (0.92, 12.3, 83), "M": (0, 5.7, 105), "W": (0.13, 5.4, 170)}
CHARGE = {"D": -1, "E": -1, "K": 1, "R": 1, "H": 0}  # His counted as neutral at pH 7.4
CLASS = {**dict.fromkeys("AVLIMFWC", "hydrophobic"), **dict.fromkeys("STNQYG", "polar"), "P": "special (proline)",
         **dict.fromkeys("DE", "acidic"), **dict.fromkeys("KRH", "basic")}


def grantham(a: str, b: str) -> float:
    (c1, p1, v1), (c2, p2, v2) = GRANTHAM[a], GRANTHAM[b]
    return 50.723 * (1.833 * (c1 - c2) ** 2 + 0.1018 * (p1 - p2) ** 2 + 0.000399 * (v1 - v2) ** 2) ** 0.5


def grantham_class(d: float) -> str:
    # Li et al. 1984 bands.
    return "conservative" if d <= 50 else "moderately conservative" if d <= 100 else \
        "moderately radical" if d <= 150 else "radical"


def blosum62(a: str, b: str) -> int:
    from Bio.Align import substitution_matrices

    return int(substitution_matrices.load("BLOSUM62")[a][b])


def parse_change(annotations: Dict[str, Any]) -> Tuple[str, int, str]:
    """(wildtype, position, mutant) one-letter codes from VEP's fields or the p. HGVS."""
    aa, start = annotations.get("amino_acids"), annotations.get("protein_start")
    if aa and start and re.fullmatch(r"[A-Z]/[A-Z]", aa):
        ref, alt = aa.split("/")
        return ref, int(start), alt
    hgvsp = (annotations.get("hgvsp") or "").split(":")[-1]
    m = re.fullmatch(r"p\.\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)?", hgvsp)
    if m and m.group(1) in THREE and m.group(3) in THREE:
        return THREE[m.group(1)], int(m.group(2)), THREE[m.group(3)]
    if aa and "*" in aa:
        raise SkillError("this changes a stop codon; protein change analysis covers missense variants")
    raise SkillError("no single amino-acid substitution for this variant (protein change analysis covers missense variants)")


async def protein_sequence(ctx: CaseContext, http: httpx.AsyncClient) -> str:
    """The transcript's protein sequence (Ensembl, else UniProt); cached on the case, with where it came from
    under "protein_source" (see sequence_note)."""
    if ctx.annotations.get("protein_sequence"):
        return ctx.annotations["protein_sequence"]
    seq: Optional[str] = None
    source: Dict[str, Any] = {}
    protein_id = ctx.annotations.get("protein_id")
    if protein_id:
        # The Ensembl server of the variant's build: VEP on GRCh37 uses that server's gene set, whose ENSP may differ.
        server = ENSEMBL_SERVERS.get(getattr(ctx.variant, "build", None), ENSEMBL_SERVERS["GRCh38"])
        try:
            r = await http.get(ENSEMBL_SEQUENCE_URL.format(server=server, id=protein_id.split(".")[0]),
                               params={"type": "protein"}, headers={"Accept": "application/json"})
            if r.status_code == 200:
                seq = r.json().get("seq")
                source = {"source": "Ensembl", "id": r.json().get("id") or protein_id}
        except httpx.HTTPError:
            pass  # Ensembl's sequence service is down: UniProt below
    # UniProt's isoform of this transcript (VEP), not the canonical sequence, which may be another isoform.
    # The canonical entry only when VEP names no isoform or the canonical one ("-1").
    isoform, acc = ctx.annotations.get("uniprot_isoform"), ctx.annotations.get("uniprot")
    for candidate in [isoform] + ([acc] if not isoform or isoform.endswith("-1") else []):
        if seq or not candidate:
            continue
        r = await http.get(UNIPROT_FASTA_URL.format(acc=candidate))
        if r.status_code == 200:
            seq = "".join(line.strip() for line in r.text.splitlines() if not line.startswith(">"))
            # Without an isoform from VEP, nothing ties UniProt's canonical sequence to this transcript.
            source = {"source": "UniProt", "id": candidate, "unconfirmed": candidate == acc and not isoform}
    if not seq:
        raise SkillError("could not fetch the protein sequence (no Ensembl protein ID or UniProt accession)")
    seq = seq.rstrip("*")
    ctx.annotations["protein_sequence"] = seq
    ctx.annotations["protein_source"] = {**source, "length": len(seq)}
    return seq


def sequence_note(ctx: CaseContext) -> str:
    """Which protein a sequence-based tool used, for its summary: empty on the MANE Select protein from Ensembl,
    else a sentence naming it, and a warning when it is UniProt's canonical sequence that nothing ties to the transcript."""
    src = ctx.annotations.get("protein_source") or {}
    if not src:
        return ""
    transcript = ctx.annotations.get("transcript") or "the transcript"
    what = f"{src.get('source')} {src.get('id')} ({src.get('length')} aa)"
    if src.get("unconfirmed"):
        return (f" Warning: sequence is {what}, UniProt's canonical isoform, because Ensembl gave none for "
                f"{ctx.annotations.get('protein_id') or transcript}; it may be another isoform than the protein of {transcript} "
                "(only the wildtype residue was checked).")
    if ctx.annotations.get("mane_select") and src.get("source") == "Ensembl":
        return ""
    basis = "not MANE Select" if not ctx.annotations.get("mane_select") else "MANE Select"
    return f" Sequence: {what}, the protein of {transcript} ({basis}); positions are numbered along it."


def check_residue(seq: str, ref: str, pos: int, ctx: Optional[CaseContext] = None) -> None:
    """The wildtype residue VEP (or the p. HGVS) gives must be in the sequence at that position, else the tools
    would score another isoform's residue; the error names the sequence and transcript when `ctx` is given."""
    if pos > len(seq) or seq[pos - 1] != ref:
        found = seq[pos - 1] if pos <= len(seq) else "past the end"
        which = ""
        if ctx is not None:
            src = ctx.annotations.get("protein_source") or {}
            if src:
                which = f" ({src.get('source')} {src.get('id')}, {len(seq)} aa, for {ctx.annotations.get('transcript') or 'the transcript'})"
        raise SkillError(f"the protein sequence{which} has {found} at {pos}, not {ref}; transcript and sequence do not "
                         "match, so the protein was not scored")


def window_properties(seq: str) -> Dict[str, float]:
    from Bio.SeqUtils.ProtParam import ProteinAnalysis

    pa = ProteinAnalysis(seq)
    helix, turn, sheet = pa.secondary_structure_fraction()
    return {"isoelectric point": pa.isoelectric_point(), "net charge at pH 7.4": pa.charge_at_pH(7.4),
            "GRAVY (hydropathy)": pa.gravy(), "instability index": pa.instability_index(),
            "aromaticity": pa.aromaticity(), "helix propensity": helix, "turn propensity": turn,
            "sheet propensity": sheet}


def hydropathy_profile(seq: str) -> List[float]:
    """Smoothed Kyte-Doolittle values; element i is centred on residue i + SMOOTHING // 2 of `seq`."""
    from Bio.SeqUtils.ProtParam import ProteinAnalysis
    from Bio.SeqUtils.ProtParamData import kd

    return ProteinAnalysis(seq).protein_scale(kd, SMOOTHING) if len(seq) >= SMOOTHING else []


class ProteinChange(Skill):
    name = "protein_change"
    description = (
        "Analyse what this missense variant does to the protein with Biopython: Grantham distance, BLOSUM62, "
        "change in size, charge, hydropathy and polarity of the residue, and how pI, net charge, GRAVY and "
        "secondary-structure propensity of the surrounding sequence change. Supporting context only, not an "
        "ACMG criterion by itself."
    )
    required_packages = {"Bio": "biopython>=1.80"}
    toolbox = True
    applies_to = ["missense"]
    needs = ["ensembl_vep"]

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        ref, pos, alt = parse_change(ctx.annotations)
        if ref == alt:
            raise SkillError("synonymous change; the protein sequence is unchanged")
        seq = await protein_sequence(ctx, http)
        check_residue(seq, ref, pos, ctx)
        mutant = seq[: pos - 1] + alt + seq[pos:]

        lo, hi = max(0, pos - 1 - WINDOW), min(len(seq), pos + WINDOW)
        wt_props, mut_props = window_properties(seq[lo:hi]), window_properties(mutant[lo:hi])
        g, b = grantham(ref, alt), blosum62(ref, alt)
        _, _, v_ref = GRANTHAM[ref]
        _, _, v_alt = GRANTHAM[alt]
        from Bio.SeqUtils.ProtParamData import kd

        label = f"p.{NAMES[ref]}{pos}{NAMES[alt]}"
        data = {"change": label, "position": pos, "wildtype": ref, "mutant": alt, "protein_length": len(seq),
                "grantham": round(g), "grantham_class": grantham_class(g), "blosum62": b,
                "volume_change": v_alt - v_ref, "charge_change": CHARGE.get(alt, 0) - CHARGE.get(ref, 0),
                "hydropathy_change": kd[alt] - kd[ref], "class_change": [CLASS[ref], CLASS[alt]],
                "window": [lo + 1, hi], "window_wildtype": wt_props, "window_mutant": mut_props,
                "protein": ctx.annotations.get("protein_source")}

        residue_rows = [
            ["Class", CLASS[ref], CLASS[alt], "changes" if CLASS[ref] != CLASS[alt] else "same"],
            ["Volume (Å³, Grantham)", v_ref, v_alt, f"{v_alt - v_ref:+g}"],
            ["Charge at pH 7.4", CHARGE.get(ref, 0), CHARGE.get(alt, 0), f"{data['charge_change']:+d}"],
            ["Hydropathy (Kyte-Doolittle)", kd[ref], kd[alt], f"{kd[alt] - kd[ref]:+.1f}"],
            ["Polarity (Grantham)", GRANTHAM[ref][1], GRANTHAM[alt][1], f"{GRANTHAM[alt][1] - GRANTHAM[ref][1]:+.1f}"],
        ]
        window_rows = [[k, round(wt_props[k], 3), round(mut_props[k], 3), f"{mut_props[k] - wt_props[k]:+.3f}"]
                       for k in wt_props]

        plo, phi = max(0, pos - 1 - PROFILE_WINDOW), min(len(seq), pos + PROFILE_WINDOW)
        first = plo + 1 + SMOOTHING // 2
        wt_kd, mut_kd = hydropathy_profile(seq[plo:phi]), hydropathy_profile(mutant[plo:phi])
        x = list(range(first, first + len(wt_kd)))

        views = [
            View(kind="table", title=f"Residue: {NAMES[ref]} → {NAMES[alt]} at {pos}",
                 caption=f"Grantham {round(g)} ({grantham_class(g)}), BLOSUM62 {b:+d}.",
                 data={"columns": ["Property", "Wildtype", "Mutant", "Change"], "rows": residue_rows}),
            View(kind="table", title=f"Sequence window {lo + 1}-{hi}",
                 caption=f"ProtParam on {hi - lo} residues around the change.",
                 data={"columns": ["Property", "Wildtype", "Mutant", "Change"], "rows": window_rows}),
        ]
        if x:
            views.append(View(kind="chart", title="Hydropathy profile",
                              caption=f"Kyte-Doolittle, {SMOOTHING}-residue window; above 0 is hydrophobic.",
                              data={"x_label": "residue", "y_label": "hydropathy",
                                    "series": [{"name": "wildtype", "x": x, "y": [round(v, 3) for v in wt_kd]},
                                               {"name": "mutant", "x": x, "y": [round(v, 3) for v in mut_kd]}],
                                    "mark_x": pos}))

        summary = (f"{label}: {CLASS[ref]} to {CLASS[alt]}, Grantham {round(g)} ({grantham_class(g)}), BLOSUM62 {b:+d}, "
                   f"volume {v_alt - v_ref:+g} Å³, charge {data['charge_change']:+d}, hydropathy {kd[alt] - kd[ref]:+.1f}."
                   + sequence_note(ctx))
        scores = [
            Score(tool="Protein change", name="Grantham distance", value=round(g), display=f"{round(g)} ({grantham_class(g)})",
                  threshold="0-50 conservative, 51-100 moderately conservative, 101-150 moderately radical, > 150 radical"),
            Score(tool="Protein change", name="BLOSUM62", value=b, display=f"{b:+d}",
                  threshold="negative means the substitution is rarer than chance in related proteins"),
        ]
        links = [f"https://www.uniprot.org/uniprotkb/{ctx.annotations['uniprot']}/entry"] if ctx.annotations.get("uniprot") else []
        return self.ok(self.evidence(summary, data, links, scores, views))
