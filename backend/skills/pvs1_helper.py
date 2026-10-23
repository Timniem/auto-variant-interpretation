"""Suggest a PVS1 strength for a predicted loss-of-function (null) variant.

Follows the ClinGen SVI decision tree (Abou Tayoun et al. 2018, Hum Mutat
39:1517), automated where the transcript structure allows:

1. Is loss of function a disease mechanism for the gene? (gene_context:
   ClinGen haploinsufficiency, recessive disease, gnomAD constraint.)
2. Nonsense and frameshift: where is the premature stop codon (PTC)? For a
   frameshift the mutant coding sequence is rebuilt and read to the new stop.
   A PTC more than 50 nt upstream of the last exon-exon junction is predicted
   to trigger nonsense-mediated decay (NMD): PVS1 (very strong). Otherwise the
   transcript escapes NMD and a truncated protein is made: strong if more than
   10% of the protein is lost, else moderate.
3. Canonical splice site (+/-1,2): assumes the adjacent exon is skipped. An
   out-of-frame skip is treated like a frameshift; an in-frame skip removes
   that exon's residues (strong if > 10% of the protein, else moderate).
4. Start loss: moderate, with the next in-frame methionine reported.

Not automated: whether the truncated or skipped region is critical to
function, alternative transcripts, cryptic splice sites and known pathogenic
variants downstream; the expert still has to check these.
Uses the Ensembl structure of the transcript the interpretation is on (skills/ensembl_vep.py:
highest impact, MANE Select on a tie, or the one chosen for a rerun).
"""

from typing import Any, Dict, List, Optional, Tuple

import httpx

from ._ucsc import cds_from_genome
from .base import CaseContext, Score, Skill, SkillError, SkillResult, View
from ._versions import ensembl_release

ENSEMBL = "https://rest.ensembl.org"
STOPS = {"TAA", "TAG", "TGA"}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
NMD_DISTANCE = 50
NULL_TERMS = ("stop_gained", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant", "start_lost")
STRENGTH_LABEL = {"very_strong": "Very strong", "strong": "Strong", "moderate": "Moderate", "supporting": "Supporting"}


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def minimal(pos: int, ref: str, alt: str) -> Tuple[int, str, str]:
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


class Transcript:
    """Exons in transcript order with cDNA coordinates, and the CDS within them."""

    def __init__(self, lookup: Dict[str, Any], cds: str):
        self.strand = lookup.get("strand", 1)
        exons = sorted(lookup.get("Exon") or [], key=lambda e: e["start"], reverse=self.strand == -1)
        if not exons or not lookup.get("Translation"):
            raise SkillError("the transcript has no exons or no coding sequence in Ensembl")
        self.exons = [(e["start"], e["end"]) for e in exons]
        self.lengths = [end - start + 1 for start, end in self.exons]
        tl = lookup["Translation"]
        first, last = (tl["start"], tl["end"]) if self.strand == 1 else (tl["end"], tl["start"])
        self.cds_c = self.g2c(first)  # cDNA position of the A of ATG
        self.cds_end_c = self.g2c(last)
        self.cds = cds.upper()
        if self.cds_c is None or self.cds_end_c is None:
            raise SkillError("could not place the coding sequence in the exons")

    def g2c(self, g: int) -> Optional[int]:
        """Genomic position -> cDNA position (1-based), None when intronic."""
        done = 0
        for (start, end), length in zip(self.exons, self.lengths):
            if start <= g <= end:
                return done + (g - start if self.strand == 1 else end - g) + 1
            done += length
        return None

    def junctions(self) -> List[int]:
        """cDNA position of the last base of every exon except the last."""
        out, done = [], 0
        for length in self.lengths[:-1]:
            done += length
            out.append(done)
        return out

    def exon_of_c(self, c: int) -> int:
        done = 0
        for i, length in enumerate(self.lengths):
            done += length
            if c <= done:
                return i + 1
        return len(self.lengths)

    def coding_part(self, exon_number: int) -> Tuple[int, int]:
        """CDS positions (1-based, inclusive) the exon covers; (0, -1) if none."""
        start_c = sum(self.lengths[:exon_number - 1]) + 1
        end_c = start_c + self.lengths[exon_number - 1] - 1
        lo, hi = max(start_c, self.cds_c), min(end_c, self.cds_end_c)
        if lo > hi:
            return 0, -1
        return lo - self.cds_c + 1, hi - self.cds_c + 1

    @property
    def protein_length(self) -> int:
        n = len(self.cds) // 3
        return n - 1 if self.cds[-3:] in STOPS else n


def first_stop(cds: str, from_codon: int) -> Optional[int]:
    """1-based codon number of the first stop codon at or after `from_codon`, None if the CDS has none."""
    for i in range(from_codon - 1, len(cds) // 3):
        if cds[3 * i:3 * i + 3] in STOPS:
            return i + 1
    return None


def nmd_predicted(ptc_c: int, junctions: List[int]) -> bool:
    """NMD when the stop lies more than 50 nt upstream of the last exon-exon junction."""
    return bool(junctions) and ptc_c < junctions[-1] - NMD_DISTANCE + 1


def truncation_strength(lost_fraction: float) -> str:
    return "strong" if lost_fraction > 0.10 else "moderate"


class Pvs1Helper(Skill):
    name = "pvs1_helper"
    source_name = "PVS1 helper"
    source_version = None
    description = (
        "For nonsense, frameshift, canonical splice-site and start-loss variants: predict nonsense-mediated decay "
        "and how much protein is lost from the transcript structure, check whether loss of function is a disease "
        "mechanism for the gene, and suggest a PVS1 strength following the ClinGen SVI decision tree."
    )
    prefetchable = True
    toolbox = True
    applies_to = ["null"]
    needs = ["ensembl_vep"]
    wants = ["gene_context"]
    timeout = 60.0

    async def data_version(self, ctx: CaseContext, http: httpx.AsyncClient) -> Optional[str]:
        return await ensembl_release(http, ctx.variant.build)

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        ann = ctx.annotations
        terms = [t for t in ann.get("consequence") or [] if t in NULL_TERMS]
        if not terms:
            consequence = ", ".join(ann.get("consequence") or ["unknown"])
            return self.ok(self.evidence(f"PVS1 does not apply: {consequence} is not a predicted null variant.",
                                         {"applies": False, "consequence": ann.get("consequence")}))
        transcript = ann.get("transcript")
        if not transcript:
            raise SkillError("no transcript from VEP")
        tid = transcript.split(".")[0]
        lookup = await http.get(f"{ENSEMBL}/lookup/id/{tid}", params={"expand": 1}, headers={"Accept": "application/json"})
        lookup.raise_for_status()
        info = lookup.json()
        from_genome = False
        try:
            seq = await http.get(f"{ENSEMBL}/sequence/id/{tid}", params={"type": "cds"}, headers={"Accept": "application/json"})
            seq.raise_for_status()
            cds = seq.json().get("seq", "")
        except httpx.HTTPError:
            # Ensembl's sequence service is often down: build the CDS from the genome (UCSC) and the exons instead.
            if not info.get("Translation") or not info.get("seq_region_name"):
                raise
            cds = await cds_from_genome(http, info["seq_region_name"], info)
            from_genome = True
        tx = Transcript(info, cds)

        steps: List[List[str]] = []
        gc = ann.get("gene_context") or {}
        mechanism, why = gc.get("lof_mechanism"), gc.get("lof_why") or "gene context unavailable"
        if from_genome:
            steps.append(["Coding sequence", "from the genome (UCSC)", "Ensembl's sequence service was unreachable; "
                          "assembled from the GRCh38 genome and the Ensembl exon coordinates"])
        mane = ann.get("mane") or {}
        on_mane = bool(ann.get("mane_select")) or not mane.get("transcript")
        steps.append(["Transcript", transcript, (ann.get("transcript_basis") or "from VEP") + (
            "" if on_mane else f"; not MANE Select ({mane['transcript']}: {', '.join(mane.get('consequence') or ['no consequence'])}). "
            "Check that this transcript is biologically relevant (expressed in the affected tissue) before using PVS1")])
        steps.append(["Loss of function a disease mechanism?", {True: "yes", False: "no", None: "unclear"}[mechanism], why])

        term = terms[0]
        outcome = self._assess(ctx, tx, term, steps)
        strength = outcome["strength"]
        data: Dict[str, Any] = {"applies": True, "consequence": term, "lof_mechanism": mechanism, "lof_source": gc.get("lof_source"), **outcome,
                                "protein_length": tx.protein_length, "exons": len(tx.exons)}
        label = STRENGTH_LABEL.get(strength or "", "Not applicable")
        if mechanism is False:
            display, direction, acmg = "Not applicable (LoF is not a disease mechanism)", None, None
            data["suggested"] = None
        elif mechanism is None:
            display, direction, acmg = f"{label}, if loss of function is the disease mechanism", "pathogenic", "PVS1"
            data["suggested"] = strength
        else:
            display, direction, acmg = label, "pathogenic", "PVS1"
            data["suggested"] = strength
        if acmg and strength and strength != "very_strong":
            acmg = f"PVS1 ({strength.replace('_', ' ')})"
        scores = [Score(tool="PVS1 helper", name="suggested strength", value=strength, display=display, direction=direction,
                        acmg=acmg, threshold="ClinGen SVI PVS1 decision tree (Abou Tayoun 2018); check the critical-region and transcript questions")]
        views = [View(kind="table", title="PVS1 decision steps",
                      caption="Automated steps of the ClinGen SVI PVS1 decision tree. Not checked: whether the lost region is "
                              "critical, alternative transcripts and cryptic splice sites.",
                      data={"columns": ["Question", "Answer", "Detail"], "rows": steps})]
        summary = f"PVS1 helper ({term.replace('_', ' ')} on {transcript}): suggested strength {display}. " + " ".join(
            f"{q} {a}{' (' + d + ')' if d else ''}." for q, a, d in steps
            if q not in ("Transcript", "Loss of function a disease mechanism?"))
        if not on_mane:
            summary += f" Not on the MANE Select transcript ({mane['transcript']}); check this transcript is biologically relevant."
        links = ["https://doi.org/10.1002/humu.23626"]
        return self.ok(self.evidence(summary, data, links, scores, views))

    def _assess(self, ctx: CaseContext, tx: Transcript, term: str, steps: List[List[str]]) -> Dict[str, Any]:
        ann, v = ctx.annotations, ctx.variant
        L = tx.protein_length

        def truncation(cds: str, from_codon: int, lengths: List[int]) -> Dict[str, Any]:
            """Read the mutant CDS to its first stop; `lengths` are the mutant transcript's exon lengths."""
            ptc = first_stop(cds, from_codon)
            if ptc is None:
                steps.append(["New stop codon", "none in the coding sequence", "reads into the 3' UTR; the protein is extended or unstable"])
                return {"strength": "moderate", "nmd": False, "ptc_codon": None, "lost_fraction": None}
            ptc_c = tx.cds_c + (ptc - 1) * 3
            mutant_junctions = [sum(lengths[:i + 1]) for i in range(len(lengths) - 1)]
            nmd = nmd_predicted(ptc_c, mutant_junctions)
            exon = next((i + 1 for i in range(len(lengths)) if ptc_c <= sum(lengths[:i + 1])), len(lengths))
            steps.append(["Premature stop codon", f"codon {ptc}", f"in exon {exon} of {len(lengths)}"])
            steps.append(["Predicted to undergo NMD?", "yes" if nmd else "no",
                          "more than 50 nt before the last exon-exon junction" if nmd else
                          "last exon or within 50 nt of the last junction" if mutant_junctions else "single-exon transcript"])
            lost = max(0.0, (L - (ptc - 1)) / L) if L else 0.0
            if nmd:
                return {"strength": "very_strong", "nmd": True, "ptc_codon": ptc, "lost_fraction": round(lost, 3)}
            steps.append(["Protein removed", f"{lost:.0%}", "> 10% gives strong, otherwise moderate; check whether the region is critical"])
            return {"strength": truncation_strength(lost), "nmd": False, "ptc_codon": ptc, "lost_fraction": round(lost, 3)}

        if term == "stop_gained":
            codon = int(ann.get("protein_start") or 0)
            if not codon:
                raise SkillError("VEP gave no protein position for the stop codon")
            mutant = tx.cds[:3 * (codon - 1)] + "TAA" + tx.cds[3 * codon:]
            return truncation(mutant, codon, tx.lengths)

        if term == "frameshift_variant":
            pos, ref, alt = minimal(v.pos, v.ref, v.alt)
            tx_alt = alt if tx.strand == 1 else revcomp(alt)
            if ref:
                ends = [tx.g2c(pos), tx.g2c(pos + len(ref) - 1)]
                if None in ends:
                    raise SkillError("the frameshift crosses an exon boundary; assess manually")
                a, b = sorted(c - tx.cds_c + 1 for c in ends)
                mutant = tx.cds[:a - 1] + tx_alt + tx.cds[b:]
            else:
                around = [tx.g2c(pos - 1), tx.g2c(pos)]
                if None in around:
                    raise SkillError("the insertion is at an exon boundary; assess manually")
                a = min(around) - tx.cds_c + 1  # insert after CDS position a
                mutant = tx.cds[:a] + tx_alt + tx.cds[a:]
                a += 1
            delta = len(alt) - len(ref)
            steps.append(["Frameshift", f"{delta:+d} nt at CDS position {a}", ""])
            lengths = list(tx.lengths)
            lengths[tx.exon_of_c(tx.cds_c + a - 1) - 1] += delta
            return truncation(mutant, (a - 1) // 3 + 1, lengths)

        if term in ("splice_donor_variant", "splice_acceptor_variant"):
            intron = str(ann.get("intron") or "")
            if "/" not in intron:
                raise SkillError("VEP gave no intron number for the splice variant")
            n = int(intron.split("/")[0])
            exon = n if term == "splice_donor_variant" else n + 1
            lo, hi = tx.coding_part(exon)
            steps.append(["Canonical splice site", f"{'donor' if term == 'splice_donor_variant' else 'acceptor'} of exon {exon}",
                          "assumes the exon is skipped; cryptic splice sites are not modelled"])
            if hi < lo:
                steps.append(["Exon coding?", "no", "the skipped exon is untranslated"])
                return {"strength": None, "nmd": None, "skipped_exon": exon, "lost_fraction": 0.0}
            size = hi - lo + 1
            if size % 3 == 0:
                lost = size / 3 / L if L else 0.0
                steps.append(["Exon skipping in frame?", "yes", f"{size // 3} residues removed ({lost:.0%} of the protein)"])
                return {"strength": truncation_strength(lost), "nmd": False, "skipped_exon": exon, "lost_fraction": round(lost, 3)}
            steps.append(["Exon skipping in frame?", "no", f"{size} nt removed, frameshift"])
            mutant = tx.cds[:lo - 1] + tx.cds[hi:]
            lengths = tx.lengths[:exon - 1] + tx.lengths[exon:]
            return {**truncation(mutant, (lo - 1) // 3 + 1, lengths), "skipped_exon": exon}

        # start_lost
        alt_start = next((i // 3 + 1 for i in range(3, len(tx.cds) - 2, 3) if tx.cds[i:i + 3] == "ATG"), None)
        steps.append(["Start codon lost", "next in-frame ATG at codon " + str(alt_start) if alt_start else "no in-frame ATG",
                      "moderate unless pathogenic variants upstream of the next methionine show the region matters"])
        return {"strength": "moderate", "nmd": None, "alternative_start_codon": alt_start}
