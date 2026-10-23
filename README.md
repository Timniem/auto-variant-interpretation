# Auto variant interpreter

Prototype of a variant interpretation suite built from pluggable skills. ACMG
criteria are applied by fixed rules; no LLM is involved.

**For academic, non-commercial use only.** Many of the services and data sets it uses (see the info
button in the app, or [Public services: terms of use](#public-services-terms-of-use)) are free for
academic research only; commercial use needs a licence from each of them. It is a research prototype,
not a medical device.

```
input (variant text)
  → normalization (core, always on)      backend/normalization/
  → skills, in the chain's order          backend/skills/, backend/agents/chains/default.yaml
  → ACMG criteria by rules               backend/services/acmg_rules.py
  → ACMG class from the criteria         backend/services/acmg_scorer.py
  → per-job event stream to the UI       backend/jobs.py
```

## ACMG criteria by rules

No model decides the classification. Papers are listed, not read: they
come from NCBI's LitVar2 only, which text-mines PubMed abstracts and PMC full
texts for every notation of a variant. The variant is looked up by rsID, else by
gene plus c. or p. HGVS; the newest papers it links (10 by default) are read from
PubMed with their titles. There is no free-text PubMed search: it matched HGVS poorly and fell back
to papers on the gene. The literature section shows the LitVar2 variant and links
to its papers on PubMed.
`services/acmg_rules.py` applies each criterion when the evidence passes a
threshold (all in `RULES` at the top of that file). Every criterion carries its
source, the guideline it follows, and a note where it departs from it; the
Score tab shows all three. Each line of evidence counts once: all predictors
together give one PP3 or BP4, all calibrated MaveDB assays together one PS3 or BS3.

Every job is scored with three rule sets, picked in the sidebar ("ACMG rule
set"; `RULES["framework"]` is the default):

- `clingen` (default): ClinGen SVI refinements, classified with the Bayesian
  points scale (Tavtigian 2020: supporting 1, moderate 2, strong 4, very strong
  8; ≥ 10 P, 6-9 LP, 0-5 VUS, -1 to -6 LB, ≤ -7 B), as GeneBe does.
- `clingen_table5`: the same ClinGen SVI criteria, classified with the ACMG
  2015 combining rules (Table 5).
- `acmg2015`: the original Richards 2015 strengths and Table 5 combining rules.

| Criterion | Rule | Guideline |
|---|---|---|
| BA1 / BS1 | gnomAD v4 grpmax FAF95 (or AF) ≥ 5% / ≥ 0.1% (dominant, X-linked) or 0.5% (recessive, unknown) | ACMG 2015 (BS1 cut-off is generic, flagged) |
| PM2 | absent from gnomAD, or AF ≤ 0.001% (≤ 0.01% for recessive genes; flagged for dominant); not with hemizygous carriers in an X-linked gene. Supporting (`clingen`) or moderate (`acmg2015`) | ClinGen SVI PM2 2020 / ACMG 2015 |
| PVS1 | the PVS1 helper's strength when loss of function is a mechanism (the rationale names the source; flagged when that rests on gnomAD constraint alone); one step lower when unclear (flagged); not when it is not | ACMG 2015, Abou Tayoun 2018 |
| PP3 / BP4, once | missense: REVEL (else CADD) levels; neither when AlphaMissense reaches the opposite calibrated level (≥ 0.792 / ≤ 0.169; app policy, `computational_conflict: primary` lets REVEL alone decide); any variant: SpliceAI ≥ 0.2 for PP3, ≤ 0.1 for BP4; no PP3 on top of PVS1 at any strength (the Computational row then says why) | ACMG 2015 ("used only once"), Pejaver 2022, Bergquist 2025, Walker 2023 |
| PS3 / BS3, once | the strongest calibrated MaveDB assay of this variant | ACMG 2015, Brnich 2019 |
| PS1 / PM5, one | ClinVar records (1+ star) changing the same residue: same amino-acid change, different nucleotide (PS1 strong; also another base at the same position) or another missense (PM5 moderate); one step lower unless the record is Pathogenic with 2+ stars; not when SpliceAI predicts a splice effect | ACMG 2015, Walker 2023 |
| PM4 | in-frame insertion or deletion, or stop loss (repeat regions not checked) | ACMG 2015 |
| PP2 | missense in a gene with gnomAD missense Z ≥ 3.09 (whether missense is a common mechanism is not checked, flagged) | ACMG 2015 |

ClinVar's own classification of the variant is shown under ours and is not
counted (ClinGen SVI retired PP5/BP6, Biesecker 2018). When a reviewed ClinVar
call (2+ stars, no conflicts) points another way, the result says so and asks
to review the submissions. The exception is a ClinGen expert panel (3 stars) or
practice guideline (4 stars): that panel has already weighed the full evidence,
so its class becomes the class, with "Expert panel · rules: …" under
it and a note. The criteria and points shown are still the rules' own.

LOVD's entries for the variant are shown the same way, not counted. The `lovd`
skill searches the Global Variome shared LOVD (databases.lovd.nl/shared; fixed,
not a setting) for the variant effect the submitter reported and the curator
concluded (+, +?, ?, -?, -), how often it was reported, the owner and dates; each
entry links to LOVD.

Only LOVD's REST API is used, as its terms of service require, with one request
per variant: `{base}/api/rest.php/variants/{GENE}?search_position=g.…&position_match=partial&show_variant_effect=1&format=application/json`
on the GRCh37 position when it is known (the shared LOVD is hg19; this also returns
other entries at the position), otherwise `search_Variant/DNA=c.…` on the MANE
transcript. Every hit is checked against the variant before it counts. The
clinical classification column (pathogenic … benign, with the method) is not in
the API, so it is not shown; the website page linked from each entry has it.

Criteria that need case data or curation (PS2/PM6, PS4, PP1, PM3/BP2, BS4, PP4, BS2,
PM1, BP3, BP5, BP7, and PS3/BS3 from published functional studies) are not
applied by the rules; add them as clinical evidence on the variant (see the
variant database below) after reading the papers.

## CNVs (large deletions and duplications)

CNVs follow their own path, chosen automatically per variant, so a VCF can mix
SNVs and CNVs:

```
CNV text or VCF record
  → normalization/sv.py      interval record: build, chrom, start..end, DEL/DUP, copy number,
                             breakpoint uncertainty (outer/inner); id e.g. 22-18912231-21465672-DEL
  → chains/cnv.yaml          cnv_genes (Ensembl), clingen_cnv (ClinGen dosage genes and regions),
                             cnv_constraint (gnomAD pLI/LOEUF), gnomad_sv (gnomAD-SV), colorsdb
                             (CoLoRSdb long-read SVs), dgv_gs (DGV Gold Standard), decipher_cnv
                             (DECIPHER population CNVs; the last three are local files), clinvar_cnv
  → services/cnv_rules.py    ACMG/ClinGen CNV points (Riggs et al. 2020)
```

Accepted input: a VCF record with a symbolic ALT (`<DEL>`, `<DUP>`, `<DUP:TANDEM>`,
`<CNV>` with CN, `<CN0>`...; END or SVLEN; CIPOS/CIEND), a sequence-resolved
deletion of 1 kb or more, ISCN (`arr[GRCh38] 22q11.21(18912231_21465672)x1`), a
region with a type (`chr22:18912231-21465672 del`, `... x3`), or genomic HGVS with
uncertain breakpoints (`NC_000022.11:g.(?_18912231)_(21465672_?)del`). Deletions and
duplications under 1 kb with exact coordinates stay small variants. Database records
are matched by overlap (reciprocal overlap, containment), not by an exact key.

Scored automatically: sections 1 (genomic content), 2 (haploinsufficient or
triplosensitive genes and regions, benign regions, genes cut by a breakpoint with
exon-level PVS1 for intragenic events, HI predictors), 3 (number of protein-coding
genes) and 4O (common events in gnomAD-SV, CoLoRSdb, the DGV Gold Standard or DECIPHER). Not scored yet: 4A-4N (published cases,
de novo, segregation) and section 5 (inheritance). A ClinVar CNV with at least 80%
reciprocal overlap is shown next to the class, not counted.

DECIPHER's population CNV download is read from a local file: put
`population_cnv_grch38.txt` in a `DATA` folder next to `backend/` (or set
`VARIANT_INTERPRETER_DECIPHER_CNV_PATH`). Its frequencies are per person in each control study (DDD
parents, Affymetrix 6.0, the 42M-probe array studies...). A record counts as common
for 4O at 1% or more in a study of at least 100 people, so the 40-sample array
studies are listed but never decide 4O. 4O counts once, from whichever of gnomAD-SV
and DECIPHER meets it. Without the file the tool shows as failed and gnomAD-SV alone
decides 4O.

Two more population sources are read from local files in the same `DATA` folder, chosen
because they add what the others lack rather than repeat them:

- CoLoRSdb (Consortium of Long Read Sequencing, on Zenodo): SVs from PacBio HiFi genomes
  of healthy people, which find insertions and SVs in repeats that short-read gnomAD-SV
  misses. Put its SV VCF (a name with `CoLoRSdb`, `.vcf` or `.vcf.gz`) in `DATA`, or set
  `VARIANT_INTERPRETER_COLORSDB_PATH`. It is used for CNVs and for the other SVs; common is AF of 1% or
  more among at least 200 alleles.
- DGV Gold Standard (dgv.tcag.ca, Downloads, `DGV.GS.hg38.gff3`): curated CNVs from many
  array and sequencing control studies, merged and seen in at least two of them. Put the
  file in `DATA`, or set `VARIANT_INTERPRETER_DGV_GS_PATH`. Its inner boundaries are matched; common is a
  frequency of 1% or more among at least 100 samples tested. CNVs only.

All three files (DECIPHER, DGV Gold Standard, CoLoRSdb), and the OMIM files below, can be fetched
into `DATA` with `python scripts/download_data.py` (standard library only; files already there are
skipped, `--force` downloads again, `dgv`/`decipher`/`colorsdb`/`ncbi`/`omim` picks some). For CoLoRSdb it takes
the newest Zenodo version of the record, falling back to v1.2.0.

4O is checked in this order and counted once: gnomAD-SV, CoLoRSdb, DGV Gold Standard,
DECIPHER. A missing file shows its tool as failed and the others still decide. The full
DGV database is left out on purpose: it holds single-study calls that the Gold Standard
already curates.

### OMIM morbid genes

Every variant card shows a round OMIM icon in its row of genome browser links: filled when the gene is OMIM
morbid (OMIM links it to at least one phenotype), an outline when it only has an OMIM
entry, nothing otherwise.
Hovering lists the phenotypes with MIM number, inheritance and mapping key; clicking
opens the OMIM entry. CNV and SV summaries list the OMIM morbid genes, and their gene tables get
an OMIM column. No OMIM key is needed: `python scripts/download_data.py ncbi omim` fetches

- NCBI's `gene_condition_source_id` (ClinVar FTP): the gene-disease pairs NCBI takes from
  OMIM. This decides morbid.
- OMIM's `mim2gene.txt`, the one OMIM file offered without registration: which genes have an
  OMIM entry, and their MIM numbers (for the outline icon and the link).

Without the NCBI file, Monarch's causal gene-disease links with OMIM as source are used, for
the variant's gene only (the CNV and SV gene tables then have no OMIM column). A
`genemap2.txt` you already have under an OMIM licence is still read when it is in `DATA`
(or `VARIANT_INTERPRETER_OMIM_GENEMAP_PATH`), and adds mapping keys and inheritance; it is
never downloaded.

A VCF is read in file order, like any other: 100 distinct variants at a time are
interpreted, whatever their type. The two records of a translocation (BND mates)
count as one variant.

## Other structural variants (inversions, insertions, translocations)

Inversions, insertions (including mobile elements), translocations/breakends and
complex SVs take a third path, also chosen per variant:

```
SV text or VCF record
  → normalization/sv.py      breakpoints: <INV>, <INS>, <INS:ME:ALU>, <CPX> (CPX_TYPE), <TRA>/<CTX>
                             with CHR2, bracket breakends (G]17:198982]), sequence-resolved
                             insertions of 1 kb or more, `chr7:1000-80000 inv`, HGVS `...inv`.
                             Ids e.g. 5-5300-7000-INV, 3-1000-INS-ALU-300, 2-321681-17-198982-BND
                             (a breakend is written lower side first, so both mate records match)
  → chains/sv.yaml           sv_breakpoints (Ensembl genes at each breakpoint, exon/intron and
                             coding or not; ClinGen dosage; dosage genes within 1 Mb), gnomad_sv,
                             colorsdb (CoLoRSdb long-read SVs, local file)
  → services/sv_rules.py     the CNV points carried over to the breakpoints
```

No published ACMG/ClinGen standard exists for these, and every criterion says so.
A breakpoint that splits a haploinsufficient gene (ClinGen HI 3) inside its coding
sequence counts as losing the gene (2E, +0.90); an insertion counts only inside a
coding exon, and an inversion with both ends in one intron does not count. Other
genes cut give 2L (0); no gene and no dosage-sensitive gene within 1 Mb gives 1B
(−0.60); dosage-sensitive genes near a breakpoint are listed as possible position
effects (PE, no points); a common same-type gnomAD-SV or CoLoRSdb event (within 500 bp for
insertions and breakends, 50% reciprocal overlap otherwise) gives 4O (−1). The CNV
class thresholds apply. Not evaluated: published cases, de novo, segregation,
inheritance, and hidden losses at the junctions of a balanced event.

## Tandem repeats

Repeat expansions (Huntington, fragile X, C9orf72, RFC1...) and other tandem repeats take a
fourth path:

```
repeat VCF record
  → normalization/sv.py      <CNV:TR> (VCF 4.4: RUS with RUC or RB; or ExpansionHunter's RU with FORMAT
                             REPCN, as VIP writes it), ExpansionHunter <STR45>, TRGT sequence alleles with
                             TRID and MOTIFS (FORMAT MC). Id e.g. 4-3074877-3074933-TR-CAG-45, one per allele
  → chains/tr.yaml           gnomad_str   gnomAD STR: disease loci, their diseases' repeat-size
                                          classifications, pathogenic/benign repeat units, gnomAD allele sizes
                             repeat_loci  STRchive: the same ranges for loci gnomAD lacks (fallback)
                             trexplorer   TRExplorer: TenK10K, HPRC and All of Us allele sizes for ~4.9M repeats
  → services/tr_rules.py     class by range at disease loci, by population length elsewhere
```

ACMG criteria are not used for repeats. At a disease locus the class follows the range the
count falls in, the way clinical repeat testing reports it (gnomAD STR first, STRchive when
gnomAD lacks the locus or is down): pathogenic range Pathogenic, intermediate or reduced
penetrance Uncertain significance, normal Benign. Repeat units match in any rotation and on
either strand (CAG = CTG); a benign unit (RFC1 AAAAG) is Benign at any length, an unknown one
Uncertain. Elsewhere the population decides: a length that at least 1% of alleles in TenK10K or
HPRC reach is Likely benign (no published standard; the analogue of BS1), a rarer one stays
Uncertain significance, with a note when it is longer than any allele seen. Not evaluated: the
other allele (recessive loci need both), interruptions, mosaicism and methylation.

TRExplorer has no documented API: `skills/trexplorer.py` sends SQL to the Cloud Function its
portal uses (BigQuery). The table name changes with each catalog release; when the stored one
fails it is read again from the portal's source on GitHub. A repeat change written as a plain
small insertion without TRID still goes through the small-variant path.

## Mitochondrial DNA (chrM)

Small variants on chrM (`chrM`, `M`, `MT` or `NC_012920.1`, rCRS coordinates in both builds) get their
own chain (`agents/chains/mito.yaml`), picked automatically like the CNV, SV and tandem-repeat chains,
and are scored by `services/mito_rules.py` with the ClinGen mtDNA specification of the ACMG/AMP
criteria (Mitochondrial Disease VCEP, v1.0.0, 2020; McCormick et al. 2020) instead of the nuclear rules.
The rule-set switch still picks how the criteria are combined.

- gnomAD: chrM is looked up in gnomAD v3.1 mtDNA (v4 has no chrM), with homoplasmic and heteroplasmic
  carriers counted apart. BA1 above 1% homoplasmic, BS1 at 0.5-0.99%, PM2 (supporting) below 0.002% of
  all carriers. gnomAD only calls 10% heteroplasmy or more. A haplogroup-defining variant is noted:
  the spec's haplogroup BA1 needs the patient's haplogroup.
- MITOMAP (`mitomap` skill): diseases, MITOMAP status, homoplasmy/heteroplasmy in patients, PubMed IDs
  and GenBank frequency, shown and not counted (the spec does not use PP5). A MITOMAP-confirmed disease
  variant at the same position of a tRNA or rRNA gene gives PM5 (supporting).
- MitoTIP (`mito_predictors` skill) for tRNA variants: above 16.25 PP3, below 8.44 BP4, supporting and
  counted once. When the MitoTIP file is missing, gnomAD's MitoTIP score is used. Missense and rRNA variants
  have no calibrated mtDNA predictor here, so PP3/BP4 stay unset for them (VEP's SIFT and PolyPhen are shown).
- PVS1 for nonsense and frameshift variants in the 13 protein genes, without NMD: strong when more
  than 10% of the protein is lost, else moderate. PS1/PM5 from ClinVar and PM4 as for nuclear genes;
  BP7 for synonymous variants (mtDNA is not spliced).
- Need case data (manual evidence): PS2/PM6, PS3/BS3, PS4, PP1/BS4 with heteroplasmy, PP4, BS2, BP2, BP5.

Local files, in `DATA`: `python scripts/download_data.py mitomap mitotip` fetches MITOMAP's disease and
polymorphism VCFs and the MitoTIP scores. Each file can also be named with
`VARIANT_INTERPRETER_MITOMAP_DISEASE_PATH`, `_MITOMAP_POLYMORPHISMS_PATH` and `_MITOTIP_PATH`. Without them
the tools show as failed and the other criteria still apply.

## Run it

Backend (Python 3.10+), from `backend/`:

```
pip install -r requirements.txt
cp .env.example .env        # optional; keys can also be set in the UI
uvicorn main:app --reload --port 8000
```

Frontend, from `frontend/`:

```
bun install        # or npm install
bun run dev        # http://localhost:5173, proxies /api to port 8000
```

Type a variant (`17-43045712-G-A`, `NM_007294.4:c.68_69del`, `rs80357906`, a
GRCh37 position with the build set to GRCh37). The sidebar holds
the ACMG rule set and the history; the default input build, model, skills and keys are under the
cogwheel at the bottom of the sidebar.

Every finished job is saved on the backend (one JSON file per job in
`backend/.local/history/`, or `VARIANT_INTERPRETER_HISTORY_DIR`) and listed in the sidebar
history, newest first, with its gene, protein change and class. Clicking one
reopens it exactly as it ran, also after a restart, and the Toolbox works on it
again. `GET /history` lists them and `DELETE /history/{job_id}` removes one.
**Failed tools** (a public service such as Ensembl briefly down) are listed at
the top of the variant card, each with a Rerun button (and Rerun all). A rerun
also reruns failed tools it depends on or that depend on it, runs tools that
were skipped for lack of input (no gene without VEP), and rescores the variant.
`POST /jobs/{job_id}/variants/{variant_id}/rerun` with `{"skills": [...]}`
(empty: all failed).

When **Ensembl's sequence service** is down, reference bases for normalization
and the PVS1 helper's coding sequence come from the UCSC Genome Browser API
(same GRCh38/GRCh37 genome; the CDS is assembled from the Ensembl exon
coordinates, and the PVS1 steps say so), and the protein sequence from UniProt.

The variant is interpreted on the **transcript where it has the highest impact**:
of the protein-coding transcripts VEP reports, the one with the most severe
consequence by VEP's own ranking (stop gained before missense before synonymous,
and so on), ties going to MANE Select, then MANE Plus Clinical, then the Ensembl
canonical transcript. The c. and p. notation, the PVS1 helper and the protein
tools (UniProt features, protein change, structure, ESM, MaveDB) all follow that
transcript. The card names it and why it was picked; when it is not MANE Select,
the MANE Select transcript's own c. and p. notation and consequence stay in view
(also in the report and as `VI_MANE_HGVSC` in the annotated VCF), and the PVS1
steps ask to check that the transcript is biologically relevant.

UniProt's features, the AlphaFold DB model and the ClinVar and gnomAD missense
positions are numbered along UniProt's canonical isoform. When the transcript's
protein is another isoform (VEP names it, e.g. Q03001-3), the protein tools align
it to the canonical sequence and look the residue up at its canonical number
(`backend/skills/_isoform.py`), saying so ("residue 2290 of Q03001-3 is residue
2312 of UniProt's canonical Q03001"). A residue in a stretch only that isoform
has gets that explanation instead of a feature list or a structure. Tools that
work on the transcript's own protein sequence (protein change, conservation, ESM
scores, ESMFold) keep the transcript's numbering.

Those sequence tools take the protein of the interpreted transcript from Ensembl (its ENSP, on the
variant's build), else VEP's UniProt isoform. Each checks that the wildtype residue VEP gives is in that
sequence at that position and stops otherwise, naming the sequence. On a transcript that is not MANE
Select their summaries say which protein was scored, and the transcript card shows it under **Protein
tools used**. When only UniProt's canonical sequence was available and VEP named no isoform, that line
and the summaries carry a warning that it may be another isoform. ClinVar's same-residue search (PS1/PM5)
also matches the residue along the MANE Select numbering ClinVar uses, and AlphaMissense on a
non-canonical transcript is marked as possibly the canonical protein's score.

**Other transcripts** on the card lists every transcript VEP reports with its
consequence and HGVS; **Rerun on this** interprets the variant again, every tool,
on the one picked, as a new job. The choice is kept with the variant (a Rerun
from the variant database stays on it) until **Rerun on the highest-impact
transcript** goes back to the automatic pick.

**VCF upload** (the file button in the input, `.vcf` or `.vcf.gz`) interprets the
first 100 variants, three at a time. A VCF with more is read in rounds: when a
round is done, **Classify next 100** (above the variant list, with the number of
records not read yet) interprets the next 100 in the same job, added to the list,
the annotated VCF and the history entry. The whole VCF is never run at once, since
this app is for in-depth interpretation, not bulk prediction. Records that cannot
be read and repeats of a variant from an earlier round do not count towards a
round, and a multi-allelic record is never split over two rounds. The round size
is `VARIANT_INTERPRETER_VCF_CHUNK` (default 100; `VCF_CHUNK` in `backend/jobs.py`),
to raise once annotation runs locally. The API is `POST /jobs/{id}/vcf/next`, which
returns `after`, the event number to follow the job's stream from
(`GET /jobs/{id}/events?after=`); a finished VCF job's `job_finished` event and
`GET /jobs/{id}` carry `remaining_records` and `chunk`. The result is a ranked list, most pathogenic first (by class, then
ClinGen points). Next to the class, the list shows what decided it under the
selected rule set: the total points for ClinGen points (BA1, stand-alone benign,
counts as −8, so the total always matches the class), or the criteria met for the
combining-rule sets, where the class does not follow from points. Clicking a
variant opens its full result, and the Toolbox follows the opened variant. One
variant failing does not stop the others. Variants are taken in file order whatever
their type: CNVs, other structural variants and tandem repeats in the same VCF are
each interpreted on their own path (see the sections above).

VCF records are read quickly: a GRCh38 VCF is taken as the variant caller wrote
it (multi-allelic records split, alleles trimmed), with no reference lookups,
since callers already write anchored, left-aligned alleles. A GRCh37/hg19 VCF has
each REF checked on GRCh37 and is lifted to GRCh38, six records at a time; single
base substitutions use Ensembl's assembly map (one quick request), other changes
VariantValidator. Variants typed in the input are always checked against the
reference and left-aligned. A variant read from a GRCh38 VCF says "taken as written
in the VCF" under its name, since its REF was not re-checked.

A job keeps running on the server when you open another one or start a new
variant: it stays at the top of the history as "Scoring", a note above the
results says it is still running (Open or Cancel), and it is saved when it
finishes. `POST /jobs/{job_id}/cancel` stops a job; removing a running job from
the history cancels it.

- **Score** gives the verdict and what is behind it: the class, an evidence summary, every tool's raw
  score (REVEL, CADD, AlphaMissense, SpliceAI, SIFT, PolyPhen-2, gnomAD, ClinVar, LitVar2) against its
  published threshold and the ACMG criterion it bears on, the criteria the rules applied, the
  papers LitVar2 links to the variant, and (collapsed) every step the job took. The evidence summary at the top shows
  which way the evidence points: the applied ACMG criteria as ClinGen points (supporting 1, moderate 2,
  strong 4, very strong 8, benign negative; Tavtigian et al. 2020) on a benign-to-pathogenic scale, and
  how many tools point pathogenic, benign or neither.
- **Toolbox** holds deeper analyses of the variant that you start with a click. They show what the change
  does, not how pathogenic it is: protein change (Biopython), ESM C variant score, SAE features and ESM3 inverse folding (Biohub), the folded protein
  (AlphaFold DB and ESMFold, wildtype vs mutant), the ClinVar/gnomAD missense
  landscape, conservation across species, UniProt features, and AlphaGenome
  REF vs ALT tracks. Tools that do not fit the variant (a missense tool on a splice
  variant, the PVS1 helper on a missense) are greyed out with the reason; `applies_to`
  on a skill and `registry.not_applicable` decide this. Tools that already ran while
  scoring (gene context, PVS1 helper, MaveDB) show that result instead of calling again.

### Request log

Every call to an outside service is logged on one line: service, method, URL, status, time taken,
retries (with the outcome of each attempt) and the error, if any. Lines go to the backend terminal and to
`backend/logs/requests.log`, which rotates at 5 MB and keeps three old files (`VARIANT_INTERPRETER_LOG_DIR` moves it).
API keys, tokens and passwords in URLs are written as `***`.

```
2026-10-09 12:03:39 WARNING ensembl  GET  -  4953 ms  retries=2 (URLError > URLError > URLError)  https://rest.ensembl.org/variation/human/rs80357906  error=URLError: ...
2026-10-09 12:03:41 INFO    ncbi     GET  200 312 ms  retries=0  https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term=...&api_key=***
```

This covers the skills' httpx client, the urllib calls in normalization (VariantValidator, Ensembl, UCSC),
and the Biohub SDK calls (logged per call, since the SDK makes its own requests).
The level is set under Request log in Settings, or with `VARIANT_INTERPRETER_LOG_LEVEL`, which wins:
`DEBUG` (every call and every retried attempt), `INFO` (every call, the default), `WARNING` (failed or
retried calls only) or `OFF`.

### Public services: terms of use

The info button next to the theme button lists every outside service, what is sent to it and what
it is used for, with a disclaimer that variant data goes to these services under their own terms
(`frontend/src/About.tsx`; keep it in line when a skill calls a new service).

Every call to a public service goes through one transport (`backend/skills/_polite.py`) that keeps
to the services' published terms:

- **User-Agent**: `auto-variant-interpreter/0.1 (…)`, plus `contact: <e-mail>` when a contact
  e-mail is set under Settings > Public services (or the environment variable
  `VARIANT_INTERPRETER_CONTACT`; `NCBI_EMAIL` as a fallback). Setting it is recommended: LOVD, NCBI and
  Ensembl ask for a way to reach you before blocking. Don't put it in `backend/.env`: a library the
  AlphaGenome skill loads rejects unknown names in that file.
- **Rate per host**, shared by all skills and jobs in the backend: LOVD 5 per second (its terms),
  NCBI E-utilities 3 per second (10 with `NCBI_API_KEY`), other NCBI services 3 per second, Ensembl
  REST 15 per second (55,000 per hour), gnomAD 10 per minute (it answers 429 above that), UCSC 1 per
  second (its REST API terms), MaveDB 2 per second (no published number, but it answers 429 and sheds
  large downloads), and 5 per second for other services that publish no limit (UniProt, EMBL-EBI,
  ClinGen, Monarch, TRExplorer). A request waits for its slot rather than being sent. Per-second limits
  are spread out evenly with 15% to spare (3 per second leave at least 0.38 s apart), because the
  service counts arrivals and the network bunches requests; per-minute budgets (gnomAD) allow a burst.
  When a service answers 429, every request to it waits (its `Retry-After`, else 2 s), not only the
  retried one. Cached answers show as `(cached)` in the request log; they were not sent.
- **Cached answers**: a public service's answer, found (200) or not found (404), is kept for 4 hours
  in `backend/.local/http_cache.sqlite` and not asked again meanwhile (LOVD asks this for entries that
  do not exist). Settings > Public services changes the hours (0 turns it off). Errors are never
  cached, keyed model APIs are never cached, and the cache key is a hash, so an API key in a URL
  is not written to disk.
- **Unreachable services are skipped**: when a service does not answer (no connection after the
  retries, a connect timeout, or a lookup that hangs until its skill times out), it is remembered as
  unreachable for an hour and every call to it in that hour fails at once with
  "databases.lovd.nl unreachable since 14:50 (ConnectError), skipped (retry after 15:50)", instead of
  each variant waiting about 30 s for the timeout. Any answer, also a 4xx or 5xx, counts as reachable.
  A slow POST (a VEP batch) does not count, nor does a slow lookup while the same host answers other
  requests. After the hour one request tries again; the others keep skipping until it gets an answer.
  Settings > Public services sets the minutes (0 turns it off; or `VARIANT_INTERPRETER_HOST_DOWN_MINUTES`)
  and lists the services skipped now, each with a Retry now button (`GET`/`DELETE /services/unreachable`).
  It is kept in memory, so restarting the backend also tries again.
- **No web pages**: only documented APIs are used, never a website's HTML.
- **VCFs in batches**: before a VCF's variants are interpreted one by one, Ensembl VEP is asked about
  all of them in POST requests of 50 variants on GRCh38 (`backend/skills/_batch.py`; Ensembl takes up
  to 200, which GRCh37 uses, but with the predictor plugins smaller requests answer in time) and gnomAD
  in one GraphQL request per 20 variants (aliased queries; gnomAD refuses more than 25). Each variant's
  answer is then used by its own VEP and gnomAD step instead of a call per variant. A VEP batch that
  Ensembl refuses (HTTP 400, as for one line it cannot read) is asked again in halves, so only the
  variant at fault is asked alone. A request with the predictor plugins that times out or gets a
  server error is asked again in halves (at the same time), down to 10 variants, and only then without
  the plugins. When a batch without the plugins gets a server error too, the batch is sent once more in
  VEP's own input format ("chrom start end ref/alt strand", the format Ensembl's GET endpoint uses); if that
  fails as well, no more batches are sent for the job. What still fails is asked one variant at a time,
  and the "Asked Ensembl VEP" line in the job's Steps says why in one sentence, with Ensembl's own error message. Each VEP answer
  from a batch is also cached as the answer for that variant alone, so reruns, the toolbox and the
  next VCF with the same variant do not ask again, and cached variants are left out of the batch. ClinVar and LOVD stay per variant: ClinVar is searched by each variant's own names
  and position window, and LOVD's API takes one search per request.
- **Ensembl VEP** gets up to 2 minutes. When it answers a server error (HTTP 500-504, usually one of
  the predictor plugins timing out on Ensembl's side), the request is tried once more after 3
  seconds, then without the plugins, so the gene, transcript and consequence still come through and
  the card says CADD, REVEL, SpliceAI and AlphaMissense are missing (rerun the tool for them).

Environment variables of the app start with `VARIANT_INTERPRETER_`; the older `AVI_` names are still
read (AVI is AlphaGenome's score, so the app no longer uses that name).

### Sources and report

Every ACMG criterion lists the records it rests on: the gnomAD variant page, the ClinVar records for PS1/PM5,
the MaveDB score set, the PubMed papers, the ClinGen, Gene2Phenotype or gnomAD page behind the PVS1 mechanism.
Each one shows the data release and when it was accessed. The registry stamps every tool result with the
access time (UTC) and the release from the skill's `data_version`: the Ensembl release from `/info/data`, the
ClinVar update date from E-utilities `einfo` (both cached for 12 hours), or a fixed `source_version` such as
gnomAD v4.1. A release that could not be looked up shows as "not reported".

**Report** under the class badge opens `GET /jobs/{id}/variants/{variant_id}/report`, a standalone HTML page
(add `?download=true` to save it). It has tabs for the three rule sets, every criterion with its sources, the
literature, the predictor scores and a filterable table of all sources. **Print / PDF** opens the browser's print
dialog with print styles, so you can save it as a PDF. **Sources CSV** and **Result JSON** download the data.
Results scored before this change have no sources until they are rescored.

### Variant database

Every interpreted variant is stored with its annotations in a SQLite database
(`backend/.local/variants.sqlite`, or `VARIANT_INTERPRETER_VARIANT_DB`; `variant_db.py`), one row per GRCh38
variant. A variant asked about again, alone or in a VCF, is **taken from the database** instead of calling every
service again (the steps say so, and the card reads "From the variant database"). Only variants run with the
same chain are reused. On first start the database is filled once from the saved jobs in the history.

- **Last update.** Each variant keeps when it was first and last annotated. In Settings (or at the top of the
  variant database) you choose after how many days its annotations count as out of date (`stale_after_days`,
  default 90; 0 turns it off); an out-of-date variant gets an **!** on its card and in the variant database.
- **Rerun.** The card's Rerun button, or Rerun selected / Rerun out of date in the variant database, annotates the
  variants again with every tool and the papers, as a new job in the history
  (`POST /variants/rerun` with `{"variant_ids": [...]}`; `POST /jobs` with `"force": true` does the same
  for any input). Rerunning failed tools only, as before, also updates the database.
- **Comment and clinical evidence.** The notepad-and-pencil button (on the card, and on each row of the Variants
  tab) opens an editor for a free-text comment, shown on the card, and clinical evidence that boosts (or lowers)
  the class: ACMG/AMP criteria with a strength for small variants (e.g. PS4 from your own probands, PP1 from
  segregation, PS3 from a functional study), or ACMG/ClinGen CNV evidence items with points for CNVs and other
  SVs (e.g. 4A +0.45). Tandem repeats take a comment only. The evidence is counted under every rule set and
  marked **manual** (✎) on the card and in the criteria; the report lists it as from "Manual (curator)" and
  the annotated VCF as `PS4_strong_manual`. A manual
  criterion replaces a rule-applied one with the same code. Under the class badge the card then says
  "Includes curator evidence" and gives the class the automatically retrieved evidence gives on its own
  ("Automatically retrieved evidence alone: Uncertain significance"). A ClinVar expert-panel class still wins. Evidence and comment stay with the variant through reruns
  (`services/manual_evidence.py`; `PUT /variants/{variant_id}/curation` with `{"comment": "...",
  "evidence": [{"code": "PS4", "strength": "strong", "note": "...", "reference": "..."}]}`).
  Evidence that does not reach the next class threshold says so on the card ("Curator evidence counted · class unchanged").
- **Manual class.** The same editor can set the class by hand (one of the five classes) with a required
  reason. The card and the variant database show it as a **manual class** next to the computed class, and it is
  kept through reruns until a curator removes it (`"override": {"classification": "Likely pathogenic",
  "reason": "..."}`; `"override": null` removes it).
- **Variant database.** A screen of its own, opened with the **Variant database** button at the top of the sidebar, above the Score/Toolbox tabs; it
  swaps the Score/Toolbox tabs for Database/Metaclassifier tabs, and **Back to analysis** (in the same spot) returns to the open job. It lists every stored variant with its type, gene, class (under the
  rule set picked in the sidebar), GRCh38 position, ClinVar, date and notes. Sort on gene, position (chromosomes
  in genome order, 1–22, X, Y, MT, then by position), class or date; an export keeps the table's order. Filter on variant type, gene and class, search
  gene, HGVS, position or comment text, and use the quick filters: Out of date, Clinical evidence, Manual class, Comment,
  Class changed (by clinical evidence), Tools failed and ClinVar differs. Click a variant to open its full
  result without calling any service (`POST /variants/{variant_id}/open`); remove one with the bin
  (`DELETE /variants/{variant_id}`). `GET /variants` returns the list.
- **Export.** The Export button above the list opens a dialog that downloads the variants that pass the filters
  (or the selected ones, when any are ticked) with their annotations, for analysis or machine-learning training
  elsewhere. Pick the format and which columns to write: by group (identifiers, gene and transcript, predictor
  scores, population frequencies, gene constraint, ClinVar and LOVD, ACMG criteria, points and classes,
  annotation details, other scores, curator notes) or, unfolded, column by column; `variant_id` is always
  written. The format and the columns left out are remembered in the browser; curator notes are off each time
  (`services/export.py`; `POST /variants/export/columns` lists the groups for the given variants;
  `POST /variants/export` with `{"variant_ids": [...] or null for all, "format": "csv" | "tsv" | "jsonl",
  "rule_set": "clingen", "columns": [...] or null for all, "include_notes": false, "full_record": true}`).
  - **CSV / TSV**: one row per variant. Identifiers (GRCh38 `variant_id`, input-build id, chrom, pos, ref,
    alt), variant type, gene, the chosen transcript and why (`transcript_basis`), MANE Select, HGVS c./p.
    (and on MANE when another transcript was used), consequence; the main scores under short names (`revel`,
    `cadd_phred`, `alphamissense`, `spliceai_max_delta`, `sift`, `polyphen2`, `phylop_100way`, `grantham`,
    `gnomad_af`, `gnomad_ac`, `gnomad_hom`, `gnomad_grpmax_faf95`, the mtDNA frequencies, gene constraint …);
    ClinVar's class, stars and review status and LOVD's classification; one column per ACMG/AMP criterion
    (`acmg_PVS1` … `acmg_BP7`) with its ClinGen points (benign negative, 0 when not met; CNVs and SVs get
    `cnv_<item>` columns with their points instead); the total points, the class from the automatically
    retrieved evidence alone (`class_auto`, `acmg_points_auto`), with curator evidence counted
    (`class_computed`) and the final class (`class`, a manual class when set), the criteria string as in the
    annotated VCF, the curator's criteria and the annotation dates. Every other score follows as
    `score_<tool>_<name>`. For training, mind that `class_auto` and the criteria columns are computed from the
    same scores, so a model trained to predict them learns the rules back; ClinVar's class or a curated
    `class` make labels independent of the features.
  - **JSON Lines**: one object per variant with the chosen columns under `row` and, unless turned off, the full
    stored result (`result`, curator evidence counted), the database entry, the case and every tool's output
    (`tool_results`).
  - **Notes** (off by default): curators' comments, evidence notes and manual-class reasons can hold patient
    context, so they are only written when this box is ticked; without it the JSON Lines also leave out the
    case's HPO terms.
- **Metaclassifier.** The Metaclassifier tab in the sidebar of the variant database screen trains a tree model on the
  variant database and shows which way each variant, a VUS above all, is likely to move, with a SHAP breakdown
  per prediction (`services/metaclassifier.py`, `metaclassifier_api.py`; needs `scikit-learn` and `shap`).
  - **Labels**: a curator's manual class first, else ClinVar's call on the exact variant (with at least 1 star by
    default). (Likely) pathogenic is 1, (likely) benign 0. VUS, conflicting calls and other ClinVar terms are not
    trained on; a manual VUS wins over a ClinVar call, so that variant is left out too.
  - **Settings**: the variant types (small variants by default), the train/test split (stratified), and the
    features, picked from the export's column groups. Defaults: predictor scores, population frequencies, gene
    constraint, consequence and variant type. Numbers are used as they are; text columns become one 0/1 feature
    per frequent value. The ClinVar/LOVD, ACMG criteria and points/classes groups (and any `score_clinvar_*` or
    similar column) are marked as leaking the label and give a warning when chosen. Advanced: random forest,
    extra trees or gradient boosting, trees, depth, leaf size, features per split, class weighting, cross-validation
    folds, random seed, missing values (median, mean or zero, from the training split only, optionally with a
    "missing" feature per column), the threshold and the band around it without a clear direction, and the ClinVar
    stars needed. Fewer than 5 of either class refuses to train; fewer than 30, unbalanced classes or a small test
    split give a warning.
  - **Result**: test-split ROC AUC, PR AUC, balanced accuracy, MCC, sensitivity, specificity, precision, Brier
    score, confusion matrix and ROC curve, cross-validated ROC AUC on the training split, a training-vs-test
    overfitting hint, and global importance (mean |SHAP| per column on the test split).
  - **Predictions**: every variant of the model's types with P(pathogenic), its direction and its largest
    contributions; filter on VUS, no label, test split or all. Open a row for a waterfall from the average
    prediction to this variant's. Random forest and extra trees explain the probability (percentage points),
    gradient boosting the log-odds.
  - **Correlations**: a Spearman heatmap of the chosen features (Feature correlations, before training, over the
    stored variants of the chosen types) and of the trained model's features on its training split, each pair over
    the variants that have both values; pairs with |ρ| ≥ 0.8 are listed, as they share their importance.
  - **Scoring elsewhere**: the scoring model, chosen in Settings › Metaclassifier (or with "Use for scoring" on a
    model in the Metaclassifier view), adds a Model column (P(pathogenic)) to the variant database and to a VCF's variant
    list, and a Metaclassifier panel with the SHAP breakdown to each variant's card in the Score tab. It is an app
    setting (`scoring_model` in settings.json), so the same in every browser and after a restart; an unsaved model is
    saved when chosen, and deleting the model clears the setting. A variant the model was trained on is marked
    "trained on": that score is in-sample, so with cross-validation the card also gives the out-of-fold probability
    (from the fold model that did not see it); test-split and benchmark variants are marked as such. Click the Model
    header (variant database or a VCF's list) to sort on P(pathogenic), most pathogenic first; unscored variants go last.
  - **Benchmark set and head-to-head comparison**: each model's own test split depends on its seed, split and the data
    at the time, so test metrics of two models are not comparable. "Make benchmark set" sets aside a fixed,
    stratified share of the labelled variants (`backend/.local/metaclassifier/benchmark.json`); models trained while
    "Keep the benchmark set out of training" is ticked (the default) never see it, in training or in their test split.
    Tick 2–4 models in the model list and Compare: all of them are scored on the same labelled variants, with today's
    labels, on either the benchmark set or every labelled variant none of them trained on (the overlap of their test
    splits, the benchmark set and variants labelled since). Variants any of the models trained on are always left
    out. The table gives each model's ROC AUC with a bootstrap 95% interval, its difference from the first model
    ticked (the reference) with a paired-bootstrap 95% interval (the same resampled variants for every model),
    PR AUC, balanced accuracy, sensitivity, specificity and Brier score, next to their ROC curves.
  - **Models**: kept in memory until saved; saved ones go to `backend/.local/metaclassifier/` (set
    `VARIANT_INTERPRETER_MODEL_DIR` to keep them elsewhere) as `<id>.avimodel` (the model) and `<id>.json` (its name,
    settings and metrics, for the list), next to `benchmark.json`. A model file is a
    pickle, so it is encrypted with the instance's secret key and only files written with the same key load
    ("Load model file"). API: `POST /metaclassifier/setup`, `POST /metaclassifier/correlation`, `GET|POST|DELETE /metaclassifier/benchmark`, `POST /metaclassifier/compare`, `POST /metaclassifier/train`, `GET /metaclassifier/models`,
    `POST /metaclassifier/models/{id}/save`, `POST /metaclassifier/models/{id}/predict`,
    `GET /metaclassifier/models/{id}/explain/{variant_id}`, `GET .../download`, `POST /metaclassifier/models/import`,
    `DELETE /metaclassifier/models/{id}`.

### Genes involved and pseudogene warnings

A CNV or SV card lists the protein-coding genes it involves at the top: whole genes (solid) and partly
overlapped or cut genes (dashed, with the end or exons hit), the clinically relevant ones first and marked:
OMIM disease genes and ClinGen haploinsufficient (losses) or triplosensitive (gains) genes. Long lists collapse behind "Show all". Dosage-sensitive genes near an SV's breakpoints are listed
as possible position effects.

Every card (only the card) warns when the gene (or, for a CNV or SV, any gene in the region, or a pseudogene itself) has a
known pseudogene or near-identical paralog, names the copies and asks for orthogonal confirmation, since
short-read NGS cannot tell the copies apart reliably. A curated list covers the genes known to cause trouble
in diagnostics (PMS2/PMS2CL, CYP21A2/CYP21A1P, SMN1/SMN2, GBA1/GBAP1, NCF1, HBA1/HBA2, STRC, CHEK2, PKD1,
IKBKG, SBDS, PTEN, SDHA, VWF, CYP2D6, OTOA, HYDIN, RHD, CYP11B1, CFC1); other genes are looked up in HGNC
(approved pseudogenes named after the gene, e.g. SDHAP1), within HGNC's rate limit and cached
(`services/pseudogenes.py`).

The stored results, tool outputs and comments are encrypted like the history (see Local use and data
security); gene, HGVS, class and dates are kept readable for the filters.

### Annotated VCF

**Annotated VCF** (above the variant list of a VCF job; not offered for single variants) downloads
`GET /jobs/{id}/annotated.vcf` (`?rule_set=` picks the rule set, as for the report). It is your VCF with
its header and records unchanged, and these INFO fields added and declared in the header
(`services/annotated_vcf.py`):

- `VI_ACMG_CLASS`, `VI_ACMG_CRITERIA` (e.g. `PM2_supporting|PP3_strong`), `VI_ACMG_POINTS`, and
  `VI_ACMG_RULES_CLASS` / `VI_ACMG_CLASSIFIED_BY` (they differ when a ClinVar expert panel class was adopted).
- `VI_VARIANT` (the GRCh38 variant that was interpreted, after liftover), `VI_GENE`, `VI_HGVSC`, `VI_HGVSP`,
  `VI_CONSEQUENCE`, and `VI_FAILED_TOOLS`.
- One field per score the tools returned, named after the tool and score, e.g. `VI_REVEL_missense_score`,
  `VI_CADD_PHRED`, `VI_gnomAD_v4_allele_frequency`, `VI_SpliceAI_max_delta_score`. Its type is Integer, Float or
  String depending on the values, and its description gives the threshold the tool was read against.

- For CNVs, other SVs and tandem repeats: `VI_SV_GENES` (protein-coding genes overlapped, or at a breakpoint;
  the first 100), `VI_SV_GENE_COUNT`, `VI_OMIM_MORBID_GENES`, `VI_REPEAT_LOCUS`, and each tool's one-line finding
  (`VI_clingen_cnv_summary`, `VI_gnomad_sv_summary`, `VI_decipher_cnv_summary`, ...), since their evidence is
  mostly overlaps rather than single scores. Their criteria carry points: `2A(+1)|3C(+0.9)`.

All fields are `Number=A`: one value per ALT allele, `.` for an allele with no result (or a `*` allele). Text is plain
ASCII (`≥` becomes `>=`), spaces become `_`, and `;`, `=`, `,` and `%` are percent-encoded. Fields from an earlier run (`VI_*`) are replaced.
Only the records that were read are written (the rounds interpreted so far). VCF jobs saved before this change
did not keep their records, so they get a GRCh38 VCF of their interpreted variants instead (SVs as
symbolic records with `SVTYPE`, `END` and `SVLEN`, tandem repeats as VCF 4.4 `<CNV:TR>` records with `RUS`/`RUC`,
which the app reads back).

### Sharing an analysis

**Share analysis** (above the results of a finished job) downloads the whole analysis as one zip, so colleagues
can see every tool's result without running the tools again (`services/share.py`, `GET /jobs/{id}/share`):

- `analysis.json`: the results (classes and criteria as you see them, curator evidence counted), each variant's
  case, every scoring tool's result, the Toolbox runs with their arguments, and the steps.
- `index.html` and `reports/`: each variant's report and a page with every tool's result (tables, images,
  ESM alignments, 3D views), readable in a browser without the app.

In another copy of the app, **Open shared analysis** in the sidebar (`POST /jobs/import`, the zip or its
`analysis.json`) opens it as a finished job in the history, marked with a share icon. The Score and Toolbox tabs
show it as exported; no tool is run, and the colleague's variant database (and their own curation of the same
variant) is not changed. New Toolbox runs and reruns of failed tools work on it, since each variant's case is
included. Curator comments, evidence notes, the reason for a manual class and the HPO terms can hold patient
context, so they are only included when **Include curator notes** is ticked; the curator's criteria and manual
class are counted either way. The VCF's sample columns (genotypes) are never included.

The Toolbox now also shows the results a job already holds (earlier Toolbox runs, and the scoring tools' results
for Toolbox tools) when it opens, instead of an empty card (`GET /jobs/{id}/tools/results`).

### Local use and data security

The app is meant to run on your own computer: there is no sign-in, and the backend (uvicorn) and the
frontend (Vite) listen on localhost only, so other machines cannot reach them. Keep it that way; anyone who
can open the app can change Settings and read saved results.

API keys entered in Settings are stored encrypted in `backend/.local/settings.json`, and every saved job in
`backend/.local/history/` (the variants, genes and results read from a VCF, and the file name) is encrypted
the same way, as are the results, tool outputs, comments and evidence notes in the variant database, with owner-only file permissions. The encryption key is `VARIANT_INTERPRETER_SECRET_KEY` (any passphrase) when
set, else `backend/.local/secret.key`, created on first start with owner-only permissions. Keys and jobs saved
before encryption are encrypted on the next start; a job that can't be decrypted because the key changed is
skipped. The uploaded VCF itself is not kept (a large upload passes through a temporary file that is removed after reading); a VCF
job's records not read yet are kept beside it as `<id>.rest` (gzipped, encrypted the same way) for **Classify next**, and removed
with the job. This protects copied or backed-up files; anyone who
can read both the data and the key file can still read them, so for real protection set `VARIANT_INTERPRETER_SECRET_KEY` from
outside the machine's disk (e.g. typed in when starting the backend) and keep `.local/` out of backups you
share. The request log (`backend/logs/`) holds the URLs of database calls, which include variant positions but
never keys; set the log level to Off or Warnings if that matters.

## Adding a skill

Add a module to `backend/skills/` with a `Skill` subclass (see `base.py` and
`gnomad.py`): a `name`, a `description`, optional extra
`parameters`, any `required_secrets`, and an async `run()` that returns
`Evidence`. It is picked up on restart; list it under `prefetch:` in a chain to run it for every variant. Raw numbers
go in `Evidence.scores` (see `skills/base.py`, `Score`) so they appear on the
Score tab. Set `toolbox = True` to put it in the Toolbox tab instead (see
below). Settings lists only optional skills, the ones that need setup first
(`required_secrets`, `required_packages`, or `data_files` with a `missing_files()`
check), and shows whether each is active or what it still needs.

Current skills (the Toolbox ones are described below): `ensembl_vep` (gene, HGVS, consequence, predictor scores),
`gnomad` (population frequency), `clinvar` (existing classifications),
`pubmed_literature` (LitVar2, abstracts from NCBI Entrez) and `alphagenome_avi` (AlphaGenome Variant
Impact score from the AlphaGenome Atlas). `NCBI_API_KEY` and `NCBI_EMAIL` are
not needed; set them in `backend/.env` only to raise NCBI rate limits (they are not in Settings).

Three more run in the default chain and also appear in the Toolbox. None needs a key.

- `gene_context`: gnomAD v4 gene constraint (LOEUF, pLI, missense Z), ClinGen
  dosage (haploinsufficiency score) and gene-disease validity, Monarch causal
  gene-disease links and the Gene2Phenotype disease mechanism. It decides
  whether loss of function is a disease mechanism from the first source that
  establishes it: ClinGen dosage (HI 3, or 30 recessive), an established
  recessive disease, Gene2Phenotype "loss of function" (moderate or better),
  at least 3 ClinVar P/LP nonsense or frameshift variants in the gene (1+ star),
  and only then gnomAD constraint (flagged in PVS1). The source is stored for
  `pvs1_helper` and named in the PVS1 rationale. The ClinGen and Gene2Phenotype
  files are downloaded once and cached for a day.
- `mavedb_functional`: looks the SNV up in the ClinGen Allele Registry, then
  asks MaveDB `GET /clingen-alleles/{CAid}/measurements` for every assay that
  measured it (or, at protein level, the same amino-acid change), each with the
  calibrated class MaveDB gives it. A calibrated exact match carries the
  calibration's PS3 or BS3 strength (not research-use-only calibrations);
  same-amino-acid matches are context only. Shows where the score falls in the
  distribution of the first assay that measured the variant. One MaveDB request
  per variant, two when it was measured. (MaveDB 2026.3.0 removed the old
  `POST /variants/clingen-allele-id-lookups` on 15 Oct 2026; it answers 405.)
- `pvs1_helper`: the ClinGen SVI PVS1 decision tree (Abou Tayoun et al. 2018)
  for stop-gained, frameshift, canonical splice and start-lost variants. It
  rebuilds the mutant coding sequence from the Ensembl transcript to find the
  new stop, predicts NMD (stop more than 50 nt before the last exon junction),
  computes how much protein is lost, checks whether a skipped exon keeps the
  frame, and suggests a strength. It does not know gene-specific expert-panel
  rules or whether the lost region is critical.
  Skills can list other skills under `wants` (run first if possible, failure
  is fine) as well as `needs` (must succeed).

### AlphaGenome AVI

Needs alphagenome 0.9.0 or newer, the first release with the Atlas client
(`pip install -U "alphagenome>=0.9.0"`, Python 3.10+; also in requirements.txt), and an AlphaGenome API key
as `ALPHAGENOME_API_KEY`, in Settings or `backend/.env`. The key is only read
from there, never stored in code. For each GRCh38 single-nucleotide variant the
skill asks the Atlas for `AVI_SCORE` and `AVI_SCORE_FEATURE_IMPORTANCE` and
reports the Phred score (20 = top 1% of all possible SNVs), the raw score, and
the modality that drives it (splicing, AlphaMissense, expression, ...). Indels
are skipped because the Atlas only covers SNVs. The AlphaGenome AVI score is listed with the other
scores on the Score tab; it is not calibrated for ACMG, so no rule uses it.

## Toolbox

A Toolbox item is an ordinary skill with `toolbox = True`. The Toolbox only shows tools that can run: one with a missing key or package stays hidden until it is set up (Settings lists what each needs). Besides `scores` it
returns `views` (see `View` in `skills/base.py`): tables, line charts, PNG
images, bar charts, protein alignments (`alignment`), protein feature maps (`track`), variant lollipop plots
(`lollipop`, Plotly), REF/ALT genome tracks
(`genome_tracks`, drawn with Plotly) or standalone HTML pages (shown in a
sandboxed iframe), which the Toolbox tab renders. It does not
run in the chain; the tab calls `POST /jobs/{job_id}/tools/{name}` with the
variant and arguments, and the result is cached per job. Skills listed in
`needs` run first when they have not (the protein tools need `ensembl_vep` for
the protein ID, residue and UniProt accession). A chain can still run a
toolbox skill by listing it under `prefetch:`. Enum parameters appear as a dropdown;
`labels` gives them display names.

Tool names, scores, ACMG codes, table headers and chart axes have tooltips
(hover, or tap on a phone). The texts live in `frontend/src/glossary.ts`:
`TOOL_HELP` per Toolbox skill and `TERMS` for everything else, matched to
labels by `explain()`; add an entry there when a new tool or score appears.

- `protein_change`: wildtype vs mutant residue (Grantham distance, BLOSUM62,
  volume, charge, Kyte-Doolittle hydropathy, polarity), ProtParam on the 31
  residues around it (pI, net charge, GRAVY, instability, secondary-structure
  propensity) and the hydropathy profile. Needs `biopython`. The protein
  sequence comes from Ensembl (UniProt as fallback). Missense only.
- `protein_structure`: the AlphaFold DB model coloured by pLDDT with the residue
  marked, and ESMFold folds of 101 residues around it, wildtype and mutant,
  superposed, with CA RMSD (whole window and within 5 residues) and pLDDT per
  residue. Both are drawn with py3Dmol (`structure_view()` in
  `skills/protein_structure.py` returns the view, so the same picture works in
  a notebook with `.show()`); the page loads 3Dmol.js from jsDelivr. The
  viewer follows the app's light/dark theme, also when you switch it while a
  structure is open (the rotation is kept). With
  `BIOHUB_API_KEY` set and `esm` installed the folds come from ESMFold2 (fast)
  on the Biohub Platform; otherwise from the public ESM Atlas ESMFold API.
  `ESMFOLD_URL` (Settings), a server that takes a sequence and returns a PDB,
  overrides both. If folding fails, the AlphaFold part still shows.
- `alphagenome_plots`: AlphaGenome `predict_variant` on 1 Mb around the
  variant for one tissue (dropdown), RNA-seq and splice-site usage. The tracks
  that change most are drawn with Plotly (REF grey, ALT red, one row per track,
  shared zoomable x-axis, variant as a dashed line, Ensembl canonical
  transcripts underneath), following the approach of molgenis/interAGt, and
  listed in a table. Uses `ALPHAGENOME_API_KEY`.
- ESM tools on the [Biohub Platform](https://biohub.ai/esm/protein/about)
  (EvolutionaryScale's ESM models, formerly the Forge API). They run remotely,
  so nothing is downloaded, but need `BIOHUB_API_KEY` (create one at
  https://biohub.ai/developer-console/api-keys) and the `esm` SDK
  (`pip install esm`, which brings PyTorch). The calls live in
  `skills/biohub.py`.
  - `esm_variant_score`: masks the residue and asks ESM C (dropdown: 600M,
    6B or 300M) for the log-likelihood ratio of mutant vs wildtype, plus the
    LLR of all 19 substitutions as a bar chart, with the ESM1b cut-off of -7.5
    (Brandes et al. 2023) as a rough guide. Proteins longer than 2046 residues
    are scored on a window around the change.
  - `esm_sae_features`: runs wildtype and mutant through ESM C 6B with its
    sparse autoencoder (layer 60, 16,384 features) and lists the features
    active at the residue, with Biohub's generated descriptions, marking which
    the change removes, adds or weakens; charts how far along the protein the
    representation changes and the most affected feature in wildtype vs
    mutant. The descriptions are hypotheses, and the tool is context only.
  - `esm_inverse_folding`: takes the AlphaFold DB backbone of 301 residues
    around the change and asks ESM3 for the LLR of the residue given the
    structure (compared with sequence alone), and redesigns the sequence for
    the backbone four times, shown as an alignment: whether the designs keep
    the wildtype residue, and how much native sequence they recover.
    Only BIOHUB_API_KEY is needed: the score uses `esm3-open`. Biohub's
    inverse_fold endpoint only runs on the larger ESM3 models (esm3-medium-2024-08,
    esm3-small-2024-08, esm3-large-2024-03, ...), which many keys can't use. The
    first of those your key may use designs the sequences; when none is
    available, the designs are decoded in the app from `esm3-open`'s
    structure-conditioned logits instead (8 rounds of unmasking the positions it
    is most sure of, sampling at temperature 0.7, as ESM3's own iterative
    decoding does). The alignment caption names which was used. If inverse
    folding fails altogether, the structure-conditioned score is still shown,
    with the reason the designs are missing.
- `missense_landscape`: all ClinVar missense variants of the gene (NCBI
  E-utilities) above the axis, coloured by classification, and gnomAD v4
  missense below it, as a Plotly lollipop plot with the UniProt domains on the
  axis. It opens on ±25 residues around the variant (buttons switch to ±50, ±100
  or the whole protein). Counts what is near the residue: the same amino-acid change already
  pathogenic (PS1 context), another pathogenic missense at the residue (PM5),
  pathogenic and benign missense within 10 residues (PM1), and gnomAD missense
  nearby. ClinVar records are paged from NCBI's search history in pages of
  500 (up to 40,000, enough for TTN); a page that keeps failing is skipped
  and the plot caption and summary say "ClinVar incomplete: X of Y loaded"
  with the reason. Large genes take many NCBI requests; an `NCBI_API_KEY`
  speeds it up and avoids NCBI's rate limit.
- `conservation`: for missense changes, Ensembl Compara orthologues in a
  panel from chimpanzee to yeast aligned to the human protein, shown as an
  alignment window around the residue (which species keep the wildtype,
  whether any naturally has the mutant residue), plus a conservation profile
  along the whole protein. For any GRCh38 variant, phyloP and phastCons
  (100 vertebrates, UCSC API) at and around the position.
- `uniprot_features`: the UniProtKB entry for the transcript's Swiss-Prot
  accession. Lists domains, regions, active and binding sites, modified
  residues, disulfide bonds, natural variants and mutagenesis results at the
  residue and within 10 residues, draws a domain map of the protein, and shows
  the AlphaFold model in py3Dmol coloured by domain with the sites as sticks.

## Changing the chain

Edit `backend/agents/chains/default.yaml`, or copy it to a new file to make
another chain (it appears in `GET /chains`; a job can pick it with `chain`).
A chain is a name, a description and the skills under `prefetch:`, run in
that order; the rules then score their results.

## Tests

From `backend/` (offline; HTTP is faked):

```
python -m unittest tests.test_normalization tests.test_agents_skills tests.test_toolbox tests.test_gene_tools tests.test_acmg_rules tests.test_cnv tests.test_decipher_cnv tests.test_population_files tests.test_omim tests.test_sv tests.test_tr
```
