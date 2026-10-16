# Auto variant interpreter

Prototype of a variant interpretation suite built from pluggable skills. ACMG
criteria are applied by fixed rules; an LLM only summarises the literature.

**For academic, non-commercial use only.** Many of the services and data sets it uses (see the info
button in the app, or [Public services: terms of use](#public-services-terms-of-use)) are free for
academic research only; commercial use needs a licence from each of them. It is a research prototype,
not a medical device.

```
input (variant text)
  → normalization (core, always on)      backend/normalization/
  → prefetch skills (no LLM)             backend/skills/
  → ACMG criteria by rules               backend/services/acmg_rules.py
  → ACMG class from the criteria         backend/services/acmg_scorer.py
  → literature summary (the only LLM step) backend/agents/chains/default.yaml
  → per-job event stream to the UI       backend/jobs.py
```

## ACMG criteria by rules

No model decides the classification. The model only reads
the PubMed abstracts and reports, per paper, the facts the rules count. Papers
come from NCBI's LitVar2 only, which text-mines PubMed abstracts and PMC full
texts for every notation of a variant. The variant is looked up by rsID, else by
gene plus c. or p. HGVS; the newest papers it links (10 by default) are read from
PubMed. There is no free-text PubMed search: it matched HGVS poorly and fell back
to papers on the gene. The literature section shows the LitVar2 variant and links
to its papers on PubMed.
`services/acmg_rules.py` applies each criterion when the evidence passes a
threshold (all in `RULES` at the top of that file). Every criterion carries its
source, the guideline it follows, and a note where it departs from it; the
Score tab shows all three. Each line of evidence counts once: all predictors
together give one PP3 or BP4, MaveDB and the papers together one PS3 or BS3.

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
| PP3 / BP4, once | missense: REVEL (else CADD) levels; any variant: SpliceAI ≥ 0.2 for PP3, ≤ 0.1 for BP4; no PP3 on top of PVS1 | ACMG 2015 ("used only once"), Pejaver 2022, Walker 2023 |
| PS3 / BS3, once | strongest of: a calibrated MaveDB assay of this variant; papers with a functional study (supporting, since assay validation cannot be checked from an abstract) | ACMG 2015, Brnich 2019 |
| PS4 | two or more unrelated affected patients across the papers, de novo probands excluded, if PM2 is met: moderate | ACMG 2015 note 2 |
| PS2 / PM6 | reported de novo, parentage confirmed / assumed; `clingen`: 1 point per confirmed, 0.5 per assumed (0.5 supporting, 1 moderate, 2 strong, 4 very strong) | ACMG 2015, ClinGen SVI de novo |
| PP1 | informative segregating meioses: 3 supporting, 5 moderate, 7 strong | ACMG 2015, Jarvik & Browning 2016 |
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

Criteria that need case data or curation (PM3/BP2, BS4, PP4, BS2,
PM1, BP3, BP5, BP7) are listed as not evaluated. Literature
counts come from abstracts read by a model and may count the same patient
twice; the result says to check the papers.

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

A VCF is read in file order, like any other: the first 100 distinct variants are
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
the input build and the history; model, skills and keys are under the
cogwheel at the bottom of the sidebar.

Every finished job is saved on the backend (one JSON file per job in
`backend/.local/history/`, or `VARIANT_INTERPRETER_HISTORY_DIR`) and listed in the sidebar
history, newest first, with its gene, protein change and class. Clicking one
reopens it exactly as it ran, also after a restart, and the Toolbox works on it
again. `GET /history` lists them and `DELETE /history/{job_id}` removes one.
**Failed tools** (a public service such as Ensembl briefly down) are listed at
the top of the variant card, each with a Rerun button (and Rerun all). A rerun
also reruns failed tools it depends on or that depend on it, runs tools that
were skipped for lack of input (no gene without VEP), and rescores the variant;
the papers and the model's review are kept as they were.
`POST /jobs/{job_id}/variants/{variant_id}/rerun` with `{"skills": [...]}`
(empty: all failed).

When **Ensembl's sequence service** is down, reference bases for normalization
and the PVS1 helper's coding sequence come from the UCSC Genome Browser API
(same GRCh38/GRCh37 genome; the CDS is assembled from the Ensembl exon
coordinates, and the PVS1 steps say so), and the protein sequence from UniProt.

The card names the **reference transcript** of the c. and p. notation: the MANE
Select transcript (RefSeq NM_ and Ensembl ENST, same sequence) when there is one;
otherwise the transcript VEP picked and why, flagged as not MANE Select.

**VCF upload** (the file button in the input, `.vcf` or `.vcf.gz`) interprets at
most the first 100 variants, three at a time; with more, a warning says only the
first 100 are used (this app is for in-depth interpretation, not bulk
prediction). The result is a ranked list, most pathogenic first (by class, then
ClinGen points). Next to the class, the list shows what decided it under the
selected rule set: the total points for ClinGen points (BA1, stand-alone benign,
counts as −8, so the total always matches the class), or the criteria met for the
combining-rule sets, where the class does not follow from points. Clicking a
variant opens its full result, and the Toolbox follows the opened variant. One
variant failing does not stop the others. The first 100 are taken in file order whatever
their type: CNVs, other structural variants and tandem repeats in the same VCF are
each interpreted on their own path (see the sections above).

VCF records are read quickly: a GRCh38 VCF is taken as the variant caller wrote
it (multi-allelic records split, alleles trimmed), with no reference lookups,
since callers already write anchored, left-aligned alleles. A GRCh37/hg19 VCF has
each REF checked on GRCh37 and is lifted to GRCh38, six records at a time; single
base substitutions use Ensembl's assembly map (one quick request), other changes
VariantValidator. Variants typed in the input are always checked against the
reference and left-aligned.

A job keeps running on the server when you open another one or start a new
variant: it stays at the top of the history as "Scoring", a note above the
results says it is still running (Open or Cancel), and it is saved when it
finishes. `POST /jobs/{job_id}/cancel` stops a job; removing a running job from
the history cancels it.

- **Score** gives the verdict and what is behind it: the class, an evidence summary, every tool's raw
  score (REVEL, CADD, AlphaMissense, SpliceAI, SIFT, PolyPhen-2, gnomAD, ClinVar, LitVar2) against its
  published threshold and the ACMG criterion it bears on, the criteria the rules applied, a short
  literature summary with each paper's stance, and (collapsed) every step the job took. The evidence summary at the top shows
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
the LLM requests and the Biohub SDK calls (logged per call, since the SDK makes its own requests).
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
  cached, LLM and keyed model APIs are never cached, and the cache key is a hash, so an API key in a URL
  is not written to disk.
- **No web pages**: only documented APIs are used, never a website's HTML.
- **VCFs in batches**: before a VCF's variants are interpreted one by one, Ensembl VEP is asked about
  all of them in POST requests of 50 variants (`backend/skills/_batch.py`; Ensembl takes up to 200,
  but with the predictor plugins smaller requests answer in time) and gnomAD in one GraphQL request
  per 20 variants (aliased queries; gnomAD refuses more than 25). Each variant's answer is then used
  by its own VEP and gnomAD step instead of a call per variant; a batch that fails falls back to one
  call per variant. ClinVar and LOVD stay per variant: ClinVar is searched by each variant's own names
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
  Variants tab) you choose after how many days its annotations count as out of date (`stale_after_days`,
  default 90; 0 turns it off); an out-of-date variant gets an **!** on its card and in the Variants tab.
- **Rerun.** The card's Rerun button, or Rerun selected / Rerun out of date in the Variants tab, annotates the
  variants again with every tool, the papers and the model, as a new job in the history
  (`POST /variants/rerun` with `{"variant_ids": [...]}`; `POST /jobs` with `"force": true` does the same
  for any input). Rerunning failed tools only, as before, also updates the database.
- **Comment and clinical evidence.** The notepad-and-pencil button (on the card, and on each row of the Variants
  tab) opens an editor for a free-text comment, shown on the card, and clinical evidence that boosts (or lowers)
  the class: ACMG/AMP criteria with a strength for small variants (e.g. PS4 from your own probands, PP1 from
  segregation, PS3 from a functional study), or ACMG/ClinGen CNV evidence items with points for CNVs and other
  SVs (e.g. 4A +0.45). Tandem repeats take a comment only. The evidence is counted under every rule set and
  marked **manual** (✎) on the card and in the criteria; the report lists it as from "Manual (curator)" and
  the annotated VCF as `PS4_strong_manual`. A manual
  criterion replaces a rule-applied one with the same code, and the card shows the rules' own class next to
  it. A ClinVar expert-panel class still wins. Evidence and comment stay with the variant through reruns
  (`services/manual_evidence.py`; `PUT /variants/{variant_id}/curation` with `{"comment": "...",
  "evidence": [{"code": "PS4", "strength": "strong", "note": "...", "reference": "..."}]}`).
- **Variants tab.** The third sidebar tab lists every stored variant with its type, gene, class (under the
  rule set picked in the sidebar), ClinVar, date and notes. Filter on variant type, gene and class, search
  gene, HGVS, position or comment text, and use the quick filters: Out of date, Clinical evidence, Comment,
  Class changed (by clinical evidence), Tools failed and ClinVar differs. Click a variant to open its full
  result without calling any service (`POST /variants/{variant_id}/open`); remove one with the bin
  (`DELETE /variants/{variant_id}`). `GET /variants` returns the list.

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
Only the records that were read are written (up to the 100-variant cap). VCF jobs saved before this change
did not keep their records, so they get a GRCh38 VCF of their interpreted variants instead (SVs as
symbolic records with `SVTYPE`, `END` and `SVLEN`, tandem repeats as VCF 4.4 `<CNV:TR>` records with `RUS`/`RUC`,
which the app reads back).

### Local use and data security

The app is meant to run on your own computer: there is no sign-in, and the backend (uvicorn) and the
frontend (Vite) listen on localhost only, so other machines cannot reach them. Keep it that way; anyone who
can open the app can change Settings and read saved results.

API keys entered in Settings are stored encrypted in `backend/.local/settings.json`, and every saved job in
`backend/.local/history/` (the variants, genes and results read from a VCF, and the file name) is encrypted
the same way, as are the results, tool outputs, comments and evidence notes in the variant database, with owner-only file permissions. The encryption key is `VARIANT_INTERPRETER_SECRET_KEY` (any passphrase) when
set, else `backend/.local/secret.key`, created on first start with owner-only permissions. Keys and jobs saved
before encryption are encrypted on the next start; a job that can't be decrypted because the key changed is
skipped. The uploaded VCF itself is not kept (a large upload passes through a temporary file that is removed after reading). This protects copied or backed-up files; anyone who
can read both the data and the key file can still read them, so for real protection set `VARIANT_INTERPRETER_SECRET_KEY` from
outside the machine's disk (e.g. typed in when starting the backend) and keep `.local/` out of backups you
share. The request log (`backend/logs/`) holds the URLs of database calls, which include variant positions but
never keys; set the log level to Off or Warnings if that matters.

## Choosing a model

The model only writes the literature summary: at most two sentences citing
the PMIDs, plus each paper's stance. It sees only the annotation and the
PubMed results, and is skipped when no paper was found. Two providers are supported, both through the
OpenAI Chat Completions API. Pick one under Settings > Model (or `LLM_PROVIDER=openai|local` in
`backend/.env`), then press Test connection: it sends the model a one-word prompt and lists the
models a local server has. Chains ask for `llm: default`, which is the provider picked there.

| Provider | Model | Server address | Key |
|---|---|---|---|
| OpenAI API | e.g. `gpt-5`, `gpt-5-mini` | (fixed: api.openai.com) | `OPENAI_API_KEY` |
| Local LLM: Ollama | your local tag, e.g. `gemma4:e4b` | `http://localhost:11434/v1` | none |
| Local LLM: LM Studio | the loaded model's name | `http://localhost:1234/v1` | none |
| Local LLM: vLLM / llama.cpp | served model name | `http://localhost:8000/v1` / `:8080/v1` | `LOCAL_LLM_API_KEY` if the server asks |

Without any model configured, a job still classifies the variant and lists
the papers; only the summary is missing.

Built for small local models: the agent gets only the evidence named under
`context:` in the chain, tool calls that a model writes as JSON text are
recovered, and structured output is validated and retried.

## Adding a skill

Add a module to `backend/skills/` with a `Skill` subclass (see `base.py` and
`gnomad.py`): a `name`, a `description` the model reads, optional extra
`parameters`, any `required_secrets`, and an async `run()` that returns
`Evidence`. It is picked up on restart and becomes available to any agent that lists it under `skills:`. Raw numbers
go in `Evidence.scores` (see `skills/base.py`, `Score`) so they appear on the
Score tab. Set `toolbox = True` to put it in the Toolbox tab instead (see
below). Settings lists only optional skills, the ones that need setup first (and the LLM literature summary, which needs a working model)
(`required_secrets`, `required_packages`, or `data_files` with a `missing_files()`
check), and shows whether each is active or what it still needs.

Current skills (the Toolbox ones are described below): `ensembl_vep` (gene, HGVS, consequence, predictor scores),
`gnomad` (population frequency), `clinvar` (existing classifications),
`pubmed_literature` (LitVar2, abstracts from NCBI Entrez) and `alphagenome_avi` (AlphaGenome Variant
Impact score from the AlphaGenome Atlas). `NCBI_API_KEY` and `NCBI_EMAIL` are
not needed; set them in `backend/.env` only to raise NCBI rate limits (they are not in Settings).

Three more run before the agents and also appear in the Toolbox. None needs a key.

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
the protein ID, residue and UniProt accession). An agent can still use a
toolbox skill if a chain lists it. Enum parameters appear as a dropdown;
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
Each agent has a system prompt, a profile, its skills, `max_steps`, and an
optional structured `output` (see `backend/agents/outputs.py`).

## Tests

From `backend/` (offline; HTTP and LLMs are faked):

```
python -m unittest tests.test_normalization tests.test_agents_skills tests.test_toolbox tests.test_gene_tools tests.test_acmg_rules tests.test_cnv tests.test_decipher_cnv tests.test_population_files tests.test_omim tests.test_sv tests.test_tr
```
