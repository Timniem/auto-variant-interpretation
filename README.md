# Auto variant interpreter

Prototype of a variant interpretation suite built from pluggable skills. ACMG
criteria are applied by fixed rules; an LLM only summarises the literature.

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
the PubMed abstracts and reports, per paper, the facts the rules count.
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
| PVS1 | the PVS1 helper's strength when loss of function is a mechanism (flagged when that rests on gnomAD constraint alone); one step lower when unclear (flagged); not when it is not | ACMG 2015, Abou Tayoun 2018 |
| PP3 / BP4, once | missense: REVEL (else CADD) levels; any variant: SpliceAI ≥ 0.2 for PP3, ≤ 0.1 for BP4; no PP3 on top of PVS1 | ACMG 2015 ("used only once"), Pejaver 2022, Walker 2023 |
| PS3 / BS3, once | strongest of: a calibrated MaveDB assay of this variant; papers with a functional study (supporting, since assay validation cannot be checked from an abstract) | ACMG 2015, Brnich 2019 |
| PS4 | two or more unrelated affected patients across the papers, de novo probands excluded, if PM2 is met: moderate | ACMG 2015 note 2 |
| PS2 / PM6 | reported de novo, parentage confirmed / assumed; `clingen`: 1 point per confirmed, 0.5 per assumed (0.5 supporting, 1 moderate, 2 strong, 4 very strong) | ACMG 2015, ClinGen SVI de novo |
| PP1 | informative segregating meioses: 3 supporting, 5 moderate, 7 strong | ACMG 2015, Jarvik & Browning 2016 |
| PS1 / PM5, one | ClinVar records (1+ star) changing the same residue: same amino-acid change, different nucleotide (PS1 strong) or another missense (PM5 moderate); one step lower unless the record is Pathogenic with 2+ stars; not when SpliceAI predicts a splice effect | ACMG 2015, Walker 2023 |
| PM4 | in-frame insertion or deletion, or stop loss (repeat regions not checked) | ACMG 2015 |
| PP2 | missense in a gene with gnomAD missense Z ≥ 3.09 (whether missense is a common mechanism is not checked, flagged) | ACMG 2015 |

ClinVar's own classification of the variant is shown under ours and is not
counted (ClinGen SVI retired PP5/BP6, Biesecker 2018). When a reviewed ClinVar
call (2+ stars, no conflicts) points another way, the result says so and asks
to review the submissions.

Criteria that need case data or curation (PM3/BP2, BS4, PP4, BS2,
PM1, BP3, BP5, BP7) are listed as not evaluated. Literature
counts come from abstracts read by a model and may count the same patient
twice; the result says to check the papers.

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
`backend/.local/history/`, or `AVI_HISTORY_DIR`) and listed in the sidebar
history, newest first, with its gene, protein change and class. Clicking one
reopens it exactly as it ran, also after a restart, and the Toolbox works on it
again. `GET /history` lists them and `DELETE /history/{job_id}` removes one.

- **Score** gives the verdict and what is behind it: the class, an evidence summary, every tool's raw
  score (REVEL, CADD, AlphaMissense, SpliceAI, SIFT, PolyPhen-2, gnomAD, ClinVar, PubMed) against its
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
  on a skill and `registry.not_applicable` decide this.

## Choosing a model

The model only writes the literature summary: at most two sentences citing
the PMIDs, plus each paper's stance. It sees only the annotation and the
PubMed results, and is skipped when no paper was found. Agents name an LLM profile (`llm: default`). Profiles live in Settings in the
sidebar, or in `backend/.env`:

| Setup | API style | Model | Base URL | Key |
|---|---|---|---|---|
| Anthropic | anthropic | `claude-opus-5-5` | | `ANTHROPIC_API_KEY` |
| OpenAI | openai | e.g. `gpt-5` | | `OPENAI_API_KEY` |
| Ollama / local Gemma | openai | your local tag | `http://localhost:11434/v1` | none |
| vLLM, llama.cpp, LM Studio | openai | served model name | that server's `/v1` URL | usually none |

Without any model configured, a job still classifies the variant and lists
the papers; only the summary is missing.

Built for small local models: the agent gets only the evidence named under
`context:` in the chain, tool calls that a model writes as JSON text are
recovered, and structured output is validated and retried.

## Adding a skill

Add a module to `backend/skills/` with a `Skill` subclass (see `base.py` and
`gnomad.py`): a `name`, a `description` the model reads, optional extra
`parameters`, any `required_secrets`, and an async `run()` that returns
`Evidence`. It is picked up on restart, shown in Settings with its key fields,
and becomes available to any agent that lists it under `skills:`. Raw numbers
go in `Evidence.scores` (see `skills/base.py`, `Score`) so they appear on the
Score tab. Set `toolbox = True` to put it in the Toolbox tab instead (see
below).

Current skills (the Toolbox ones are described below): `ensembl_vep` (gene, HGVS, consequence, predictor scores),
`gnomad` (population frequency), `clinvar` (existing classifications),
`pubmed_literature` (NCBI Entrez) and `alphagenome_avi` (AlphaGenome Variant
Impact score from the AlphaGenome Atlas). `NCBI_API_KEY` and `NCBI_EMAIL` are
optional and raise NCBI rate limits.

Three more run before the agents and also appear in the Toolbox. None needs a key.

- `gene_context`: gnomAD v4 gene constraint (LOEUF, pLI, missense Z), ClinGen
  dosage (haploinsufficiency score) and gene-disease validity, and Monarch
  causal gene-disease links. From these it decides whether loss of function is
  the likely disease mechanism and stores that for `pvs1_helper`. The two
  ClinGen files are downloaded once and cached for a day.
- `mavedb_functional`: looks the SNV up in the ClinGen Allele Registry, then
  asks MaveDB for every assay that measured it (or the same amino-acid change),
  and classifies the score with the assay's primary calibration. A calibrated
  exact match carries the calibration's PS3 or BS3 strength; same-amino-acid
  matches are context only. Shows where the score falls in the assay's
  distribution.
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
are skipped because the Atlas only covers SNVs. AVI is listed with the other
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
  a notebook with `.show()`); the page loads 3Dmol.js from jsDelivr. With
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
    `ESM3_MODEL` in Settings picks another ESM3 model (default `esm3-open`).
- `missense_landscape`: all ClinVar missense variants of the gene (NCBI
  E-utilities) above the axis, coloured by classification, and gnomAD v4
  missense below it, as a Plotly lollipop plot with the UniProt domains on the
  axis. Counts what is near the residue: the same amino-acid change already
  pathogenic (PS1 context), another pathogenic missense at the residue (PM5),
  pathogenic and benign missense within 10 residues (PM1), and gnomAD missense
  nearby. Large genes take a few NCBI requests; an `NCBI_API_KEY` speeds it up.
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
python -m unittest tests.test_normalization tests.test_agents_skills tests.test_toolbox tests.test_gene_tools tests.test_acmg_rules
```
