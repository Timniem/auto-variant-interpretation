// Thin client for the FastAPI backend. In dev, Vite proxies /api to port 8000.
const BASE = import.meta.env.VITE_API_BASE ?? '/api'

export type NormalizedVariant = {
  chrom: string
  pos: number
  ref: string
  alt: string
  build: string
  input: string
  input_format: string
  lifted_from?: string | null
  ref_matches_genome?: boolean | null
  left_aligned: boolean
  as_written?: boolean // a VCF record taken as the caller wrote it: REF not re-checked, not re-aligned
  warnings: string[]
  variant_id: string
  build_variant_id: string
  // CNVs and other SVs only (backend normalization/sv.py): pos..end are the affected bases; outer/inner bound
  // uncertain breakpoints. A breakend (BND) joins chrom:pos to mate_chrom:mate_pos.
  kind?: 'cnv' | 'sv' | 'tr'
  end?: number
  sv_type?: 'DEL' | 'DUP' | 'INV' | 'INS' | 'BND' | 'CPX' | 'TR'
  mate_chrom?: string | null
  mate_pos?: number | null
  svlen?: number | null
  subtype?: string | null
  copy_number?: number | null
  outer_start?: number | null
  inner_start?: number | null
  inner_end?: number | null
  outer_end?: number | null
  precise?: boolean
  motif?: string | null  // tandem repeats: unit(s), copies in this allele, copies in the reference
  repeat_count?: number | null
  ref_count?: number | null
}

export type LiteratureQuery = { query: string; count: number; translation?: string | null; link?: string | null; source?: string; note?: string | null }

export type Direction = 'pathogenic' | 'benign' | 'neutral'

export type Score = {
  tool: string
  name: string
  value: number | string | null
  display: string
  direction?: Direction | null
  threshold?: string | null
  acmg?: string | null
}

export type View =
  | { kind: 'table'; title: string; caption?: string | null; data: { columns: string[]; rows: (string | number | null)[][] } }
  | {
      kind: 'chart'; title: string; caption?: string | null
      data: { x_label: string; y_label: string; series: { name: string; x: number[]; y: number[] }[]; mark_x?: number; y_range?: [number, number] }
    }
  | { kind: 'image'; title: string; caption?: string | null; data: { mime: string; base64: string } }
  | { kind: 'html'; title: string; caption?: string | null; data: { html: string; height?: number; legend?: [string, string][] } }
  | { kind: 'track'; title: string; caption?: string | null; data: ProteinMap }
  | { kind: 'genome_tracks'; title: string; caption?: string | null; data: GenomeTracks }
  | { kind: 'bars'; title: string; caption?: string | null; data: Bars }
  | { kind: 'lollipop'; title: string; caption?: string | null; data: Lollipop }
  | { kind: 'alignment'; title: string; caption?: string | null; data: Alignment }

export type Alignment = {
  start: number
  mark: number
  wildtype: string
  mutant: string
  rows: { name: string; seq: string; identity: number }[]
}

export type Bars = { items: { label: string; value: number; highlight?: boolean; role?: 'variant' | 'wildtype' }[]; y_label: string; threshold?: number }

export type Lollipop = {
  length: number
  mark?: number
  domains: { start: number; end: number; name: string; color: string }[]
  series: { name: string; color: string; side: 'up' | 'down'; visible: boolean; points: { pos: number; height: number; label: string }[] }[]
  y_labels: { up: string; down: string }
}

export type ProteinMap = {
  length: number
  mark?: number
  tracks: { label: string; features: { start: number; end: number; name: string; color: string }[] }[]
}

export type Span = { start: number; end: number }
export type GenomeTracks = {
  interval: { chromosome: string; start: number; end: number }
  variant: { position: number; label: string }
  tracks: { label: string; x0: number; step: number; ref: number[]; alt: number[] }[]
  transcripts: { id: string; name: string; strand: string; exons: Span[]; cds: Span[] }[]
}

export type Evidence = {
  source: string
  summary: string
  data: Record<string, unknown>
  links: string[]
  scores: Score[]
  views?: View[]
}

export type SkillResult = { skill: string; ok: boolean; evidence: Evidence[]; error?: string | null }

export type LiteraturePaper = {
  pmid: string
  title?: string | null
  year?: string | null
  journal?: string | null
  link: string
  accessed?: string | null
}

export type AcmgCriterion = {
  code: string
  strength?: string | null
  points?: number | null  // CNVs and SVs only: the criterion's ACMG/ClinGen CNV points (services/cnv_rules.py)
  rationale: string
  source?: string  // the tools or papers it comes from
  ref?: string  // the guideline it follows
  departure?: string | null  // where and why it departs from that guideline
  sources?: CriterionSource[]  // the records behind it, with data release and access time
  manual?: boolean  // added by a curator (backend services/manual_evidence.py)
  added_at?: number | null
}
// A database record or paper a criterion rests on (backend services/acmg_rules.py _source).
export type CriterionSource = { name: string; url?: string | null; version?: string | null; accessed?: string | null; title?: string | null }
// note: why the row has no criterion when a rule saw data but held back (e.g. PP3 beside PVS1), or what it needs;
// beside a criterion, how it was chosen (Computational: which tool decided)
export type EvidenceCategory = { name: string; sources: string[]; codes: string[]; criteria: string[]; note?: string | null }
// The ACMG rule sets the sidebar can pick (backend services/acmg_rules.py FRAMEWORKS); every job is scored with all.
export type RuleSet = 'clingen' | 'clingen_table5' | 'acmg2015'
export type ExportFormat = 'csv' | 'tsv' | 'jsonl'
// A group of export columns (backend services/export.py), as the export dialog lists them.
export type ExportColumnGroup = { key: string; label: string; description: string; columns: string[] }
export const RULE_SETS: [RuleSet, string][] = [
  ['clingen', 'ClinGen SVI, points (Tavtigian)'],
  ['clingen_table5', 'ClinGen SVI, ACMG 2015 combining'],
  ['acmg2015', 'ACMG/AMP 2015 (Richards)'],
]

// Tandem repeats (backend services/tr_rules.py): the disease locus' ranges (gnomAD STR, else STRchive) and how common
// the length is (gnomAD STR at disease loci, TRExplorer elsewhere).
export type RepeatPopulation = {
  cohort: string; description: string; alleles: number; at_least?: number; fraction?: number
  mode?: number | null; median?: number | null; p99?: number | null; max?: number | null
}
export type RepeatSummary = {
  gene?: string | null; disease?: string | null; locus_id?: string | null; inheritance?: string[] | null; count: number; motif: string
  motif_class: 'pathogenic' | 'benign' | 'unknown' | 'reference' | 'other'
  ranges: Record<'benign' | 'intermediate' | 'pathogenic', [number | null, number | null] | null>
  range_source?: string | null; population?: RepeatPopulation[]; ref_copies?: number | null
}
export type AcmgAssessment = { auto?: { classification: string; rules_classification?: string; points?: number | null }; manual_count?: number
  replaced?: AcmgCriterion[]  // rule-applied criteria a curator's criterion with the same code replaces (not counted)
  criteria: AcmgCriterion[]; rationale: string; classification: string; classified_by?: 'rules' | 'clinvar_expert' | 'manual';
  override?: ManualClass & { computed: string; computed_by?: string }  // a curator's class in place of the computed one
  rules_classification?: string; notes?: string[]; source?: string; categories?: EvidenceCategory[]; framework?: RuleSet | 'cnv' | 'sv' | 'tr'; points?: number | null; repeat?: RepeatSummary | null; table5?: string; clinvar?: ClinVarCall | null; lovd?: LovdCall[] }

// ClinVar's own classification of this variant: shown beside ours, not counted (ClinGen retired PP5/BP6).
export type ClinVarCall = {
  classification: string | null; review_status: string | null; stars: number; accession: string | null; id: string | null
  source?: CriterionSource | null
  agreement?: 'same' | 'same_direction' | 'differs' | null
}

// LOVD's entries for this exact variant, one row per LOVD database: each entry's clinical classification (with its
// method, e.g. ACMG) and the variant effect submitters reported and curators concluded (LOVD's +, +?, ?, -?, -).
// Shown beside ours like ClinVar, not counted.
export type LovdEffect = { code: string; label: string; short: string | null; direction: Direction | null; count?: number }
export type LovdClass = { raw: string; label: string; direction: Direction | null; note: string | null; method: string | null }
export type LovdClassCount = { label: string; direction: Direction | null; methods: string[]; count: number }
export type LovdRecord = { id: string; url: string; dna: string[]; classification: LovdClass | null; concluded: LovdEffect[]; reported: LovdEffect[]; times_reported: number; owned_by: string[]; created?: string | null }
export type LovdCall = {
  instance: string; entries: number; times_reported: number; concluded: LovdEffect[]; reported: LovdEffect[]
  consensus: 'pathogenic' | 'benign' | 'conflicting' | null; records: LovdRecord[]; source?: CriterionSource | null
  classifications: LovdClassCount[]; classifications_read: boolean
}

export type OmimPhenotype = { name: string; mim: string | null; key: number | null; kind: string; inheritance: string }
export type OmimStatus = { morbid: boolean; in_omim: boolean | null; gene_mim: string | null; count: number; source: string; molecular_basis_known: boolean | null; phenotypes: OmimPhenotype[] }

// A gene a CNV overlaps: whole ('contained') or partly (5' or 3' end, or the CNV inside it).
export type CnvGene = {
  gene_id: string; symbol: string; biotype?: string | null; start: number; end: number; strand?: number
  overlap: 'contained' | 'intragenic' | '5prime' | '3prime'
  omim?: { morbid: boolean } | null
  effect?: { exons_hit?: number[]; exon_count?: number; coding_fraction?: number } | null
}
export type SvGene = {
  symbol: string; gene_id: string; biotype?: string | null; hi?: string; ts?: string; distance?: number
  effect?: { where: string; number: number | null; exon_count: number; part: string } | null
}
export type SvBreakpoint = { chrom: string; pos: number; genes: SvGene[]; nearby_dosage: SvGene[] }
export type PseudogeneWarning = {
  genes: { gene: string; pseudogenes: string[]; region: string; source: 'curated' | 'HGNC' }[]
  why: string; structural: boolean
}

// A transcript VEP reports for the variant (backend skills/ensembl_vep.py transcript_options).
export type TranscriptOption = {
  transcript: string; gene?: string; biotype?: string; consequence: string[]; impact?: string
  hgvsc?: string; hgvsp?: string; refseq?: string; mane_select: boolean; mane_plus_clinical: boolean; canonical: boolean
}
// The MANE Select transcript, set only when the interpretation is on another transcript.
export type ManeTranscript = {
  transcript: string; refseq?: string; gene?: string; hgvsc?: string; hgvsp?: string; consequence: string[]; impact?: string
}

export type VariantResult = {
  variant: NormalizedVariant
  annotations: {
    gene?: string; hgvsc?: string; hgvsp?: string; rsids?: string[]
    transcript?: string; mane_select?: string; mane_plus_clinical?: string; transcript_basis?: string; protein_id?: string
    uniprot?: string; uniprot_isoform?: string
    // The protein sequence the protein tools used (backend skills/protein_change.py protein_sequence)
    protein_source?: { source?: string; id?: string; length?: number; unconfirmed?: boolean }
    mane?: ManeTranscript | null; transcripts?: TranscriptOption[]
    omim?: OmimStatus; omim_morbid_genes?: string[]
    cnv_genes?: CnvGene[]; protein_coding_genes?: number  // CNVs (backend skills/cnv_genes.py)
    sv_breakpoints?: SvBreakpoint[]  // other SVs (backend skills/sv_breakpoints.py)
  }
  evidence: Evidence[]
  scores: Score[]
  literature: LiteraturePaper[]
  literature_queries?: LiteratureQuery[]
  acmg: AcmgAssessment | null
  acmg_by_framework?: Partial<Record<RuleSet, AcmgAssessment>>
  pseudogenes?: PseudogeneWarning | null  // genes with pseudogenes or near-identical paralogs (backend services/pseudogenes.py)
  failed_tools?: { skill: string; error: string | null }[]  // scoring tools that failed; they can be rerun
  database?: StoredInfo  // the variant database's record of this variant (backend variant_db.py)
}

// Clinical evidence a curator added: an ACMG criterion (small variants) or CNV points (CNVs, SVs).
export type CuratorEvidence = {
  id?: number; code: string; strength?: string | null; points?: number | null; note: string; reference: string
  created_at?: number; updated_at?: number
}
export type EvidenceKind = 'acmg' | 'points' | 'none'
// A class a curator set by hand, with the reason; kept through reruns.
export type ManualClass = { classification: string; reason: string; updated_at?: number | null }
export type StoredInfo = {
  created_at: number; updated_at: number; stale: boolean; stale_after_days: number; chain?: string; job_id?: string
  comment: string; comment_updated_at: number | null; evidence: CuratorEvidence[]
  reused?: boolean  // this job took the variant from the database instead of annotating it
  evidence_kind?: EvidenceKind
  override?: ManualClass | null
}
// One row of the Variants tab.
export type StoredVariant = StoredInfo & {
  variant_id: string; build_variant_id: string; variant_type: 'SNV' | 'MNV' | 'Indel' | 'CNV' | 'SV' | 'Repeat'
  sv_type?: string | null; gene?: string | null; hgvsc?: string | null; hgvsp?: string | null; consequence?: string | null
  classification?: string | null; auto_classification?: string | null
  computed_classification?: string | null  // the class the rules and evidence give, before a manual class
  classifications: Partial<Record<RuleSet, string | null>>
  criteria: Partial<Record<string, string[]>>; clinvar?: { classification: string | null; stars: number; agreement?: string | null } | null
  failed_tools: number; evidence_kind: EvidenceKind
  genes: string[]  // protein-coding genes: all a CNV overlaps, those an SV cuts, else the variant's gene
  length?: number | null  // CNVs and SVs: affected bases (insertions: inserted bases)
}

// The metaclassifier (backend services/metaclassifier.py): trained on the variant database, a curator's manual
// class over ClinVar's, VUS and conflicting calls left out; predicts which way a variant is likely to move.
export type McColumn = { name: string; leaky: boolean; default: boolean }
export type McGroup = { key: string; label: string; description: string; leaky: boolean; columns: McColumn[] }
export type McCounts = {
  total: number; pathogenic: number; benign: number; vus: number; conflicting: number; unlabeled: number
  from_manual: number; from_clinvar: number; benchmark?: number
}
export type McWarning = { level: 'error' | 'warning' | 'leak'; text: string }
export type McOptions = {
  test_fraction: number; model: 'random_forest' | 'extra_trees' | 'gradient_boosting'; n_estimators: number
  max_depth: number | null; min_samples_leaf: number; max_features: 'sqrt' | 'log2' | 'all'; learning_rate: number
  class_weight: 'none' | 'balanced' | 'balanced_subsample'; random_state: number; cv_folds: number
  missing: 'median' | 'mean' | 'zero'; missing_indicators: boolean; max_categories: number
  threshold: number; unclear_margin: number; min_clinvar_stars: number
}
export type McCorrelation = {
  features: string[]; columns: string[]; matrix: (number | null)[][]; n_pairs?: number[][]; n: number; method: string
  pairs: { a: string; b: string; r: number; n: number }[]; dropped?: Record<string, string>
}
export type McBenchmark = {
  id: string; name: string; created_at: number; fraction: number; seed: number; variant_types: string[] | null
  min_clinvar_stars: number; size: number; now: McCounts
}
export type McComparison = {
  n: number; pathogenic: number; benign: number; bootstrap: number; on: 'benchmark' | 'unseen'
  benchmark: Omit<McBenchmark, 'size' | 'now'> | null; left_out_trained: number; in_all_test_splits: number
  variant_types: string[] | null; warnings: string[]
  models: { id: string; name: string; metrics: McMetrics; roc_auc_ci: [number, number] | null
    vs_reference?: { roc_auc_diff: number; ci: [number, number]; p: number; better_share: number } }[]
}
export type McSetup = { groups: McGroup[]; defaults: string[]; counts: McCounts; warnings: McWarning[]; variant_types: string[] }
export type McMetrics = {
  n: number; pathogenic: number; benign: number; roc_auc: number | null; pr_auc: number | null; accuracy: number
  balanced_accuracy: number | null; sensitivity: number | null; specificity: number | null; precision: number | null
  f1: number; mcc: number | null; brier: number; threshold: number
  confusion: { tp: number; fp: number; tn: number; fn: number }; roc_curve?: [number, number][]
}
export type McModel = {
  id: string; name: string; created_at: number; rule_set: string | null; variant_types: string[] | null; columns: string[]
  options: McOptions; saved: boolean; features?: string[]; used_columns?: string[]; counts: McCounts; train: { n: number; pathogenic: number; benign: number }
  metrics: Partial<McMetrics>; train_metrics?: McMetrics
  cv: { folds: number; roc_auc_mean: number; roc_auc_sd: number; roc_auc: number[] } | null
  importance?: { columns: { column: string; mean_abs_shap: number }[]; features: { feature: string; column: string; mean_abs_shap: number; impurity: number }[]
    units: 'probability' | 'log-odds'; on: string }
  warnings: McWarning[]; dropped?: Record<string, string>; correlation?: McCorrelation
  benchmark?: { id: string; name: string; held_out: number } | null
}
export type McContribution = {
  column: string; value: string | number | boolean | null; shap: number; filled?: number | string
  parts: { feature: string; shap: number }[]
}
export type McLabel = 'pathogenic' | 'benign' | 'vus' | 'conflicting' | 'unlabeled'
export type McPrediction = {
  variant_id: string; build_variant_id: string; gene?: string | null; hgvsc?: string | null; hgvsp?: string | null; variant_type?: string | null
  class?: string | null; label: McLabel; label_source: 'manual' | 'clinvar' | null; label_class: string | null
  split: 'train' | 'test' | null; probability: number
  oof_probability?: number | null  // trained on: the cross-validation fold that left it out (an independent score)
  direction: 'pathogenic' | 'benign' | 'unclear'
  shap_sum: number; contributions: McContribution[]; missing_columns: number
  in_benchmark?: boolean  // in the benchmark set, which models trained with it in place leave out
}
export type McPredictions = {
  model_id: string; model_name: string; variant_types: string[] | null; base_value: number | null; units: 'probability' | 'log-odds'; threshold: number; unclear_margin: number
  predictions: McPrediction[]
}
export type McExplanation = McPrediction & { base_value: number; units: 'probability' | 'log-odds'; threshold: number }

export type RerunResult = { variant_id: string; result: VariantResult; rerun: { skill: string; ok: boolean; error: string | null }[] }

// A finished job, saved on the backend and listed in the sidebar history.
export type HistoryEntry = {
  id: string
  kind: 'variant' | 'vcf'
  input: string | null
  status: string
  created_at: number
  variants: { variant_id: string; build_variant_id: string; gene?: string; hgvsp?: string; hgvsc?: string; classification?: string | null; classifications?: Partial<Record<RuleSet, string | null>> }[]
  shared?: boolean  // opened from a colleague's shared analysis
}

// The first step of a job opened from a shared analysis (backend jobs.py POST /jobs/import).
export type SharedInfo = { exported_at: string; includes_notes: boolean; analysed_at?: number | null; file?: string | null }

// A VCF is interpreted this many variants at a time; "Classify next" runs the next round (backend VCF_CHUNK).
export const MAX_VCF_VARIANTS = 100

export type SavedJob = { id: string; input: string | null; status: string; results: VariantResult[]; events: JobEvent[] }

export type JobEvent = {
  seq: number
  type: string
  time: number
  variant_id?: string
  [key: string]: unknown
}

export type Skill = {
  name: string
  description: string
  required_secrets: string[]
  optional_secrets: string[]
  missing_secrets: string[]
  missing_packages: string[]
  data_files: string[]
  missing_files: string[]
  optional: boolean
  available: boolean
  prefetchable: boolean
  toolbox: boolean
  parameters: { properties?: Record<string, { type?: string; enum?: string[]; description?: string }> }
  labels: Record<string, string>
}

export type Settings = {
  secrets: Record<string, boolean>
  log_level: LogLevel
  log_level_env: string | null
  contact_email: string
  http_cache_hours: number
  host_down_minutes: number
  stale_after_days: number
  scoring_model: { id: string; name: string; variant_types: string[] | null } | null  // the metaclassifier model that scores variants
}

// A public service that did not answer recently and is skipped until retry_after (backend skills/_polite.py).
export type UnreachableService = { host: string; since: string; retry_after: string; reason: string }

export type LogLevel = 'DEBUG' | 'INFO' | 'WARNING' | 'OFF'

export type SettingsUpdate = {
  secrets?: Record<string, string>
  log_level?: LogLevel
  contact_email?: string
  http_cache_hours?: number
  host_down_minutes?: number
  stale_after_days?: number
  scoring_model?: string  // a metaclassifier model id; '' for none
}

async function request<T>(path: string, init?: RequestInit): Promise<T> {
  const res = await fetch(`${BASE}${path}`, init)
  if (!res.ok) {
    let detail = res.statusText
    try {
      const body = await res.json()
      detail = typeof body.detail === 'string' ? body.detail : JSON.stringify(body.detail)
    } catch {
      /* keep statusText */
    }
    throw new Error(detail || `HTTP ${res.status}`)
  }
  return res.json() as Promise<T>
}

const json = (body: unknown): RequestInit => ({
  method: 'POST',
  headers: { 'Content-Type': 'application/json' },
  body: JSON.stringify(body),
})

// The standalone HTML report of one variant (interactive; print it for a PDF).
export const reportUrl = (jobId: string, variantId: string, ruleSet?: string) =>
  `${BASE}/jobs/${jobId}/variants/${encodeURIComponent(variantId)}/report${ruleSet ? `?rule_set=${ruleSet}` : ''}`

// The job's VCF with the scores and the predicted class added as INFO fields.
export const annotatedVcfUrl = (jobId: string, ruleSet?: string) =>
  `${BASE}/jobs/${jobId}/annotated.vcf${ruleSet ? `?rule_set=${ruleSet}` : ''}`

export const api = {
  normalize: (variant: string, build?: string) =>
    request<NormalizedVariant[]>('/variants/normalize', json({ variant, build: build || null })),
  createJob: (variant: string, build: string) =>
    request<{ job_id: string }>('/jobs', json({ variant, build: build || null })),
  createVcfJob: (file: File, build: string) => {
    const form = new FormData()
    form.append('file', file)
    form.append('build', build)
    return request<{ job_id: string }>('/jobs/vcf', { method: 'POST', body: form })
  },
  // Interpret the variant again on another transcript (null: the highest-impact one), as a new job.
  rerunOnTranscript: (jobId: string, variantId: string, transcript: string | null) =>
    request<{ job_id: string }>(`/jobs/${jobId}/variants/${encodeURIComponent(variantId)}/transcript`, json({ transcript })),
  rerunFailed: (jobId: string, variantId: string, skills: string[] = []) =>
    request<RerunResult>(`/jobs/${jobId}/variants/${encodeURIComponent(variantId)}/rerun`, json({ skills })),
  job: (jobId: string) => request<SavedJob>(`/jobs/${jobId}`),
  history: () => request<HistoryEntry[]>('/history'),
  // Interpret a finished VCF job's next round of variants; its events continue from `after`.
  nextVcfRound: (jobId: string) => request<{ after: number }>(`/jobs/${jobId}/vcf/next`, { method: 'POST' }),
  cancelJob: (jobId: string) => request<{ status: string }>(`/jobs/${jobId}/cancel`, { method: 'POST' }),
  deleteHistory: (jobId: string) => request<{ deleted: boolean }>(`/history/${jobId}`, { method: 'DELETE' }),
  skills: () => request<Skill[]>('/skills'),
  // For each Toolbox skill: null when it fits the variant, else why not.
  toolFit: (jobId: string, variantId: string) =>
    request<Record<string, string | null>>(`/jobs/${jobId}/tools?variant_id=${encodeURIComponent(variantId)}`),
  runTool: (jobId: string, name: string, variantId: string, args: Record<string, unknown>) =>
    request<SkillResult>(`/jobs/${jobId}/tools/${name}`, json({ variant_id: variantId, args })),
  // The Toolbox results the job already holds for a variant, oldest first.
  toolResults: (jobId: string, variantId: string) =>
    request<{ skill: string; args: Record<string, string>; result: SkillResult }[]>(`/jobs/${jobId}/tools/results?variant_id=${encodeURIComponent(variantId)}`),
  // The analysis as one zip for colleagues, and opening one (no tool is run).
  shareJob: async (jobId: string, includeNotes: boolean) => {
    const res = await fetch(`${BASE}/jobs/${jobId}/share?include_notes=${includeNotes}`)
    if (!res.ok) throw new Error((await res.text()) || `HTTP ${res.status}`)
    const name = /filename="([^"]+)"/.exec(res.headers.get('Content-Disposition') ?? '')?.[1] ?? 'analysis.zip'
    return { blob: await res.blob(), name }
  },
  importJob: (file: File) => {
    const form = new FormData()
    form.append('file', file)
    return request<{ job_id: string }>('/jobs/import', { method: 'POST', body: form })
  },
  // The variant database (Variants tab)
  variants: () => request<{ stale_after_days: number; variants: StoredVariant[] }>('/variants'),
  saveCuration: (variantId: string, curation: { comment?: string; evidence?: CuratorEvidence[]; override?: ManualClass | null }) =>
    request<{ variant_id: string; result: VariantResult }>(`/variants/${encodeURIComponent(variantId)}/curation`, { ...json(curation), method: 'PUT' }),
  deleteVariant: (variantId: string) => request<{ deleted: boolean }>(`/variants/${encodeURIComponent(variantId)}`, { method: 'DELETE' }),
  rerunVariants: (variantIds: string[]) => request<{ job_id: string }>('/variants/rerun', json({ variant_ids: variantIds })),
  // Stored variants with their annotations as a file: CSV/TSV (one row per variant) or JSON Lines (the full record).
  exportColumns: (body: { variant_ids?: string[] | null; rule_set?: RuleSet }) =>
    request<{ groups: ExportColumnGroup[] }>('/variants/export/columns', json(body)),
  exportVariants: async (body: {
    variant_ids?: string[] | null; format: ExportFormat; rule_set?: RuleSet; include_notes?: boolean; columns?: string[] | null; full_record?: boolean
  }) => {
    const res = await fetch(`${BASE}/variants/export`, json(body))
    if (!res.ok) throw new Error((await res.text()) || `HTTP ${res.status}`)
    const name = /filename="([^"]+)"/.exec(res.headers.get('Content-Disposition') ?? '')?.[1] ?? `variants.${body.format}`
    return { blob: await res.blob(), name }
  },
  // The metaclassifier (Variants tab)
  mcSetup: (body: { rule_set?: RuleSet; variant_types?: string[] | null; columns?: string[] | null; options?: Partial<McOptions>; exclude_benchmark?: boolean }) =>
    request<McSetup>('/metaclassifier/setup', json(body)),
  mcCorrelation: (body: { rule_set?: RuleSet; variant_types?: string[] | null; columns?: string[] | null; options?: Partial<McOptions> }) =>
    request<McCorrelation>('/metaclassifier/correlation', json(body)),
  mcTrain: (body: { rule_set?: RuleSet; variant_types?: string[] | null; columns: string[]; options: Partial<McOptions>; name?: string; exclude_benchmark?: boolean }) =>
    request<McModel>('/metaclassifier/train', json(body)),
  mcBenchmark: () => request<{ benchmark: McBenchmark | null }>('/metaclassifier/benchmark'),
  mcMakeBenchmark: (body: { name?: string; fraction: number; seed: number; variant_types?: string[] | null; min_clinvar_stars?: number }) =>
    request<{ benchmark: McBenchmark | null }>('/metaclassifier/benchmark', json(body)),
  mcDeleteBenchmark: () => request<{ benchmark: null }>('/metaclassifier/benchmark', { method: 'DELETE' }),
  mcCompare: (body: { model_ids: string[]; on: 'benchmark' | 'unseen'; min_clinvar_stars?: number; bootstrap?: number }) =>
    request<McComparison>('/metaclassifier/compare', json(body)),
  mcModels: () => request<McModel[]>('/metaclassifier/models'),
  mcModel: (id: string) => request<McModel>(`/metaclassifier/models/${id}`),
  mcSave: (id: string, name?: string) => request<McModel>(`/metaclassifier/models/${id}/save`, json({ name: name ?? null })),
  mcDelete: (id: string) => request<{ deleted: boolean }>(`/metaclassifier/models/${id}`, { method: 'DELETE' }),
  mcDownloadUrl: (id: string) => `${BASE}/metaclassifier/models/${id}/download`,
  mcImport: (file: File) => {
    const form = new FormData()
    form.append('file', file)
    return request<McModel>('/metaclassifier/models/import', { method: 'POST', body: form })
  },
  mcPredict: (id: string, variantIds?: string[] | null) =>
    request<McPredictions>(`/metaclassifier/models/${id}/predict`, json({ variant_ids: variantIds ?? null })),
  mcExplain: (id: string, variantId: string) =>
    request<McExplanation>(`/metaclassifier/models/${id}/explain/${encodeURIComponent(variantId)}`),
  openVariant: (variantId: string) => request<{ job_id: string }>(`/variants/${encodeURIComponent(variantId)}/open`, { method: 'POST' }),
  settings: () => request<Settings>('/settings'),
  saveSettings: (update: SettingsUpdate) =>
    request<Settings>('/settings', { ...json(update), method: 'PUT' }),
  unreachable: () => request<UnreachableService[]>('/services/unreachable'),
  retryUnreachable: (host?: string) =>
    request<UnreachableService[]>(`/services/unreachable${host ? `?host=${encodeURIComponent(host)}` : ''}`, { method: 'DELETE' }),
  // Server-Sent Events for one job (from event number `after`); returns a function that closes the stream.
  watchJob: (jobId: string, onEvent: (e: JobEvent) => void, onClose: () => void, after = 0) => {
    const source = new EventSource(`${BASE}/jobs/${jobId}/events${after ? `?after=${after}` : ''}`)
    source.onmessage = (msg) => {
      const event = JSON.parse(msg.data) as JobEvent
      onEvent(event)
      if (event.type === 'job_finished') {
        source.close()
        onClose()
      }
    }
    source.onerror = () => {
      source.close()
      onClose()
    }
    return () => source.close()
  },
}
