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

export type LiteratureOpinion = {
  pmid: string
  stance: 'pathogenic' | 'benign' | 'uncertain' | 'not_about_variant' | null  // null: no model summarised it
  finding: string | null
  title?: string | null
  year?: string | null
  journal?: string | null
  link: string
  retrieved: boolean
  // Facts the ACMG rules count, as the model read them from the paper
  functional?: 'damaging' | 'normal' | 'none'
  probands?: number
  de_novo?: 'confirmed' | 'assumed' | 'none'
  meioses?: number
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
export type EvidenceCategory = { name: string; sources: string[]; codes: string[]; criteria: string[] }
// The ACMG rule sets the sidebar can pick (backend services/acmg_rules.py FRAMEWORKS); every job is scored with all.
export type RuleSet = 'clingen' | 'clingen_table5' | 'acmg2015'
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
  criteria: AcmgCriterion[]; rationale: string; classification: string; classified_by?: 'rules' | 'clinvar_expert'; rules_classification?: string; notes?: string[]; source?: string; categories?: EvidenceCategory[]; framework?: RuleSet | 'cnv' | 'sv' | 'tr'; points?: number | null; repeat?: RepeatSummary | null; table5?: string; clinvar?: ClinVarCall | null; lovd?: LovdCall[] }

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

export type VariantResult = {
  variant: NormalizedVariant
  annotations: {
    gene?: string; hgvsc?: string; hgvsp?: string; rsids?: string[]
    transcript?: string; mane_select?: string; transcript_basis?: string; protein_id?: string
    omim?: OmimStatus; omim_morbid_genes?: string[]
  }
  evidence: Evidence[]
  scores: Score[]
  evidence_summary: string[]
  literature: LiteratureOpinion[]
  literature_summary?: string | null
  literature_queries?: LiteratureQuery[]
  acmg: AcmgAssessment | null
  acmg_by_framework?: Partial<Record<RuleSet, AcmgAssessment>>
  report: string | null
  outputs: Record<string, unknown>
  errors: string[]
  usage: Record<string, number>
  failed_tools?: { skill: string; error: string | null }[]  // scoring tools that failed; they can be rerun
  database?: StoredInfo  // the variant database's record of this variant (backend variant_db.py)
}

// Clinical evidence a curator added: an ACMG criterion (small variants) or CNV points (CNVs, SVs).
export type CuratorEvidence = {
  id?: number; code: string; strength?: string | null; points?: number | null; note: string; reference: string
  created_at?: number; updated_at?: number
}
export type EvidenceKind = 'acmg' | 'points' | 'none'
export type StoredInfo = {
  created_at: number; updated_at: number; stale: boolean; stale_after_days: number; chain?: string; job_id?: string
  comment: string; comment_updated_at: number | null; evidence: CuratorEvidence[]
  reused?: boolean  // this job took the variant from the database instead of annotating it
  evidence_kind?: EvidenceKind
}
// One row of the Variants tab.
export type StoredVariant = StoredInfo & {
  variant_id: string; build_variant_id: string; variant_type: 'SNV' | 'MNV' | 'Indel' | 'CNV' | 'SV' | 'Repeat'
  sv_type?: string | null; gene?: string | null; hgvsc?: string | null; hgvsp?: string | null; consequence?: string | null
  classification?: string | null; auto_classification?: string | null; classifications: Partial<Record<RuleSet, string | null>>
  criteria: Partial<Record<string, string[]>>; clinvar?: { classification: string | null; stars: number; agreement?: string | null } | null
  failed_tools: number; evidence_kind: EvidenceKind
  genes: string[]  // protein-coding genes: all a CNV overlaps, those an SV cuts, else the variant's gene
  length?: number | null  // CNVs and SVs: affected bases (insertions: inserted bases)
}

export type RerunResult = { variant_id: string; result: VariantResult; rerun: { skill: string; ok: boolean; error: string | null }[] }

// A finished job, saved on the backend and listed in the sidebar history.
export type HistoryEntry = {
  id: string
  kind: 'variant' | 'vcf'
  input: string | null
  status: string
  created_at: number
  variants: { variant_id: string; build_variant_id: string; gene?: string; hgvsp?: string; hgvsc?: string; classification?: string | null; classifications?: Partial<Record<RuleSet, string | null>> }[]
}

// At most this many VCF variants are interpreted (the backend enforces it too).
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

export type LlmProvider = 'openai' | 'local'

export type LlmProfile = {
  provider: LlmProvider
  model: string
  base_url?: string | null
  api_key_secret?: string | null
  effort?: string
  json_mode?: boolean
}

export type Settings = {
  llm_provider: LlmProvider  // which profile the chains use as "default"
  llm_provider_env: LlmProvider | null  // set by LLM_PROVIDER in the backend environment
  llm_profiles: Record<LlmProvider, LlmProfile>
  secrets: Record<string, boolean>
  max_vcf_variants_for_agents: number
  log_level: LogLevel
  log_level_env: string | null
  contact_email: string
  http_cache_hours: number
  stale_after_days: number
  llm_status: Record<string, string | null>  // why a profile cannot be used, null when it can
}

export type LlmTest = { ok: boolean; error: string | null; models: string[]; reply: string }

export type LogLevel = 'DEBUG' | 'INFO' | 'WARNING' | 'OFF'

export type SettingsUpdate = {
  llm_provider?: LlmProvider
  llm_profiles?: Partial<Record<LlmProvider, Partial<LlmProfile>>>
  secrets?: Record<string, string>
  max_vcf_variants_for_agents?: number
  log_level?: LogLevel
  contact_email?: string
  http_cache_hours?: number
  stale_after_days?: number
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
  rerunFailed: (jobId: string, variantId: string, skills: string[] = []) =>
    request<RerunResult>(`/jobs/${jobId}/variants/${encodeURIComponent(variantId)}/rerun`, json({ skills })),
  job: (jobId: string) => request<SavedJob>(`/jobs/${jobId}`),
  history: () => request<HistoryEntry[]>('/history'),
  cancelJob: (jobId: string) => request<{ status: string }>(`/jobs/${jobId}/cancel`, { method: 'POST' }),
  deleteHistory: (jobId: string) => request<{ deleted: boolean }>(`/history/${jobId}`, { method: 'DELETE' }),
  skills: () => request<Skill[]>('/skills'),
  // For each Toolbox skill: null when it fits the variant, else why not.
  toolFit: (jobId: string, variantId: string) =>
    request<Record<string, string | null>>(`/jobs/${jobId}/tools?variant_id=${encodeURIComponent(variantId)}`),
  runTool: (jobId: string, name: string, variantId: string, args: Record<string, unknown>) =>
    request<SkillResult>(`/jobs/${jobId}/tools/${name}`, json({ variant_id: variantId, args })),
  // The variant database (Variants tab)
  variants: () => request<{ stale_after_days: number; variants: StoredVariant[] }>('/variants'),
  saveCuration: (variantId: string, curation: { comment?: string; evidence?: CuratorEvidence[] }) =>
    request<{ variant_id: string; result: VariantResult }>(`/variants/${encodeURIComponent(variantId)}/curation`, { ...json(curation), method: 'PUT' }),
  deleteVariant: (variantId: string) => request<{ deleted: boolean }>(`/variants/${encodeURIComponent(variantId)}`, { method: 'DELETE' }),
  rerunVariants: (variantIds: string[]) => request<{ job_id: string }>('/variants/rerun', json({ variant_ids: variantIds })),
  openVariant: (variantId: string) => request<{ job_id: string }>(`/variants/${encodeURIComponent(variantId)}/open`, { method: 'POST' }),
  settings: () => request<Settings>('/settings'),
  saveSettings: (update: SettingsUpdate) =>
    request<Settings>('/settings', { ...json(update), method: 'PUT' }),
  testLlm: (test: { provider: LlmProvider; model?: string; base_url?: string | null; api_key?: string }) =>
    request<LlmTest>('/settings/llm-test', { ...json(test), method: 'POST' }),
  // Server-Sent Events for one job; returns a function that closes the stream.
  watchJob: (jobId: string, onEvent: (e: JobEvent) => void, onClose: () => void) => {
    const source = new EventSource(`${BASE}/jobs/${jobId}/events`)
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
