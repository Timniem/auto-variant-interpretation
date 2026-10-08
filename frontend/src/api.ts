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
}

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

export type Bars = { items: { label: string; value: number; highlight?: boolean }[]; y_label: string; threshold?: number }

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
  rationale: string
  source?: string  // the tools or papers it comes from
  ref?: string  // the guideline it follows
  departure?: string | null  // where and why it departs from that guideline
}
export type EvidenceCategory = { name: string; sources: string[]; codes: string[]; criteria: string[] }
// The ACMG rule sets the sidebar can pick (backend services/acmg_rules.py FRAMEWORKS); every job is scored with all.
export type RuleSet = 'clingen' | 'clingen_table5' | 'acmg2015'
export const RULE_SETS: [RuleSet, string][] = [
  ['clingen', 'ClinGen SVI, points (Tavtigian)'],
  ['clingen_table5', 'ClinGen SVI, ACMG 2015 combining'],
  ['acmg2015', 'ACMG/AMP 2015 (Richards)'],
]

export type AcmgAssessment = { criteria: AcmgCriterion[]; rationale: string; classification: string; notes?: string[]; source?: string; categories?: EvidenceCategory[]; framework?: RuleSet; points?: number; table5?: string; clinvar?: ClinVarCall | null }

// ClinVar's own classification of this variant: shown beside ours, not counted (ClinGen retired PP5/BP6).
export type ClinVarCall = {
  classification: string | null; review_status: string | null; stars: number; accession: string | null; id: string | null
  agreement?: 'same' | 'same_direction' | 'differs' | null
}

export type VariantResult = {
  variant: NormalizedVariant
  annotations: { gene?: string; hgvsc?: string; hgvsp?: string; rsids?: string[] }
  evidence: Evidence[]
  scores: Score[]
  evidence_summary: string[]
  literature: LiteratureOpinion[]
  literature_summary?: string | null
  acmg: AcmgAssessment | null
  acmg_by_framework?: Partial<Record<RuleSet, AcmgAssessment>>
  report: string | null
  outputs: Record<string, unknown>
  errors: string[]
  usage: Record<string, number>
}

// A finished job, saved on the backend and listed in the sidebar history.
export type HistoryEntry = {
  id: string
  kind: 'variant' | 'vcf'
  input: string | null
  status: string
  created_at: number
  variants: { variant_id: string; build_variant_id: string; gene?: string; hgvsp?: string; hgvsc?: string; classification?: string | null; classifications?: Partial<Record<RuleSet, string | null>> }[]
}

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
  available: boolean
  prefetchable: boolean
  toolbox: boolean
  parameters: { properties?: Record<string, { type?: string; enum?: string[]; description?: string }> }
  labels: Record<string, string>
}

export type LlmProfile = {
  provider: 'anthropic' | 'openai'
  model: string
  base_url?: string | null
  api_key_secret?: string | null
  effort?: string
  json_mode?: boolean
}

export type Settings = {
  llm_profiles: Record<string, LlmProfile>
  secrets: Record<string, boolean>
  max_vcf_variants_for_agents: number
}

export type SettingsUpdate = {
  llm_profiles?: Record<string, Partial<LlmProfile>>
  secrets?: Record<string, string>
  max_vcf_variants_for_agents?: number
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

export const api = {
  normalize: (variant: string, build?: string) =>
    request<NormalizedVariant[]>('/variants/normalize', json({ variant, build: build || null })),
  createJob: (variant: string, build: string) =>
    request<{ job_id: string }>('/jobs', json({ variant, build: build || null })),
  job: (jobId: string) => request<SavedJob>(`/jobs/${jobId}`),
  history: () => request<HistoryEntry[]>('/history'),
  deleteHistory: (jobId: string) => request<{ deleted: boolean }>(`/history/${jobId}`, { method: 'DELETE' }),
  skills: () => request<Skill[]>('/skills'),
  // For each Toolbox skill: null when it fits the variant, else why not.
  toolFit: (jobId: string, variantId: string) =>
    request<Record<string, string | null>>(`/jobs/${jobId}/tools?variant_id=${encodeURIComponent(variantId)}`),
  runTool: (jobId: string, name: string, variantId: string, args: Record<string, unknown>) =>
    request<SkillResult>(`/jobs/${jobId}/tools/${name}`, json({ variant_id: variantId, args })),
  settings: () => request<Settings>('/settings'),
  saveSettings: (update: SettingsUpdate) =>
    request<Settings>('/settings', { ...json(update), method: 'PUT' }),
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
