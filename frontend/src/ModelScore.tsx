// Scores from a metaclassifier model (Metaclassifier.tsx; backend metaclassifier_api.py) wherever variants are shown:
// the model picked in the Metaclassifier view scores the Variants tab and the Score tab, with a SHAP breakdown, and
// says when a variant was trained on (its score is then in-sample, not an independent prediction).
import { useEffect, useState } from 'react'
import { BrainCircuit, ChevronDown, ChevronRight } from 'lucide-react'
import { Dots } from './Dots'
import { InfoTip } from './Explain'
import { api, type McContribution, type McExplanation, type McPrediction } from './api'

// Colours follow the class badges: red towards pathogenic, green towards benign.
const PATH_FILL = 'fill-red-600 dark:fill-red-500'
const BENIGN_FILL = 'fill-emerald-600 dark:fill-emerald-500'

export const pct = (x: number | null | undefined, digits = 0) => (x === null || x === undefined ? '–' : `${(x * 100).toFixed(digits)}%`)
export const num = (x: number | null | undefined, digits = 2) => (x === null || x === undefined ? '–' : x.toFixed(digits))
export const signed = (x: number, units: string) => `${x >= 0 ? '+' : '−'}${units === 'probability' ? `${(Math.abs(x) * 100).toFixed(1)} pp` : Math.abs(x).toFixed(2)}`

export function shown(v: unknown): string {
  if (v === null || v === undefined || v === '') return 'missing'
  if (typeof v === 'number') return Math.abs(v) >= 1e4 || (Math.abs(v) < 1e-3 && v !== 0) ? v.toExponential(2) : String(+v.toPrecision(4))
  return String(v)
}

const MAX_STEPS = 12

// A waterfall from the base value (the average prediction) to this variant's, one bar per column, largest first.
export function ShapWaterfall({ e }: { e: McExplanation }) {
  const units = e.units
  const steps: { label: string; value: string; shap: number; parts?: McContribution['parts']; filled?: unknown }[] =
    e.contributions.slice(0, MAX_STEPS).map((c) => ({ label: c.column, value: shown(c.value), shap: c.shap, parts: c.parts, filled: c.filled }))
  const rest = e.contributions.slice(MAX_STEPS)
  if (rest.length) steps.push({ label: `${rest.length} other column${rest.length === 1 ? '' : 's'}`, value: '', shap: rest.reduce((a, c) => a + c.shap, 0) })
  const ends: [number, number][] = []
  let at = e.base_value
  for (const s of steps) { ends.push([at, at + s.shap]); at += s.shap }
  const final = at
  const lo = units === 'probability' ? 0 : Math.min(e.base_value, final, ...ends.flat())
  const hi = units === 'probability' ? 1 : Math.max(e.base_value, final, ...ends.flat())
  const span = hi - lo || 1
  const X = (v: number) => ((v - lo) / span) * 100
  const fmtAt = (v: number) => (units === 'probability' ? pct(v, 0) : v.toFixed(2))
  return (
    <div className="space-y-1.5 text-xs">
      <p className="text-muted-foreground">
        From the average prediction ({fmtAt(e.base_value)}) to this variant's ({units === 'probability' ? pct(e.probability, 0) : `${final.toFixed(2)} log-odds, ${pct(e.probability, 0)}`}).
        Red pushes towards pathogenic, green towards benign. A missing value is filled in as the model was trained (shown as “missing → value”).
      </p>
      <div className="grid grid-cols-[minmax(7rem,12rem)_minmax(4rem,7rem)_1fr_4rem] items-center gap-x-2 gap-y-0.5">
        <span className="text-muted-foreground">Average</span><span />
        <div className="relative h-4"><span className="absolute inset-y-0 w-0.5 bg-muted-foreground" style={{ left: `${X(e.base_value)}%` }} /></div>
        <span className="text-right tabular-nums text-muted-foreground">{fmtAt(e.base_value)}</span>
        {steps.map((s, i) => {
          const [a, b] = ends[i]
          const left = Math.min(X(a), X(b)), width = Math.max(Math.abs(X(b) - X(a)), 0.4)
          const tip = [`${s.label}: ${s.value}${s.filled !== undefined ? ` (filled in as ${shown(s.filled)})` : ''}`, `${signed(s.shap, units)} towards ${s.shap >= 0 ? 'pathogenic' : 'benign'}`,
            ...(s.parts ?? []).filter((p) => Math.abs(p.shap) > 1e-6).map((p) => `${p.feature}: ${signed(p.shap, units)}`)].join('\n')
          return (
            <div key={s.label} className="contents" title={tip}>
              <span className="truncate font-mono">{s.label}</span>
              <span className="truncate tabular-nums text-muted-foreground">{s.value}{s.filled !== undefined ? ` → ${shown(s.filled)}` : ''}</span>
              <svg className="h-4 w-full overflow-visible" preserveAspectRatio="none" viewBox="0 0 100 10" aria-hidden>
                <rect x={left} y={1} width={width} height={8} rx={0.8} className={s.shap >= 0 ? PATH_FILL : BENIGN_FILL} />
              </svg>
              <span className="text-right tabular-nums">{signed(s.shap, units)}</span>
            </div>
          )
        })}
        <span className="font-medium">This variant</span><span />
        <div className="relative h-4"><span className="absolute inset-y-0 w-0.5 bg-foreground" style={{ left: `${X(final)}%` }} /></div>
        <span className="text-right font-medium tabular-nums">{fmtAt(final)}</span>
      </div>
    </div>
  )
}


export function ProbabilityBar({ p, threshold }: { p: number; threshold: number }) {
  return (
    <span className="flex items-center gap-2" title={`Probability (likely) pathogenic: ${pct(p, 1)}`}>
      <svg viewBox="0 0 100 8" className="h-2 w-20 shrink-0" preserveAspectRatio="none" aria-hidden>
        <rect x={0} y={0} width={100} height={8} rx={1} className="fill-muted" />
        <rect x={0} y={0} width={Math.max(p * 100, 1)} height={8} rx={1} className={p >= threshold ? PATH_FILL : BENIGN_FILL} />
        <line x1={threshold * 100} x2={threshold * 100} y1={0} y2={8} className="stroke-foreground" strokeWidth={1} />
      </svg>
      <span className="w-10 text-right text-xs tabular-nums">{pct(p)}</span>
    </span>
  )
}

// The model that scores variants outside the Metaclassifier view: an app setting (Settings, or "Use for scoring" in the
// Metaclassifier view), kept by the backend, so it is the same in every browser and after a restart.
const ACTIVE_EVENT = 'metaclassifier-model'
export type ActiveModel = { id: string; name: string }
let current: ActiveModel | null = null
let loaded: Promise<void> | null = null
function publish(m: ActiveModel | null) {
  current = m
  window.dispatchEvent(new Event(ACTIVE_EVENT))
}
// Read the setting again (after a model was deleted or renamed, or the settings were saved).
export function refreshActiveModel(): Promise<void> {
  loaded = api.settings().then((s) => publish(s.scoring_model ? { id: s.scoring_model.id, name: s.scoring_model.name } : null)).catch(() => {})
  return loaded
}
// Score variants with this model from now on (null: none). Throws when the backend refuses (e.g. the model is gone).
export async function setActiveModel(id: string | null): Promise<void> {
  const s = await api.saveSettings({ scoring_model: id ?? '' })
  publish(s.scoring_model ? { id: s.scoring_model.id, name: s.scoring_model.name } : null)
}
export function useActiveModel(): ActiveModel | null {
  const [m, setM] = useState(current)
  useEffect(() => {
    const on = () => setM(current)
    window.addEventListener(ACTIVE_EVENT, on)
    if (!loaded) refreshActiveModel()
    else on()
    return () => window.removeEventListener(ACTIVE_EVENT, on)
  }, [])
  return m
}

export type ModelScores = {
  model: ActiveModel; threshold: number; units: string; variantTypes: string[] | null
  scores: Map<string, McPrediction>; error: string; loading: boolean
}

// The active model's scores for these variants (null: every stored variant); null when no model is active.
export function useModelScores(variantIds: string[] | null, refreshKey: unknown = 0): ModelScores | null {
  const model = useActiveModel()
  const [state, setState] = useState<Omit<ModelScores, 'model'> | null>(null)
  const key = variantIds ? variantIds.join(',') : '*'
  useEffect(() => {
    if (!model || (variantIds && !variantIds.length)) { setState(null); return }
    let live = true
    setState((s) => (s ? { ...s, loading: true } : { threshold: 0.5, units: 'probability', variantTypes: null, scores: new Map(), error: '', loading: true }))
    api.mcPredict(model.id, variantIds).then((out) => {
      if (!live) return
      setState({ threshold: out.threshold, units: out.units, variantTypes: out.variant_types, scores: new Map(out.predictions.map((p) => [p.variant_id, p])),
        error: '', loading: false })
    }).catch((e) => {
      if (live) setState({ threshold: 0.5, units: 'probability', variantTypes: null, scores: new Map(), error: (e as Error).message, loading: false })
    })
    return () => { live = false }
  // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [model?.id, key, refreshKey])
  return model && state ? { model, ...state } : null
}

// Whether the model saw the variant: trained on (in-sample), test split (held out) or not at all.
export function splitText(p: McPrediction): string {
  if (p.split === 'train') {
    return `Trained on this variant (as ${p.label === 'pathogenic' ? '(likely) pathogenic' : '(likely) benign'}), so this score is in-sample, not an independent prediction`
      + (p.oof_probability != null ? `; the cross-validation fold that left it out gives ${pct(p.oof_probability)}.` : '.')
  }
  if (p.split === 'test') return 'In the held-out test split: the model did not train on it, so this is an independent prediction (its label was used to measure the model).'
  if (p.in_benchmark) return 'In the benchmark set, which this model left out of training: an independent prediction.'
  return 'Not used in training: an independent prediction.'
}

export function SplitBadge({ p }: { p: McPrediction }) {
  if (!p.split && p.in_benchmark) return <span title={splitText(p)} className="whitespace-nowrap rounded-xs border px-1 text-[10px] text-muted-foreground">benchmark</span>
  if (!p.split) return null
  return (
    <span title={splitText(p)}
      className={`whitespace-nowrap rounded-xs border px-1 text-[10px] ${p.split === 'train' ? 'border-amber-600/50 text-amber-800 dark:text-amber-300' : 'text-muted-foreground'}`}>
      {p.split === 'train' ? 'trained on' : 'test split'}
    </span>
  )
}

// A compact cell for a table: probability bar, and whether the model trained on the variant.
export function ModelScoreCell({ scores, variantId, variantType }: { scores: ModelScores; variantId: string; variantType?: string | null }) {
  const p = scores.scores.get(variantId)
  if (!p) {
    const why = scores.loading ? '' : scores.error ? scores.error
      : variantType && scores.variantTypes && !scores.variantTypes.includes(variantType) ? `The model is for ${scores.variantTypes.join(', ')} variants` : 'Not in the variant database'
    return scores.loading ? <span className="text-xs text-muted-foreground"><Dots /></span> : <span className="text-xs text-muted-foreground" title={why}>–</span>
  }
  return (
    <span className="flex flex-col items-start gap-0.5" title={`${scores.model.name}: ${pct(p.probability, 1)} (likely) pathogenic\n${splitText(p)}`}>
      <ProbabilityBar p={p.probability} threshold={scores.threshold} />
      <SplitBadge p={p} />
    </span>
  )
}

// The variant card's panel: the active model's score, the direction, whether it trained on the variant, and the breakdown.
export function ModelScorePanel({ variantId }: { variantId: string }) {
  const model = useActiveModel()
  const [e, setE] = useState<McExplanation | null>(null)
  const [error, setError] = useState('')
  const [open, setOpen] = useState(false)
  useEffect(() => {
    setE(null)
    setError('')
    if (!model) return
    let live = true
    api.mcExplain(model.id, variantId).then((x) => { if (live) setE(x) }).catch((x) => { if (live) setError((x as Error).message) })
    return () => { live = false }
  }, [model?.id, variantId])
  if (!model) return null
  const dir = e && (e.direction === 'unclear' ? 'no clear direction' : e.direction === 'pathogenic' ? 'towards (likely) pathogenic' : 'towards (likely) benign')
  return (
    <div className="space-y-2 rounded-lg border px-3 py-2 text-sm">
      <div className="flex flex-wrap items-center gap-x-3 gap-y-1">
        <span className="inline-flex items-center gap-1.5 font-medium">
          <BrainCircuit className="h-4 w-4 text-muted-foreground" aria-hidden /> Metaclassifier
          <InfoTip text="The scoring model chosen in Settings (or with ‘Use for scoring’ in Variants › Metaclassifier): the probability that this variant is (likely) pathogenic from its scores alone. A hint at which way a VUS may move, not a classification." />
        </span>
        {error && <span className="text-xs text-muted-foreground">{error}</span>}
        {!e && !error && <span className="text-xs text-muted-foreground">Scoring<Dots /></span>}
        {e && (
          <>
            <ProbabilityBar p={e.probability} threshold={e.threshold} />
            <span className={`text-xs font-medium ${e.direction === 'pathogenic' ? 'text-red-700 dark:text-red-400' : e.direction === 'benign' ? 'text-emerald-700 dark:text-emerald-400' : 'text-muted-foreground'}`}>{dir}</span>
            <SplitBadge p={e} />
            <span className="text-xs text-muted-foreground">{model.name}</span>
            <button type="button" className="ml-auto inline-flex items-center gap-1 text-xs text-muted-foreground hover:text-foreground" onClick={() => setOpen(!open)} aria-expanded={open}>
              {open ? <ChevronDown className="h-3.5 w-3.5" /> : <ChevronRight className="h-3.5 w-3.5" />} SHAP breakdown
            </button>
          </>
        )}
      </div>
      {e && e.split === 'train' && <p className="text-xs text-amber-800 dark:text-amber-300">{splitText(e)}</p>}
      {e && open && <ShapWaterfall e={e} />}
    </div>
  )
}
