// Metaclassifier of the Variants tab (backend services/metaclassifier.py, metaclassifier_api.py): a tree model
// trained on the variant database to show which way a variant, a VUS above all, is likely to move, with a SHAP
// breakdown of each prediction. Labels: a curator's manual class over ClinVar's; VUS and conflicting calls are not trained on.
import { useCallback, useEffect, useMemo, useRef, useState } from 'react'
import { AlertTriangle, ChevronDown, ChevronRight, Download, FolderOpen, Grid3x3, Play, RotateCcw, Save, Scale, Trash2 } from 'lucide-react'
import { Button } from './ui/button'
import { Dots } from './Dots'
import { InfoTip } from './Explain'
import { fmtDate } from './Curation'
import {
  api, type McBenchmark, type McComparison, type McCorrelation, type McExplanation, type McGroup, type McLabel, type McModel, type McOptions, type McPrediction,
  type McPredictions, type McSetup, type McWarning, type RuleSet,
} from './api'
import { shortSeq } from './utils'
import { num, pct, ProbabilityBar, refreshActiveModel, setActiveModel, shown, signed, ShapWaterfall, SplitBadge, splitText, useActiveModel } from './ModelScore'

const field = 'rounded-xs bg-background border px-2 py-1 text-sm outline-none focus-visible:ring-1 focus-visible:ring-ring'
const SMALL = ['SNV', 'Indel', 'MNV']
const ALL_TYPES = ['SNV', 'Indel', 'MNV', 'CNV', 'SV', 'Repeat']

export const DEFAULT_OPTIONS: McOptions = {
  test_fraction: 0.25, model: 'random_forest', n_estimators: 300, max_depth: null, min_samples_leaf: 2, max_features: 'sqrt',
  learning_rate: 0.1, class_weight: 'balanced', random_state: 42, cv_folds: 5, missing: 'median', missing_indicators: false,
  max_categories: 15, threshold: 0.5, unclear_margin: 0.1, min_clinvar_stars: 1,
}

// Per viewer: the settings and the columns chosen (the model in use: ModelScore.tsx).
const SETTINGS_KEY = 'metaclassifier-settings'
type Stored = { options: McOptions; types: string[]; columns: string[] | null }
function load(): Stored {
  try {
    const raw = JSON.parse(localStorage.getItem(SETTINGS_KEY) ?? 'null')
    if (raw && typeof raw === 'object') {
      return { options: { ...DEFAULT_OPTIONS, ...raw.options }, types: Array.isArray(raw.types) ? raw.types : SMALL,
        columns: Array.isArray(raw.columns) ? raw.columns : null }
    }
  } catch { /* storage unavailable */ }
  return { options: DEFAULT_OPTIONS, types: SMALL, columns: null }
}
function keep(key: string, value: unknown) {
  try { localStorage.setItem(key, typeof value === 'string' ? value : JSON.stringify(value)) } catch { /* storage unavailable */ }
}


const LABEL_TEXT: Record<McLabel, string> = {
  pathogenic: '(L)P', benign: '(L)B', vus: 'VUS', conflicting: 'Conflicting', unlabeled: 'No label',
}

function WarningList({ warnings }: { warnings: McWarning[] }) {
  if (!warnings.length) return null
  return (
    <ul className="space-y-1.5">
      {warnings.map((w, i) => (
        <li key={i} role={w.level === 'error' ? 'alert' : undefined}
          className={`flex items-start gap-2 rounded-xs border px-3 py-2 text-xs ${w.level === 'error' ? 'border-destructive/50 text-destructive' : 'border-amber-600/40 bg-amber-50 text-amber-900 dark:bg-amber-950/40 dark:text-amber-200'}`}>
          <AlertTriangle className="mt-0.5 h-3.5 w-3.5 shrink-0" aria-hidden />
          <span><span className="font-medium">{w.level === 'leak' ? 'Label leakage: ' : w.level === 'error' ? 'Cannot train: ' : ''}</span>{w.text}</span>
        </li>
      ))}
    </ul>
  )
}

// ---- feature picker -------------------------------------------------------------------------------------------

function FeaturePicker({ groups, chosen, setChosen, defaults }: {
  groups: McGroup[]; chosen: Set<string>; setChosen: (s: Set<string>) => void; defaults: string[]
}) {
  const [expanded, setExpanded] = useState<Set<string>>(new Set())
  const toggle = (c: string) => { const n = new Set(chosen); if (n.has(c)) n.delete(c); else n.add(c); setChosen(n) }
  const toggleGroup = (g: McGroup) => {
    const allOn = g.columns.every((c) => chosen.has(c.name))
    const n = new Set(chosen)
    for (const c of g.columns) { if (allOn) n.delete(c.name); else n.add(c.name) }
    setChosen(n)
  }
  const unfold = (k: string) => setExpanded((s) => { const n = new Set(s); if (n.has(k)) n.delete(k); else n.add(k); return n })
  return (
    <div className="space-y-1.5">
      <div className="flex items-baseline justify-between gap-2">
        <h4 className="text-sm font-medium">Features <InfoTip text="The columns of the Variants export the model learns from. Text columns such as consequence become one yes/no feature per frequent value. Columns marked as leaking are left out by default: they hold the label or are calculated from the same evidence." /></h4>
        <span className="flex items-center gap-2 text-xs text-muted-foreground">
          {chosen.size} chosen
          <button type="button" className="inline-flex items-center gap-1 hover:text-foreground" onClick={() => setChosen(new Set(defaults))}
            title="The predictor scores, population frequencies, gene constraint, consequence and variant type">
            <RotateCcw className="h-3 w-3" /> Defaults
          </button>
        </span>
      </div>
      <ul className="divide-y rounded-xs border">
        {groups.map((g) => {
          const on = g.columns.filter((c) => chosen.has(c.name)).length
          const open = expanded.has(g.key)
          return (
            <li key={g.key} className="px-3 py-2">
              <div className="flex items-start gap-2">
                <input type="checkbox" className="mt-1" aria-label={g.label} checked={on === g.columns.length}
                  ref={(el) => { if (el) el.indeterminate = on > 0 && on < g.columns.length }} onChange={() => toggleGroup(g)} />
                <div className="min-w-0 flex-1">
                  <button type="button" className="flex w-full items-center gap-1 text-left text-sm font-medium" onClick={() => unfold(g.key)} aria-expanded={open}>
                    {open ? <ChevronDown className="h-3.5 w-3.5 shrink-0" /> : <ChevronRight className="h-3.5 w-3.5 shrink-0" />}
                    {g.label}
                    {g.leaky && <span className="ml-1 rounded-xs border border-amber-600/50 px-1 text-[10px] font-normal text-amber-800 dark:text-amber-300">leaks the label</span>}
                    <span className="ml-auto text-xs font-normal text-muted-foreground">{on}/{g.columns.length}</span>
                  </button>
                  <p className="text-xs text-muted-foreground">{g.description}</p>
                  {open && (
                    <div className="mt-1.5 flex flex-wrap gap-x-3 gap-y-1">
                      {g.columns.map((c) => (
                        <label key={c.name} className="flex items-center gap-1 font-mono text-xs" title={c.leaky ? 'Leaks the label: see the warning when chosen' : undefined}>
                          <input type="checkbox" checked={chosen.has(c.name)} onChange={() => toggle(c.name)} />
                          {c.name}{c.leaky && <AlertTriangle className="h-3 w-3 text-amber-600" aria-label="leaks the label" />}
                        </label>
                      ))}
                    </div>
                  )}
                </div>
              </div>
            </li>
          )
        })}
      </ul>
    </div>
  )
}

// ---- advanced settings ----------------------------------------------------------------------------------------

function NumberField({ label, value, onChange, min, max, step = 1, help, blank }: {
  label: string; value: number | null; onChange: (v: number | null) => void; min: number; max: number; step?: number; help?: string
  blank?: string  // allowed empty, meaning this
}) {
  const [draft, setDraft] = useState(value === null ? '' : String(value))
  useEffect(() => setDraft(value === null ? '' : String(value)), [value])
  const commit = () => {
    if (draft.trim() === '' && blank) { onChange(null); return }
    const n = Number(draft)
    if (!Number.isFinite(n)) { setDraft(value === null ? '' : String(value)); return }
    const v = Math.min(max, Math.max(min, n))
    onChange(v)
    setDraft(String(v))
  }
  return (
    <label className="flex flex-col gap-0.5 text-xs">
      <span className="text-muted-foreground">{label} {help && <InfoTip text={help} />}</span>
      <input type="number" className={field} value={draft} min={min} max={max} step={step} placeholder={blank}
        onChange={(e) => setDraft(e.target.value)} onBlur={commit} onKeyDown={(e) => { if (e.key === 'Enter') commit() }} />
    </label>
  )
}

function SelectField<T extends string>({ label, value, options, onChange, help }: {
  label: string; value: T; options: [T, string][]; onChange: (v: T) => void; help?: string
}) {
  return (
    <label className="flex flex-col gap-0.5 text-xs">
      <span className="text-muted-foreground">{label} {help && <InfoTip text={help} />}</span>
      <select className={field} value={value} onChange={(e) => onChange(e.target.value as T)}>
        {options.map(([k, l]) => <option key={k} value={k}>{l}</option>)}
      </select>
    </label>
  )
}

function Advanced({ o, set }: { o: McOptions; set: (patch: Partial<McOptions>) => void }) {
  const gb = o.model === 'gradient_boosting'
  return (
    <div className="grid gap-3 sm:grid-cols-3">
      <SelectField label="Model" value={o.model} onChange={(model) => set({ model })}
        options={[['random_forest', 'Random forest'], ['extra_trees', 'Extra trees'], ['gradient_boosting', 'Gradient boosting']]}
        help="All are tree ensembles, so SHAP values are exact. Random forest is the robust default; gradient boosting can fit better with more data but overfits small sets, and its SHAP values are in log-odds." />
      <NumberField label="Trees" value={o.n_estimators} min={10} max={2000} step={50} onChange={(v) => set({ n_estimators: v ?? 300 })} />
      <NumberField label="Maximum depth" value={o.max_depth} min={1} max={100} blank={gb ? '3' : 'no limit'} onChange={(v) => set({ max_depth: v })}
        help="Shallower trees overfit less. Empty: no limit (random forest), 3 (gradient boosting)." />
      <NumberField label="Minimum variants per leaf" value={o.min_samples_leaf} min={1} max={100} onChange={(v) => set({ min_samples_leaf: v ?? 2 })} />
      <SelectField label="Features per split" value={o.max_features} onChange={(max_features) => set({ max_features })}
        options={[['sqrt', '√ features'], ['log2', 'log₂ features'], ['all', 'All']]} />
      {gb
        ? <NumberField label="Learning rate" value={o.learning_rate} min={0.001} max={1} step={0.01} onChange={(v) => set({ learning_rate: v ?? 0.1 })} />
        : <span className="hidden sm:block" />}
      <SelectField label="Class weighting" value={o.class_weight} onChange={(class_weight) => set({ class_weight })}
        options={[['balanced', 'Balanced'], ['balanced_subsample', 'Balanced per tree'], ['none', 'None']]}
        help="Balanced weighs the smaller class up, so a database with many more benign than pathogenic variants does not just learn 'benign'." />
      <NumberField label="Cross-validation folds" value={o.cv_folds} min={0} max={20} onChange={(v) => set({ cv_folds: v ?? 0 })}
        help="Stratified k-fold ROC AUC within the training split, to see how much the result varies. 0 or 1: off." />
      <NumberField label="Random seed" value={o.random_state} min={0} max={2 ** 31 - 1} onChange={(v) => set({ random_state: v ?? 42 })}
        help="The same seed, data and settings give the same split and model." />
      <SelectField label="Missing values" value={o.missing} onChange={(missing) => set({ missing })}
        options={[['median', 'Median of the training split'], ['mean', 'Mean of the training split'], ['zero', 'Zero']]}
        help="A score a tool did not return is filled in from the training split only, so the test split stays unseen." />
      <label className="flex items-center gap-2 self-end pb-1.5 text-xs">
        <input type="checkbox" checked={o.missing_indicators} onChange={(e) => set({ missing_indicators: e.target.checked })} />
        Add a “missing” feature per column <InfoTip text="Lets the model use whether a score is missing (e.g. no REVEL for a non-missense variant). It can also learn which tools ran, which differs by variant type." />
      </label>
      <NumberField label="Values per text column" value={o.max_categories} min={2} max={50} onChange={(v) => set({ max_categories: v ?? 15 })}
        help="The most frequent values of a text column (e.g. consequence) that become features." />
      <NumberField label="Pathogenic from probability" value={o.threshold} min={0.05} max={0.95} step={0.05} onChange={(v) => set({ threshold: v ?? 0.5 })}
        help="The probability from which a variant is called towards pathogenic, for the confusion matrix and the direction." />
      <NumberField label="No direction within" value={o.unclear_margin} min={0} max={0.45} step={0.05} onChange={(v) => set({ unclear_margin: v ?? 0.1 })}
        help="Probabilities this close to the threshold are shown as no clear direction." />
      <NumberField label="ClinVar stars needed" value={o.min_clinvar_stars} min={0} max={4} onChange={(v) => set({ min_clinvar_stars: v ?? 1 })}
        help="A ClinVar call with fewer stars is not used as a label (the variant is still predicted). 1: criteria provided. A curator's manual class always counts." />
    </div>
  )
}

// ---- metrics ----------------------------------------------------------------------------------------------------

function Tile({ label, value, help }: { label: string; value: string; help?: string }) {
  return (
    <div className="rounded-xs border px-3 py-2">
      <div className="text-xs text-muted-foreground">{label} {help && <InfoTip text={help} />}</div>
      <div className="text-lg font-semibold tabular-nums">{value}</div>
    </div>
  )
}

function Confusion({ c }: { c: { tp: number; fp: number; tn: number; fn: number } }) {
  const cell = (n: number, good: boolean, title: string) => (
    <td className={`border px-3 py-1.5 text-center tabular-nums ${good ? 'font-semibold' : 'text-muted-foreground'}`} title={title}>{n}</td>
  )
  return (
    <table className="text-xs">
      <thead><tr><th /><th colSpan={2} className="pb-1 font-normal text-muted-foreground">Predicted</th></tr>
        <tr><th /><th className="px-3 font-normal">Pathogenic</th><th className="px-3 font-normal">Benign</th></tr></thead>
      <tbody>
        <tr><th className="pr-2 text-right font-normal">(L)P</th>{cell(c.tp, true, 'Pathogenic called pathogenic')}{cell(c.fn, false, 'Pathogenic called benign')}</tr>
        <tr><th className="pr-2 text-right font-normal">(L)B</th>{cell(c.fp, false, 'Benign called pathogenic')}{cell(c.tn, true, 'Benign called benign')}</tr>
      </tbody>
    </table>
  )
}

function RocCurve({ points, auc }: { points: [number, number][]; auc: number | null }) {
  const W = 180, P = 22
  const x = (v: number) => P + v * (W - P - 6)
  const y = (v: number) => W - P - v * (W - P - 6)
  const [hover, setHover] = useState<[number, number] | null>(null)
  return (
    <figure className="w-48 shrink-0 space-y-1">
      <svg viewBox={`0 0 ${W} ${W}`} className="h-44 w-44" role="img" aria-label={`ROC curve, area ${num(auc)}`}
        onPointerLeave={() => setHover(null)}
        onPointerMove={(e) => {
          const r = e.currentTarget.getBoundingClientRect()
          const fx = ((e.clientX - r.left) / r.width * W - P) / (W - P - 6)
          const near = points.reduce((a, b) => (Math.abs(b[0] - fx) < Math.abs(a[0] - fx) ? b : a), points[0])
          setHover(near)
        }}>
        <line x1={x(0)} y1={y(0)} x2={x(1)} y2={y(1)} className="stroke-border" strokeDasharray="3 3" />
        <line x1={x(0)} y1={y(0)} x2={x(1)} y2={y(0)} className="stroke-muted-foreground/50" />
        <line x1={x(0)} y1={y(0)} x2={x(0)} y2={y(1)} className="stroke-muted-foreground/50" />
        <polyline fill="none" strokeWidth={2} className="stroke-foreground" strokeLinejoin="round"
          points={points.map(([a, b]) => `${x(a)},${y(b)}`).join(' ')} />
        {hover && <circle cx={x(hover[0])} cy={y(hover[1])} r={4} className="fill-foreground stroke-background" strokeWidth={2} />}
        <text x={x(0.5)} y={W - 4} textAnchor="middle" className="fill-muted-foreground text-[9px]">Benign called pathogenic</text>
        <text x={8} y={y(0.5)} textAnchor="middle" transform={`rotate(-90 8 ${y(0.5)})`} className="fill-muted-foreground text-[9px]">Pathogenic found</text>
      </svg>
      {/* Two lines tall either way, so hovering does not shift what follows */}
      <figcaption className="h-8 text-xs leading-4 text-muted-foreground">
        {hover ? `${pct(hover[1])} of pathogenic found at ${pct(hover[0])} of benign called pathogenic` : `ROC curve on the test split, area ${num(auc)}`}
      </figcaption>
    </figure>
  )
}

function Importance({ model }: { model: McModel }) {
  const rows = (model.importance?.columns ?? []).slice(0, 15)
  const max = Math.max(...rows.map((r) => r.mean_abs_shap), 1e-9)
  const units = model.importance?.units ?? 'probability'
  return (
    <div className="space-y-1">
      <h4 className="text-sm font-medium">Feature importance <InfoTip text={`Mean absolute SHAP value per column on the test split: how much the column moves a prediction on average, in ${units === 'probability' ? 'percentage points of probability' : 'log-odds'}, in either direction. One-hot values and missing flags count with their column.`} /></h4>
      <ul className="space-y-0.5">
        {rows.map((r) => (
          <li key={r.column} className="grid grid-cols-[minmax(6rem,11rem)_1fr_3.5rem] items-center gap-2 text-xs"
            title={`${r.column}: mean |SHAP| ${units === 'probability' ? `${(r.mean_abs_shap * 100).toFixed(2)} pp` : r.mean_abs_shap.toFixed(3)}`}>
            <span className="truncate font-mono">{r.column}</span>
            <span className="h-2.5 rounded-r-xs bg-foreground/70" style={{ width: `${Math.max(1, (r.mean_abs_shap / max) * 100)}%` }} />
            <span className="text-right tabular-nums text-muted-foreground">{units === 'probability' ? `${(r.mean_abs_shap * 100).toFixed(1)} pp` : r.mean_abs_shap.toFixed(2)}</span>
          </li>
        ))}
      </ul>
    </div>
  )
}

function ModelResult({ model }: { model: McModel }) {
  const m = model.metrics
  const tm = model.train_metrics
  const overfit = tm?.roc_auc != null && m.roc_auc != null && tm.roc_auc - m.roc_auc > 0.1
  const dropped = Object.entries(model.dropped ?? {})
  return (
    <div className="space-y-4">
      <WarningList warnings={model.warnings.filter((w) => w.level !== 'error')} />
      <p className="text-xs text-muted-foreground">
        Trained on {model.train.n} variants ({model.train.pathogenic} (likely) pathogenic, {model.train.benign} (likely) benign); tested on {m.n} held out
        ({m.pathogenic} / {m.benign}). Labels: {model.counts.from_manual} from a manual class, {model.counts.from_clinvar} from ClinVar.
        {model.cv && ` Cross-validation (${model.cv.folds} folds on the training split): ROC AUC ${num(model.cv.roc_auc_mean)} ± ${num(model.cv.roc_auc_sd)}.`}
      </p>
      <div className="grid grid-cols-2 gap-2 sm:grid-cols-4">
        <Tile label="ROC AUC" value={num(m.roc_auc)} help="How well the probability ranks pathogenic above benign: 0.5 is chance, 1 perfect. Independent of the threshold." />
        <Tile label="PR AUC" value={num(m.pr_auc)} help="Average precision for pathogenic: how pure the variants ranked most pathogenic are." />
        <Tile label="Balanced accuracy" value={pct(m.balanced_accuracy)} help="The mean of sensitivity and specificity at the threshold; fair when the classes are unbalanced." />
        <Tile label="MCC" value={num(m.mcc)} help="Matthews correlation between called and true class: −1 to 1, 0 is chance." />
        <Tile label="Sensitivity" value={pct(m.sensitivity)} help="Pathogenic variants called pathogenic." />
        <Tile label="Specificity" value={pct(m.specificity)} help="Benign variants called benign." />
        <Tile label="Precision" value={pct(m.precision)} help="Of the variants called pathogenic, the share that is." />
        <Tile label="Brier score" value={num(m.brier, 3)} help="Mean squared error of the probability: 0 is perfect, 0.25 is always saying 50%. Tree probabilities are not calibrated." />
      </div>
      {overfit && (
        <p className="text-xs text-amber-800 dark:text-amber-300">
          ROC AUC on the training split is {num(tm?.roc_auc)} against {num(m.roc_auc)} on the test split: the model fits the training variants much better
          than new ones. Fewer features, shallower trees or more variants per leaf can help.
        </p>
      )}
      <div className="flex flex-wrap items-start gap-6">
        {m.confusion && <div className="space-y-1"><h4 className="text-sm font-medium">At {pct(m.threshold)}</h4><Confusion c={m.confusion} /></div>}
        {m.roc_curve && <RocCurve points={m.roc_curve} auc={m.roc_auc ?? null} />}
        <div className="min-w-[16rem] flex-1"><Importance model={model} /></div>
      </div>
      {model.correlation && model.correlation.features.length > 1 && (
        <CorrelationHeatmap corr={model.correlation} title="Feature correlations"
          note={`On the ${model.correlation.n} training variants; the ${model.correlation.features.length} most important features first. Hover a cell for its value.`} />
      )}
      {dropped.length > 0 && (
        <p className="text-xs text-muted-foreground">
          Not used, of the chosen columns: {Object.entries(dropped.reduce<Record<string, string[]>>((acc, [c, why]) => ({ ...acc, [why]: [...(acc[why] ?? []), c] }), {}))
            .map(([why, cols]) => `${cols.length > 6 ? `${cols.slice(0, 6).join(', ')} and ${cols.length - 6} more` : cols.join(', ')} (${why})`).join('; ')}.
        </p>
      )}
    </div>
  )
}

// ---- feature correlations ---------------------------------------------------------------------------------------

// Diverging: blue for negative, orange for positive, the card's muted surface at 0 (no hue at the midpoint).
const NEG = '#2563eb', POS = '#ea580c'
const cellFill = (r: number | null) => r === null ? 'transparent'
  : `color-mix(in oklab, ${r >= 0 ? POS : NEG} ${Math.round(Math.min(1, Math.abs(r)) * 100)}%, hsl(var(--muted)))`

export function CorrelationHeatmap({ corr, title, note }: { corr: McCorrelation; title: string; note?: string }) {
  const [hover, setHover] = useState<[number, number] | null>(null)
  const k = corr.features.length
  if (k < 2) return <p className="text-xs text-muted-foreground">Fewer than two features with values: nothing to correlate.</p>
  const cell = k > 20 ? 12 : 16, gap = 2, label = 150, top = 96
  const size = k * cell
  const at = (i: number) => i * cell
  const h = hover && { a: corr.features[hover[0]], b: corr.features[hover[1]], r: corr.matrix[hover[0]][hover[1]], n: corr.n_pairs?.[hover[0]][hover[1]] }
  const clip = (t: string) => (t.length > 24 ? `${t.slice(0, 23)}…` : t)
  return (
    <figure className="space-y-2">
      <h4 className="text-sm font-medium">{title} <InfoTip text="Spearman rank correlation between each pair of features, over the variants that have both values (missing values are not filled in). Strongly correlated features carry the same information: the model splits their importance and SHAP values between them, so each looks less important than the pair is. One-hot values (column = value) are 0/1." /></h4>
      <div className="overflow-x-auto">
        <svg width={label + size + 90} height={top + size + 4} role="img" aria-label={`${title}: ${k} features`} onPointerLeave={() => setHover(null)}
          className="font-mono">
          {corr.features.map((f, i) => (
            <g key={f}>
              <text x={label - 6} y={top + at(i) + cell / 2} dominantBaseline="middle" textAnchor="end"
                className={`text-[10px] ${hover && (hover[0] === i) ? 'fill-foreground' : 'fill-muted-foreground'}`}>{clip(f)}</text>
              <text transform={`translate(${label + at(i) + cell / 2}, ${top - 6}) rotate(-50)`} className={`text-[10px] ${hover && hover[1] === i ? 'fill-foreground' : 'fill-muted-foreground'}`}>{clip(f)}</text>
            </g>
          ))}
          {corr.matrix.map((row, i) => row.map((r, j) => (
            <rect key={`${i}-${j}`} x={label + at(j) + gap / 2} y={top + at(i) + gap / 2} width={cell - gap} height={cell - gap} rx={1.5}
              style={{ fill: cellFill(r) }} className={r === null ? 'stroke-border' : hover && hover[0] === i && hover[1] === j ? 'stroke-foreground' : ''}
              strokeWidth={r === null || (hover && hover[0] === i && hover[1] === j) ? 1 : 0} onPointerEnter={() => setHover([i, j])} />
          )))}
        </svg>
      </div>
      <figcaption className="flex flex-wrap items-center gap-x-4 gap-y-1 text-xs text-muted-foreground">
        <span className="inline-flex items-center gap-1.5">
          −1
          <span className="h-2.5 w-28 rounded-xs" style={{ background: `linear-gradient(to right, ${NEG}, hsl(var(--muted)), ${POS})` }} aria-hidden />
          +1
        </span>
        {/* A fixed-height line, so hovering does not shift the layout */}
        <span className="h-4 min-w-0 flex-1 truncate">
          {h ? `${h.a} × ${h.b}: ${h.r === null ? 'not computed (too few variants with both, or a constant value)' : `ρ = ${h.r.toFixed(2)}`}${h.n !== undefined ? ` over ${h.n} variants` : ''}`
            : note ?? `Over ${corr.n} variants. Hover a cell for its value.`}
        </span>
      </figcaption>
      {corr.pairs.length > 0 && (
        <p className="text-xs text-muted-foreground">
          Strongly correlated (|ρ| ≥ 0.8): {corr.pairs.slice(0, 8).map((p) => `${p.a} × ${p.b} (${p.r.toFixed(2)})`).join(', ')}{corr.pairs.length > 8 ? ` and ${corr.pairs.length - 8} more` : ''}.
        </p>
      )}
    </figure>
  )
}

function CorrelationButton({ body }: { body: Parameters<typeof api.mcCorrelation>[0] }) {
  const [open, setOpen] = useState(false)
  const [corr, setCorr] = useState<McCorrelation | null>(null)
  const [error, setError] = useState('')
  const key = JSON.stringify(body)
  useEffect(() => {
    if (!open) return
    setCorr(null)
    setError('')
    api.mcCorrelation(body).then(setCorr).catch((e) => setError((e as Error).message))
  // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [open, key])
  return (
    <div className="space-y-2">
      <button type="button" className="flex items-center gap-1 text-sm font-medium" onClick={() => setOpen(!open)} aria-expanded={open}>
        {open ? <ChevronDown className="h-3.5 w-3.5" /> : <ChevronRight className="h-3.5 w-3.5" />}
        <Grid3x3 className="h-3.5 w-3.5 text-muted-foreground" aria-hidden /> Feature correlations
        <span className="font-normal text-muted-foreground">· of the chosen features, before training</span>
      </button>
      {open && (error ? <p className="text-xs text-destructive">{error}</p> : corr
        ? <CorrelationHeatmap corr={corr} title="Correlation of the chosen features"
            note={`Over the ${corr.n} stored variants of the chosen types, labelled or not; the best-covered ${corr.features.length} features. Hover a cell for its value.`} />
        : <p className="text-xs text-muted-foreground">Calculating<Dots /></p>)}
    </div>
  )
}

// ---- predictions --------------------------------------------------------------------------------------------------

type Scope = 'vus' | 'unlabeled' | 'test' | 'all'
const SCOPES: [Scope, string, string][] = [
  ['vus', 'VUS', 'Variants of uncertain significance (by a manual class or ClinVar) and conflicting ClinVar calls: not trained on'],
  ['unlabeled', 'No label', 'No manual class and no ClinVar call (or too few stars): not trained on'],
  ['test', 'Test split', 'Held out from training, with their known label: how the model does on unseen variants'],
  ['all', 'All', 'Every variant; those trained on have in-sample (optimistic) probabilities'],
]

function Direction({ p }: { p: McPrediction }) {
  const text = p.direction === 'unclear' ? 'No clear direction' : p.direction === 'pathogenic' ? 'Towards (L)P' : 'Towards (L)B'
  const tone = p.direction === 'pathogenic' ? 'text-red-700 dark:text-red-400' : p.direction === 'benign' ? 'text-emerald-700 dark:text-emerald-400' : 'text-muted-foreground'
  return <span className={`whitespace-nowrap text-xs font-medium ${tone}`}>{text}</span>
}

function PredictionRow({ p, model, threshold, units, onOpen }: {
  p: McPrediction; model: McModel; threshold: number; units: string; onOpen: (id: string) => void
}) {
  const [open, setOpen] = useState(false)
  const [detail, setDetail] = useState<McExplanation | null>(null)
  const [error, setError] = useState('')
  const toggle = async () => {
    setOpen(!open)
    if (!open && !detail) {
      try { setDetail(await api.mcExplain(model.id, p.variant_id)) } catch (e) { setError((e as Error).message) }
    }
  }
  const change = (p.hgvsp || p.hgvsc)?.split(':').pop() ?? ''
  return (
    <>
      <tr className="border-t align-top hover:bg-accent/40">
        <td className="py-2 pl-4 pr-1">
          <button type="button" onClick={toggle} aria-expanded={open} aria-label="SHAP breakdown" className="rounded-xs p-0.5 hover:bg-accent">
            {open ? <ChevronDown className="h-3.5 w-3.5" /> : <ChevronRight className="h-3.5 w-3.5" />}
          </button>
        </td>
        <td className="min-w-[11rem] px-2 py-2">
          <button type="button" className="text-left font-medium hover:underline" onClick={() => onOpen(p.variant_id)} title="Open the full result">
            {p.gene ? <><span className="italic">{p.gene}</span> {shortSeq(change)}</> : shortSeq(p.build_variant_id)}
          </button>
          <span className="block truncate font-mono text-xs text-muted-foreground">{shortSeq(p.build_variant_id)}</span>
        </td>
        <td className="px-2 py-2 text-xs" title={p.label_class ? `${p.label_source === 'manual' ? 'Manual class' : 'ClinVar'}: ${p.label_class}` : undefined}>
          {LABEL_TEXT[p.label]}{p.label_source === 'manual' && <span className="text-muted-foreground"> (manual)</span>}
          {p.split && <span className="mt-0.5 block"><SplitBadge p={p} /></span>}
        </td>
        <td className="px-2 py-2"><ProbabilityBar p={p.probability} threshold={threshold} /></td>
        <td className="px-2 py-2"><Direction p={p} /></td>
        <td className="px-2 py-2 text-xs">
          <span className="flex flex-wrap gap-1">
            {p.contributions.slice(0, 3).map((c) => (
              <span key={c.column} title={`${c.column} = ${shown(c.value)}: ${signed(c.shap, units)}`}
                className={`rounded-xs border px-1 font-mono text-[11px] ${c.shap >= 0 ? 'border-red-600/40 text-red-800 dark:text-red-300' : 'border-emerald-600/40 text-emerald-800 dark:text-emerald-300'}`}>
                {c.shap >= 0 ? '▲' : '▼'} {c.column}
              </span>
            ))}
          </span>
          {p.missing_columns > 0 && <span className="text-muted-foreground">{p.missing_columns} of {model.used_columns?.length ?? model.columns.length} columns missing</span>}
        </td>
      </tr>
      {open && (
        <tr className="bg-muted/30">
          <td />
          <td colSpan={5} className="px-2 py-3">
            {error ? <p className="text-xs text-destructive">{error}</p> : detail ? (
              <div className="space-y-2">
                <p className={`text-xs ${p.split === 'train' ? 'text-amber-800 dark:text-amber-300' : 'text-muted-foreground'}`}>{splitText(p)}</p>
                <ShapWaterfall e={detail} />
              </div>
            ) : <p className="text-xs text-muted-foreground">Loading<Dots /></p>}
          </td>
        </tr>
      )}
    </>
  )
}

function Predictions({ model, refreshKey, onOpen }: { model: McModel; refreshKey: number; onOpen: (id: string) => void }) {
  const [data, setData] = useState<McPredictions | null>(null)
  const [error, setError] = useState('')
  const [scope, setScope] = useState<Scope>('vus')
  const [sort, setSort] = useState<'pathogenic' | 'benign' | 'certain'>('pathogenic')
  const [shownCount, setShownCount] = useState(50)
  useEffect(() => {
    setData(null)
    setError('')
    api.mcPredict(model.id).then(setData).catch((e) => setError((e as Error).message))
  }, [model.id, refreshKey])
  const inScope = (p: McPrediction) => scope === 'all' || (scope === 'vus' ? p.label === 'vus' || p.label === 'conflicting'
    : scope === 'unlabeled' ? p.label === 'unlabeled' : p.split === 'test')
  const counts = useMemo(() => Object.fromEntries(SCOPES.map(([s]) => [s, (data?.predictions ?? []).filter((p) => s === 'all' || (s === 'vus' ? p.label === 'vus' || p.label === 'conflicting'
    : s === 'unlabeled' ? p.label === 'unlabeled' : p.split === 'test')).length])), [data])
  const rows = useMemo(() => {
    const out = (data?.predictions ?? []).filter(inScope)
    const t = data?.threshold ?? 0.5
    const key = (p: McPrediction) => (sort === 'pathogenic' ? -p.probability : sort === 'benign' ? p.probability : -Math.abs(p.probability - t))
    return out.sort((a, b) => key(a) - key(b))
  // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [data, scope, sort])
  useEffect(() => setShownCount(50), [scope, sort])
  const moving = rows.filter((p) => p.direction !== 'unclear')
  return (
    <section className="rounded-lg border bg-card" aria-label="Predictions">
      <div className="flex flex-wrap items-center justify-between gap-2 border-b px-4 py-2.5">
        <h3 className="text-sm font-medium">
          Predictions <InfoTip text="The probability that a variant is (likely) pathogenic, from the scores alone, and the direction that points. Not a classification: a hint at where to look for evidence. Open a row for its SHAP breakdown." />
        </h3>
        <span className="flex flex-wrap items-center gap-1.5">
          {SCOPES.map(([s, label, help]) => (
            <button key={s} type="button" title={help} aria-pressed={scope === s} onClick={() => setScope(s)}
              className={`rounded-xs border px-2 py-0.5 text-xs transition-colors ${scope === s ? 'border-foreground bg-foreground text-background' : 'hover:bg-accent'}`}>
              {label} <span className="opacity-70">{counts[s] ?? 0}</span>
            </button>
          ))}
          <select className={`${field} py-0.5 text-xs`} aria-label="Order" value={sort} onChange={(e) => setSort(e.target.value as typeof sort)}>
            <option value="pathogenic">Most pathogenic first</option>
            <option value="benign">Most benign first</option>
            <option value="certain">Clearest direction first</option>
          </select>
        </span>
      </div>
      {error && <p className="px-4 py-3 text-sm text-destructive">{error}</p>}
      {!data && !error && <p className="px-4 py-3 text-sm text-muted-foreground">Predicting<Dots /></p>}
      {data && (
        <>
          {scope !== 'test' && scope !== 'all' && rows.length > 0 && (
            <p className="px-4 pt-2 text-xs text-muted-foreground">
              {moving.filter((p) => p.direction === 'pathogenic').length} point towards (likely) pathogenic, {moving.filter((p) => p.direction === 'benign').length} towards
              (likely) benign, {rows.length - moving.length} have no clear direction.
            </p>
          )}
          {!rows.length ? <p className="px-4 py-6 text-sm text-muted-foreground">No variant here.</p> : (
            <div className="overflow-x-auto">
              <table className="w-full text-sm">
                <thead className="text-left text-xs text-muted-foreground">
                  <tr>
                    <th className="w-8 py-2 pl-4 pr-1 font-normal"><span className="sr-only">Breakdown</span></th>
                    <th className="px-2 py-2 font-normal">Variant</th>
                    <th className="px-2 py-2 font-normal">Label</th>
                    <th className="px-2 py-2 font-normal">P(pathogenic)</th>
                    <th className="px-2 py-2 font-normal">Direction</th>
                    <th className="px-2 py-2 font-normal">Largest contributions</th>
                  </tr>
                </thead>
                <tbody>
                  {rows.slice(0, shownCount).map((p) => (
                    <PredictionRow key={p.variant_id} p={p} model={model} threshold={data.threshold} units={data.units} onOpen={onOpen} />
                  ))}
                </tbody>
              </table>
            </div>
          )}
          {rows.length > shownCount && (
            <div className="border-t px-4 py-2 text-center">
              <Button variant="ghost" size="sm" className="h-7" onClick={() => setShownCount((n) => n + 100)}>Show more ({rows.length - shownCount})</Button>
            </div>
          )}
        </>
      )}
    </section>
  )
}

// ---- models ---------------------------------------------------------------------------------------------------------

function ModelList({ models, active, onPick, onChanged, compare, setCompare }: {
  models: McModel[]; active: string | null; onPick: (m: McModel) => void; onChanged: (picked?: McModel | null) => void
  compare: string[]; setCompare: (ids: string[]) => void  // the models ticked for a head-to-head comparison, in order
}) {
  const fileRef = useRef<HTMLInputElement>(null)
  const scoring = useActiveModel()
  const [error, setError] = useState('')
  const act = async (f: () => Promise<McModel | null | void>) => {
    setError('')
    try { const out = await f(); onChanged(out ?? undefined) } catch (e) { setError((e as Error).message) }
  }
  return (
    <section className="space-y-2 rounded-lg border bg-card p-4" aria-label="Models">
      <div className="flex flex-wrap items-center justify-between gap-2">
        <h3 className="text-sm font-medium">Models <InfoTip text="Models trained since the backend started, and saved ones. An unsaved model is gone when the backend restarts. A downloaded model file loads again only in this app with the same secret key, as a model file can run code when read." /></h3>
        <input ref={fileRef} type="file" accept=".avimodel" className="hidden"
          onChange={(e) => { const f = e.target.files?.[0]; e.target.value = ''; if (f) act(() => api.mcImport(f)) }} />
        <Button variant="ghost" size="sm" className="h-7 gap-1 px-2" onClick={() => fileRef.current?.click()}>
          <FolderOpen className="h-3.5 w-3.5" /> Load model file
        </Button>
      </div>
      {error && <p className="text-xs text-destructive">{error}</p>}
      {!models.length ? <p className="text-xs text-muted-foreground">No model yet. Train one above.</p> : (
        <ul className="divide-y rounded-xs border">
          {models.map((m) => (
            <li key={m.id} className={`flex flex-wrap items-center gap-2 px-3 py-1.5 text-sm ${m.id === active ? 'bg-accent/40' : ''}`}>
              <input type="checkbox" aria-label={`Compare ${m.name}`} checked={compare.includes(m.id)}
                disabled={!compare.includes(m.id) && compare.length >= MAX_COMPARE}
                title={compare.includes(m.id) ? (compare[0] === m.id ? 'Compared, as the reference' : 'Compared') : `Tick 2 to ${MAX_COMPARE} models to compare them head to head`}
                onChange={() => setCompare(compare.includes(m.id) ? compare.filter((x) => x !== m.id) : [...compare, m.id])} />
              <button type="button" className="min-w-0 flex-1 text-left" onClick={() => onPick(m)} title="Show this model and its predictions">
                <span className="font-medium">{m.name}</span>
                <span className="block text-xs text-muted-foreground">
                  {fmtDate(m.created_at)} · ROC AUC {num(m.metrics.roc_auc)} on {m.metrics.n ?? '–'} · {m.columns.length} columns · {m.options.model.replace('_', ' ')}
                  {m.warnings.some((w) => w.level === 'leak') && ' · leaking columns'}
                  {m.benchmark ? ' · benchmark set left out' : ''}
                  {!m.saved && ' · not saved'}
                  {scoring?.id === m.id && ' · scores variants'}
                </span>
              </button>
              {!m.saved && (
                <Button variant="ghost" size="sm" className="h-7 gap-1 px-2" title="Keep it after a restart"
                  onClick={() => act(async () => { const name = window.prompt('Name of the model', m.name); return name === null ? null : api.mcSave(m.id, name) })}>
                  <Save className="h-3.5 w-3.5" /> Save
                </Button>
              )}
              <a className="inline-flex h-7 w-7 items-center justify-center rounded-xs hover:bg-accent" href={api.mcDownloadUrl(m.id)} aria-label="Download the model file" title="Download the model file">
                <Download className="h-3.5 w-3.5" />
              </a>
              <Button variant="ghost" size="sm" className="h-7 w-7 p-0" aria-label="Delete the model" title="Delete the model"
                onClick={() => { if (window.confirm(`Delete the model “${m.name}”?`)) act(async () => { await api.mcDelete(m.id); return m.id === active ? null : undefined }) }}>
                <Trash2 className="h-3.5 w-3.5" />
              </Button>
            </li>
          ))}
        </ul>
      )}
    </section>
  )
}

// Whether this model is the one that scores variants across the app (a setting, also in Settings), and a button to make it so.
function ScoringLine({ model, onChanged }: { model: McModel; onChanged: () => void }) {
  const scoring = useActiveModel()
  const [busy, setBusy] = useState(false)
  const [error, setError] = useState('')
  const use = async (id: string | null) => {
    setBusy(true)
    setError('')
    try { await setActiveModel(id); onChanged() } catch (e) { setError((e as Error).message) } finally { setBusy(false) }
  }
  const isIt = scoring?.id === model.id
  return (
    <div className="flex flex-wrap items-center gap-2 rounded-xs border px-3 py-2 text-xs">
      <span className="min-w-0 flex-1 text-muted-foreground">
        {isIt
          ? <><span className="font-medium text-foreground">Scores variants</span> in the Variants tab, a VCF's list and each variant's card (chosen in Settings). </>
          : scoring ? <>Variants are scored with <span className="font-medium text-foreground">{scoring.name}</span>, not this model. </>
            : <>No model scores variants yet. </>}
        A variant a model was trained on is marked “trained on”: its score is in-sample, not an independent prediction.
      </span>
      {isIt
        ? <Button variant="ghost" size="sm" className="h-7" disabled={busy} onClick={() => use(null)}>Stop scoring</Button>
        : <Button variant="outline" size="sm" className="h-7" disabled={busy} onClick={() => use(model.id)}
            title={model.saved ? undefined : 'The model is saved first, so it keeps scoring after a restart'}>Use for scoring</Button>}
      {error && <span className="w-full text-destructive">{error}</span>}
    </div>
  )
}

// ---- benchmark set and head-to-head comparison -------------------------------------------------------------------

const MAX_COMPARE = 4
// Categorical slots 1-4 (blue, orange, aqua, yellow), light and dark steps; each model keeps its slot by tick order.
const SERIES = ['text-[#2a78d6] dark:text-[#3987e5]', 'text-[#eb6834] dark:text-[#d95926]', 'text-[#1baf7a] dark:text-[#199e70]', 'text-[#eda100] dark:text-[#c98500]']

function BenchmarkPanel({ bench, types, minStars, onChanged }: {
  bench: McBenchmark | null; types: string[]; minStars: number; onChanged: (b: McBenchmark | null) => void
}) {
  const [fraction, setFraction] = useState(0.2)
  const [seed, setSeed] = useState(7)
  const [busy, setBusy] = useState(false)
  const [error, setError] = useState('')
  const make = async () => {
    if (bench && !window.confirm('Replace the benchmark set? Models trained with the current one in place may have learnt from variants in the new one; a comparison leaves those out, so fewer variants are compared.')) return
    setBusy(true)
    setError('')
    try { onChanged((await api.mcMakeBenchmark({ fraction, seed, variant_types: types, min_clinvar_stars: minStars })).benchmark) }
    catch (e) { setError((e as Error).message) } finally { setBusy(false) }
  }
  const remove = async () => {
    if (!window.confirm('Delete the benchmark set? Models stay as they are; new models then train on its variants too.')) return
    try { await api.mcDeleteBenchmark(); onChanged(null) } catch (e) { setError((e as Error).message) }
  }
  return (
    <section className="space-y-2 rounded-lg border bg-card p-4" aria-label="Benchmark set">
      <h3 className="flex items-center gap-1.5 text-sm font-medium">
        <Scale className="h-4 w-4 text-muted-foreground" aria-hidden /> Benchmark set
        <InfoTip text="A fixed, stratified share of the labelled variants that no model trains on (when ‘Keep the benchmark set out of training’ is ticked). Every model can then be measured on the same variants, which is what makes a head-to-head comparison fair; each model's own test split differs with its seed and settings." />
      </h3>
      {bench ? (
        <p className="text-xs text-muted-foreground">
          <span className="font-medium text-foreground">{bench.name}</span>: {bench.size} variants ({Math.round(bench.fraction * 100)}% of the labelled {bench.variant_types?.join(', ') ?? 'variants'}, seed {bench.seed}), set aside {fmtDate(bench.created_at)}.
          Labelled now: {bench.now.pathogenic} (likely) pathogenic, {bench.now.benign} (likely) benign{bench.now.vus + bench.now.conflicting + bench.now.unlabeled > 0 ? `, ${bench.now.vus + bench.now.conflicting + bench.now.unlabeled} no longer labelled (left out of comparisons)` : ''}.
          Variants labelled later are not added; make a new set to include them.
        </p>
      ) : <p className="text-xs text-muted-foreground">No benchmark set yet. Models can still be compared on the variants none of them trained on.</p>}
      <div className="flex flex-wrap items-end gap-3">
        <NumberField label="Share of labelled variants" value={fraction} min={0.05} max={0.5} step={0.05} onChange={(v) => setFraction(v ?? 0.2)} />
        <NumberField label="Seed" value={seed} min={0} max={2 ** 31 - 1} onChange={(v) => setSeed(v ?? 7)} />
        <Button variant="outline" size="sm" className="h-7" disabled={busy} onClick={make}>{busy ? <>Setting aside<Dots /></> : bench ? 'Replace benchmark set' : 'Make benchmark set'}</Button>
        {bench && <Button variant="ghost" size="sm" className="h-7" onClick={remove}>Delete</Button>}
      </div>
      <p className="text-xs text-muted-foreground">Uses the variant types and ClinVar stars chosen for training above.</p>
      {error && <p className="text-xs text-destructive">{error}</p>}
    </section>
  )
}

function CompareRoc({ result }: { result: McComparison }) {
  const W = 220, P = 24
  const x = (v: number) => P + v * (W - P - 6)
  const y = (v: number) => W - P - v * (W - P - 6)
  return (
    <svg viewBox={`0 0 ${W} ${W}`} className="h-56 w-56 shrink-0" role="img" aria-label="ROC curves of the compared models on the shared variants">
      <line x1={x(0)} y1={y(0)} x2={x(1)} y2={y(1)} className="stroke-border" strokeDasharray="3 3" />
      <line x1={x(0)} y1={y(0)} x2={x(1)} y2={y(0)} className="stroke-muted-foreground/50" />
      <line x1={x(0)} y1={y(0)} x2={x(0)} y2={y(1)} className="stroke-muted-foreground/50" />
      {result.models.map((m, i) => m.metrics.roc_curve && (
        <polyline key={m.id} fill="none" strokeWidth={2} strokeLinejoin="round" className={`stroke-current ${SERIES[i]}`}
          points={m.metrics.roc_curve.map(([a, b]) => `${x(a)},${y(b)}`).join(' ')}>
          <title>{m.name}: ROC AUC {num(m.metrics.roc_auc)}</title>
        </polyline>
      ))}
      <text x={x(0.5)} y={W - 5} textAnchor="middle" className="fill-muted-foreground text-[9px]">Benign called pathogenic</text>
      <text x={9} y={y(0.5)} textAnchor="middle" transform={`rotate(-90 9 ${y(0.5)})`} className="fill-muted-foreground text-[9px]">Pathogenic found</text>
    </svg>
  )
}

function Comparison({ ids, models, hasBenchmark, minStars }: { ids: string[]; models: McModel[]; hasBenchmark: boolean; minStars: number }) {
  const [on, setOn] = useState<'benchmark' | 'unseen'>(hasBenchmark ? 'benchmark' : 'unseen')
  const [result, setResult] = useState<McComparison | null>(null)
  const [busy, setBusy] = useState(false)
  const [error, setError] = useState('')
  useEffect(() => { if (!hasBenchmark) setOn('unseen') }, [hasBenchmark])
  useEffect(() => setResult(null), [ids.join(','), on])  // eslint-disable-line react-hooks/exhaustive-deps
  const run = async () => {
    setBusy(true)
    setError('')
    try { setResult(await api.mcCompare({ model_ids: ids, on, min_clinvar_stars: minStars })) }
    catch (e) { setError((e as Error).message); setResult(null) } finally { setBusy(false) }
  }
  const name = (id: string) => models.find((m) => m.id === id)?.name ?? id
  return (
    <section className="space-y-3 rounded-lg border bg-card p-4" aria-label="Compare models">
      <div className="flex flex-wrap items-center justify-between gap-2">
        <h3 className="text-sm font-medium">Compare models <InfoTip text="All models are scored on the same labelled variants that none of them trained on, with today's labels. The 95% intervals come from a paired bootstrap: each resample takes the same variants for every model, so a difference in ROC AUC is judged against how much it varies between resamples, not against each model's own spread." /></h3>
        <span className="flex flex-wrap items-center gap-1.5 text-xs">
          {([['benchmark', 'Benchmark set', 'The benchmark set\'s variants that none of these models trained on'],
            ['unseen', 'Unseen by all', 'Every labelled variant none of these models trained on: the overlap of their test splits, the benchmark set, and variants labelled since']] as const).map(([k, label, help]) => (
            <button key={k} type="button" title={help} aria-pressed={on === k} disabled={k === 'benchmark' && !hasBenchmark} onClick={() => setOn(k)}
              className={`rounded-xs border px-2 py-0.5 transition-colors disabled:opacity-40 ${on === k ? 'border-foreground bg-foreground text-background' : 'hover:bg-accent'}`}>
              {label}
            </button>
          ))}
          <Button size="sm" className="h-7 gap-1" disabled={busy || ids.length < 2} onClick={run}>
            <Scale className="h-3.5 w-3.5" /> {busy ? <>Comparing<Dots /></> : `Compare ${ids.length}`}
          </Button>
        </span>
      </div>
      <p className="text-xs text-muted-foreground">
        {ids.length < 2 ? `Tick 2 to ${MAX_COMPARE} models in the list above. The first one ticked is the reference.`
          : <>Reference: <span className="font-medium text-foreground">{name(ids[0])}</span>; against it: {ids.slice(1).map(name).join(', ')}.</>}
      </p>
      {error && <p className="text-xs text-destructive">{error}</p>}
      {result && (
        <div className="space-y-3">
          <p className="text-xs text-muted-foreground">
            On {result.n} shared variants ({result.pathogenic} (likely) pathogenic, {result.benign} (likely) benign{result.variant_types ? `; ${result.variant_types.join(', ')}` : ''}),
            {result.on === 'benchmark' ? ` from the benchmark set “${result.benchmark?.name}”` : ' none of which any of these models trained on'};
            {result.in_all_test_splits > 0 && ` ${result.in_all_test_splits} are in every model's test split;`}
            {result.left_out_trained > 0 ? ` ${result.left_out_trained} left out because a model trained on them;` : ''} {result.bootstrap} bootstrap resamples.
          </p>
          {result.warnings.map((w) => <p key={w} className="text-xs text-amber-800 dark:text-amber-300">{w}</p>)}
          <div className="flex flex-wrap items-start gap-4">
            <div className="min-w-0 flex-1 overflow-x-auto">
              <table className="w-full text-xs">
                <thead className="text-left text-muted-foreground">
                  <tr>
                    <th className="py-1.5 pr-2 font-normal">Model</th>
                    <th className="px-2 font-normal">ROC AUC (95% CI)</th>
                    <th className="px-2 font-normal">Δ vs reference (95% CI)</th>
                    <th className="px-2 font-normal">PR AUC</th>
                    <th className="px-2 font-normal">Bal. acc.</th>
                    <th className="px-2 font-normal">Sens.</th>
                    <th className="px-2 font-normal">Spec.</th>
                    <th className="px-2 font-normal">Brier</th>
                  </tr>
                </thead>
                <tbody>
                  {result.models.map((m, i) => {
                    const d = m.vs_reference
                    const clear = d && (d.ci[0] > 0 || d.ci[1] < 0)
                    return (
                      <tr key={m.id} className="border-t">
                        <td className="py-1.5 pr-2">
                          <span className="inline-flex items-center gap-1.5">
                            <span className={`inline-block h-0.5 w-4 bg-current ${SERIES[i]}`} aria-hidden />
                            <span className="font-medium">{m.name}</span>{i === 0 && <span className="text-muted-foreground">(reference)</span>}
                          </span>
                        </td>
                        <td className="px-2 tabular-nums">{num(m.metrics.roc_auc)}{m.roc_auc_ci && <span className="text-muted-foreground"> ({num(m.roc_auc_ci[0])}–{num(m.roc_auc_ci[1])})</span>}</td>
                        <td className="px-2 tabular-nums" title={d ? `Better than the reference in ${pct(d.better_share)} of resamples; bootstrap p ≈ ${d.p.toFixed(3)}` : undefined}>
                          {d ? <span className={clear ? 'font-medium' : ''}>{d.roc_auc_diff >= 0 ? '+' : '−'}{Math.abs(d.roc_auc_diff).toFixed(3)}
                            <span className="font-normal text-muted-foreground"> ({d.ci[0].toFixed(3)} to {d.ci[1].toFixed(3)}){clear ? '' : ', no clear difference'}</span></span> : '–'}
                        </td>
                        <td className="px-2 tabular-nums">{num(m.metrics.pr_auc)}</td>
                        <td className="px-2 tabular-nums">{pct(m.metrics.balanced_accuracy)}</td>
                        <td className="px-2 tabular-nums">{pct(m.metrics.sensitivity)}</td>
                        <td className="px-2 tabular-nums">{pct(m.metrics.specificity)}</td>
                        <td className="px-2 tabular-nums">{num(m.metrics.brier, 3)}</td>
                      </tr>
                    )
                  })}
                </tbody>
              </table>
              <p className="mt-2 text-xs text-muted-foreground">
                A difference counts as clear when its 95% interval leaves out 0. Sensitivity, specificity and balanced accuracy use each model's own threshold.
              </p>
            </div>
            <CompareRoc result={result} />
          </div>
        </div>
      )}
    </section>
  )
}

// ---- the view -------------------------------------------------------------------------------------------------------

export function MetaclassifierView({ ruleSet, refreshKey, onOpen }: { ruleSet: RuleSet; refreshKey: number; onOpen: (variantId: string) => void }) {
  const initial = useMemo(load, [])
  const active = useActiveModel()
  const [options, setOptions] = useState<McOptions>(initial.options)
  const [types, setTypes] = useState<string[]>(initial.types)
  const [chosen, setChosenState] = useState<Set<string> | null>(initial.columns ? new Set(initial.columns) : null)
  const [setup, setSetup] = useState<McSetup | null>(null)
  const [setupError, setSetupError] = useState('')
  const [advanced, setAdvanced] = useState(false)
  const [name, setName] = useState('')
  const [training, setTraining] = useState(false)
  const [trainError, setTrainError] = useState('')
  const [models, setModels] = useState<McModel[]>([])
  const [model, setModel] = useState<McModel | null>(null)
  const [bench, setBench] = useState<McBenchmark | null>(null)
  const [excludeBench, setExcludeBench] = useState(true)
  const [compare, setCompare] = useState<string[]>([])
  useEffect(() => { api.mcBenchmark().then((b) => setBench(b.benchmark)).catch(() => {}) }, [refreshKey])
  useEffect(() => setCompare((c) => c.filter((id) => models.some((m) => m.id === id))), [models])

  const set = (patch: Partial<McOptions>) => setOptions((o) => ({ ...o, ...patch }))
  const setChosen = (s: Set<string>) => setChosenState(s)
  useEffect(() => keep(SETTINGS_KEY, { options, types, columns: chosen ? [...chosen] : null }), [options, types, chosen])

  // The columns, label counts and warnings for these settings; the columns chosen only change the warnings.
  const columns = chosen ? [...chosen] : null
  const columnsKey = columns?.join(',') ?? ''
  useEffect(() => {
    const t = window.setTimeout(() => {
      api.mcSetup({ rule_set: ruleSet, variant_types: types, columns, options, exclude_benchmark: excludeBench })
        .then((s) => { setSetup(s); setSetupError(''); if (!chosen) setChosenState(new Set(s.defaults)) })
        .catch((e) => setSetupError(`Backend not reachable: ${(e as Error).message}`))
    }, 250)
    return () => window.clearTimeout(t)
  // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [ruleSet, types.join(','), columnsKey, options.min_clinvar_stars, options.test_fraction, refreshKey, excludeBench, bench?.id])

  const loadModels = useCallback(async (pick?: McModel | null) => {
    try {
      const list = await api.mcModels()
      setModels(list)
      refreshActiveModel()  // a deleted scoring model is no longer used; a renamed one shows its new name
      if (pick === null) { setModel(null); return }
      const id = pick?.id ?? model?.id ?? active?.id
      if (id && list.some((m) => m.id === id)) {
        const full = pick && pick.importance ? pick : await api.mcModel(id)
        setModel(full)
      }
    } catch { /* shown by the setup's error */ }
  // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [model?.id])
  useEffect(() => { loadModels() // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [])

  const pick = async (m: McModel) => {
    try {
      const full = await api.mcModel(m.id)
      setModel(full)
    } catch (e) { setTrainError((e as Error).message) }
  }

  const train = async () => {
    if (!chosen) return
    setTraining(true)
    setTrainError('')
    try {
      const m = await api.mcTrain({ rule_set: ruleSet, variant_types: types, columns: [...chosen], options, name, exclude_benchmark: excludeBench })
      setModel(m)
      setName('')
      loadModels(m)
    } catch (e) {
      setTrainError((e as Error).message)
    } finally {
      setTraining(false)
    }
  }

  const c = setup?.counts
  const labelled = c ? c.pathogenic + c.benign : 0
  const nTest = Math.round(labelled * options.test_fraction)
  const blocked = !!setup?.warnings.some((w) => w.level === 'error') || !chosen?.size
  const toggleType = (t: string) => setTypes((s) => (s.includes(t) ? s.filter((x) => x !== t) : [...s, t]))

  return (
    <div className="space-y-4">
      <div>
        <h2 className="text-lg font-semibold">Metaclassifier</h2>
        <p className="text-sm text-muted-foreground">
          A model trained on the variant database that shows which way a variant, a VUS above all, is likely to move, from the scores alone, with a SHAP
          breakdown per variant. Labels: a curator's manual class, else ClinVar's; VUS and conflicting calls are not trained on.
        </p>
      </div>
      {setupError && <p className="text-sm text-destructive" role="alert">{setupError}</p>}

      <section className="space-y-4 rounded-lg border bg-card p-4" aria-label="Training">
        <div className="grid gap-4 md:grid-cols-2">
          <div className="space-y-1.5">
            <h4 className="text-sm font-medium">Training variants</h4>
            <div className="flex flex-wrap gap-x-3 gap-y-1 text-xs">
              {ALL_TYPES.map((t) => (
                <label key={t} className="flex items-center gap-1">
                  <input type="checkbox" checked={types.includes(t)} onChange={() => toggleType(t)} />
                  {t === 'Repeat' ? 'Tandem repeat' : t}
                </label>
              ))}
            </div>
            {c ? (
              <p className="text-xs text-muted-foreground">
                Of {c.total} stored variants: <span className="font-medium text-foreground">{c.pathogenic} (likely) pathogenic</span> and{' '}
                <span className="font-medium text-foreground">{c.benign} (likely) benign</span> to train on ({c.from_manual} by a manual class, {c.from_clinvar} by
                ClinVar); {c.vus} VUS, {c.conflicting} conflicting and {c.unlabeled} without a label are predicted only.
                {!!c.benchmark && ` ${c.benchmark} labelled variants are in the benchmark set and kept out.`}
              </p>
            ) : <p className="text-xs text-muted-foreground">Counting<Dots /></p>}
            {bench && (
              <label className="flex items-center gap-1.5 text-xs">
                <input type="checkbox" checked={excludeBench} onChange={(e) => setExcludeBench(e.target.checked)} />
                Keep the benchmark set out of training <InfoTip text="So the model can be compared with others on the benchmark set. Untick only to train on every labelled variant; the model then cannot be measured on the variants of the set it learnt from." />
              </label>
            )}
            <p className="text-xs text-muted-foreground">CNVs, SVs and repeats have few of the predictor scores; train them on their own if at all.</p>
          </div>
          <div className="space-y-1.5">
            <label htmlFor="mc-split" className="text-sm font-medium">Train / test split</label>
            <div className="flex items-center gap-3">
              <input id="mc-split" type="range" min={5} max={50} step={5} value={Math.round(options.test_fraction * 100)} className="flex-1"
                onChange={(e) => set({ test_fraction: Number(e.target.value) / 100 })} />
              <span className="w-20 text-right text-xs tabular-nums">{100 - Math.round(options.test_fraction * 100)} / {Math.round(options.test_fraction * 100)}</span>
            </div>
            <p className="text-xs text-muted-foreground">
              {labelled ? `About ${labelled - nTest} variants to train on and ${nTest} held out to test, stratified by label.` : 'The test split is held out to measure the model.'}
            </p>
          </div>
        </div>

        {setup && chosen && <FeaturePicker groups={setup.groups} chosen={chosen} setChosen={setChosen} defaults={setup.defaults} />}

        <div>
          <button type="button" className="flex items-center gap-1 text-sm font-medium" onClick={() => setAdvanced(!advanced)} aria-expanded={advanced}>
            {advanced ? <ChevronDown className="h-3.5 w-3.5" /> : <ChevronRight className="h-3.5 w-3.5" />} Advanced settings
            <span className="font-normal text-muted-foreground">· {options.model.replace('_', ' ')}, {options.n_estimators} trees, {options.cv_folds >= 2 ? `${options.cv_folds}-fold CV` : 'no CV'}, seed {options.random_state}</span>
          </button>
          {advanced && (
            <div className="mt-3 space-y-2">
              <Advanced o={options} set={set} />
              <button type="button" className="inline-flex items-center gap-1 text-xs text-muted-foreground hover:text-foreground"
                onClick={() => setOptions({ ...DEFAULT_OPTIONS, test_fraction: options.test_fraction })}>
                <RotateCcw className="h-3 w-3" /> Reset advanced settings
              </button>
            </div>
          )}
        </div>

        {setup && chosen && chosen.size > 1 && (
          <CorrelationButton body={{ rule_set: ruleSet, variant_types: types, columns: [...chosen], options: { missing: options.missing, max_categories: options.max_categories, min_clinvar_stars: options.min_clinvar_stars } }} />
        )}

        {setup && <WarningList warnings={setup.warnings} />}
        {trainError && <p className="text-sm text-destructive" role="alert">{trainError}</p>}
        <div className="flex flex-wrap items-center gap-2">
          <input className={`${field} min-w-0 flex-1 sm:max-w-xs`} placeholder="Model name (optional)" aria-label="Model name" value={name}
            onChange={(e) => setName(e.target.value)} />
          <Button size="sm" className="gap-1" disabled={training || blocked} onClick={train}>
            <Play className="h-3.5 w-3.5" /> {training ? <>Training<Dots /></> : 'Train'}
          </Button>
        </div>
      </section>

      <BenchmarkPanel bench={bench} types={types} minStars={options.min_clinvar_stars} onChanged={(b) => { setBench(b); setExcludeBench(true) }} />

      <ModelList models={models} active={model?.id ?? null} onPick={pick} onChanged={(m) => loadModels(m)} compare={compare} setCompare={setCompare} />

      {models.length > 1 && <Comparison ids={compare} models={models} hasBenchmark={!!bench} minStars={options.min_clinvar_stars} />}

      {model && (
        <>
          <section className="space-y-3 rounded-lg border bg-card p-4" aria-label="Model">
            <div className="flex flex-wrap items-baseline justify-between gap-2">
              <h3 className="text-sm font-medium">{model.name}</h3>
              <span className="text-xs text-muted-foreground">
                {model.options.model.replace('_', ' ')} · {model.used_columns?.length ?? model.columns.length} of {model.columns.length} columns used, {model.features?.length ?? '–'} features · {Math.round(model.options.test_fraction * 100)}% test · seed {model.options.random_state}
                {model.rule_set && model.rule_set !== ruleSet && ` · trained under the ${model.rule_set} rule set`}
              </span>
            </div>
            <ScoringLine model={model} onChanged={() => loadModels()} />
            <ModelResult model={model} />
          </section>
          <Predictions model={model} refreshKey={refreshKey} onOpen={onOpen} />
        </>
      )}
    </div>
  )
}
