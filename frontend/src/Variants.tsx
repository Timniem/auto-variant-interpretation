// Variants tab: every variant in the variant database (backend variant_db.py), with filters, the curator's notes,
// reruns and the term after which annotations count as out of date.
import { useCallback, useEffect, useMemo, useState } from 'react'
import { ArrowDown, ArrowUp, ChevronLeft, ChevronRight, ExternalLink, RefreshCw, Trash2, UserPen } from 'lucide-react'
import { Button } from './ui/button'
import { Dots } from './Dots'
import { InfoTip } from './Explain'
import { ageText, CurationButton, fmtDate, StaleMark } from './Curation'
import { ExportDialog } from './ExportDialog'
import { ModelScoreCell, useModelScores } from './ModelScore'
import { api, type RuleSet, type StoredVariant, type VariantResult } from './api'
import { shortSeq } from './utils'

const field = 'rounded-xs bg-background border px-2 py-1.5 text-sm outline-none focus-visible:ring-1 focus-visible:ring-ring'

const CLASS_STYLE: Record<string, string> = {
  Pathogenic: 'bg-red-600 text-white',
  'Likely pathogenic': 'bg-orange-500 text-white',
  'Uncertain significance': 'bg-zinc-500 text-white',
  'Likely benign': 'bg-emerald-500 text-white',
  Benign: 'bg-emerald-700 text-white',
}
const CLASSES = ['Pathogenic', 'Likely pathogenic', 'Uncertain significance', 'Likely benign', 'Benign']
const SHORT: Record<string, string> = { Pathogenic: 'P', 'Likely pathogenic': 'LP', 'Uncertain significance': 'VUS', 'Likely benign': 'LB', Benign: 'B' }
const TYPES = ['SNV', 'Indel', 'MNV', 'CNV', 'SV', 'Repeat'] as const

type Quick = 'stale' | 'evidence' | 'manual' | 'comment' | 'changed' | 'failed' | 'clinvar'
const QUICK: [Quick, string, string][] = [
  ['stale', 'Out of date', 'Annotated longer ago than the term set above'],
  ['evidence', 'Clinical evidence', 'A curator added clinical evidence'],
  ['manual', 'Manual class', 'A curator set the class by hand'],
  ['comment', 'Comment', 'Has a comment'],
  ['changed', 'Class changed', 'The clinical evidence a curator added moved the class away from the one the automatically retrieved evidence gives'],
  ['failed', 'Tools failed', 'One or more scoring tools failed; rerun to complete the evidence'],
  ['clinvar', 'ClinVar differs', 'ClinVar classifies the variant in another direction'],
]

type SortKey = 'updated' | 'gene' | 'position' | 'class' | 'model'

const PAGE_SIZES = [25, 50, 100]
const PAGE_SIZE_KEY = 'variants-page-size'
function storedPageSize(): number {
  try {
    const n = Number(localStorage.getItem(PAGE_SIZE_KEY))
    if (PAGE_SIZES.includes(n)) return n
  } catch { /* storage unavailable */ }
  return 50
}

// Where a variant sits on GRCh38, from its variant_id (chrom-pos-…): chromosomes in genome order (1–22, X, Y, MT).
const CHROM_RANK: Record<string, number> = { X: 23, Y: 24, M: 25, MT: 25 }
function locus(v: StoredVariant): { chrom: string; pos: number; rank: number } {
  const [c = '', p = ''] = v.variant_id.split('-')
  const chrom = c.replace(/^chr/i, '').toUpperCase()
  const n = Number(chrom)
  return { chrom, pos: Number(p) || 0, rank: Number.isInteger(n) && n > 0 ? n : CHROM_RANK[chrom] ?? 26 }
}
const ASCENDING: SortKey[] = ['gene', 'position']  // the first click on these sorts A–Z, 1–22; on the others, newest or most pathogenic first

const classOf = (v: StoredVariant, ruleSet: RuleSet) => v.classifications?.[ruleSet] ?? v.classification ?? null
const change = (v: StoredVariant) => (v.hgvsp || v.hgvsc)?.split(':').pop() ?? ''
const structural = (v: StoredVariant) => v.variant_type === 'CNV' || v.variant_type === 'SV'
const SV_WORD: Record<string, string> = { DEL: 'deletion', DUP: 'duplication', INV: 'inversion', INS: 'insertion', BND: 'translocation', CPX: 'complex SV' }

function size(bases?: number | null): string {
  if (!bases) return ''
  if (bases >= 1e6) return `${(bases / 1e6).toFixed(bases >= 1e7 ? 0 : 1)} Mb`
  if (bases >= 1e3) return `${(bases / 1e3).toFixed(bases >= 1e4 ? 0 : 1)} kb`
  return `${bases} bp`
}

// What a row is called: gene and protein change; for CNVs and SVs, the genes and the size and kind of event.
function VariantName({ v }: { v: StoredVariant }) {
  if (structural(v)) {
    const genes = v.genes ?? []
    const what = [size(v.length), SV_WORD[v.sv_type ?? ''] ?? v.sv_type].filter(Boolean).join(' ')
    const named = genes.length === 0 ? 'no gene' : genes.length <= 3 ? genes.join(', ') : `${genes.slice(0, 2).join(', ')} +${genes.length - 2} genes`
    return <><span className={genes.length ? 'italic' : 'text-muted-foreground'}>{named}</span>{what && <span className="font-normal text-muted-foreground"> · {what}</span>}</>
  }
  return v.gene ? <><span className="italic">{v.gene}</span> {shortSeq(change(v))}</> : <>{shortSeq(v.build_variant_id)}</>
}

function quickMatch(v: StoredVariant, q: Quick): boolean {
  switch (q) {
    case 'stale': return v.stale
    case 'evidence': return v.evidence.length > 0
    case 'comment': return !!v.comment
    case 'manual': return !!v.override
    case 'changed': return !!v.auto_classification && v.auto_classification !== (v.computed_classification ?? v.classification)
    case 'failed': return v.failed_tools > 0
    case 'clinvar': return v.clinvar?.agreement === 'differs'
  }
}

// Page numbers to show: the first, the last and those around the current one, with gaps (null) between.
function pageList(current: number, pages: number): (number | null)[] {
  const keep = [...new Set([0, pages - 1, current - 1, current, current + 1])].filter((p) => p >= 0 && p < pages).sort((a, b) => a - b)
  const out: (number | null)[] = []
  keep.forEach((p, i) => {
    if (i && p - keep[i - 1] > 1) out.push(null)
    out.push(p)
  })
  return out
}

export function VariantsView({ ruleSet, refreshKey, onOpen, onRerun, onCurated }: {
  ruleSet: RuleSet; refreshKey: number; onOpen: (variantId: string) => void; onRerun: (variantIds: string[]) => void
  onCurated?: (r: VariantResult) => void  // a curation saved here, so an open variant card shows it too
}) {
  const [rows, setRows] = useState<StoredVariant[] | null>(null)
  const [error, setError] = useState('')
  const [search, setSearch] = useState('')
  const [type, setType] = useState('')
  const [gene, setGene] = useState('')
  const [cls, setCls] = useState('')
  const [quick, setQuick] = useState<Set<Quick>>(new Set())
  const [sort, setSort] = useState<{ key: SortKey; desc: boolean }>({ key: 'updated', desc: true })
  const [page, setPage] = useState(0)
  const [pageSize, setPageSizeState] = useState(storedPageSize)
  const setPageSize = (n: number) => {
    setPageSizeState(n)
    setPage(0)
    try { localStorage.setItem(PAGE_SIZE_KEY, String(n)) } catch { /* storage unavailable */ }
  }
  const [selected, setSelected] = useState<Set<string>>(new Set())
  const [staleDays, setStaleDays] = useState<number | null>(null)
  const [staleDraft, setStaleDraft] = useState('')
  const [staleStatus, setStaleStatus] = useState('')

  const load = useCallback(async () => {
    try {
      const out = await api.variants()
      setRows(out.variants)
      setStaleDays(out.stale_after_days)
      setStaleDraft(String(out.stale_after_days))
      setError('')
    } catch (e) {
      setError(`Backend not reachable: ${(e as Error).message}`)
    }
  }, [])
  useEffect(() => { load() }, [load, refreshKey])

  const saveStale = async () => {
    const days = Math.max(0, Math.round(Number(staleDraft)))
    if (!Number.isFinite(days) || days === staleDays) { setStaleDraft(String(staleDays ?? '')); return }
    setStaleStatus('Saving…')
    try {
      await api.saveSettings({ stale_after_days: days })
      await load()
      setStaleStatus('')
    } catch (e) {
      setStaleStatus(`Not saved: ${(e as Error).message}`)
    }
  }

  const all = rows ?? []
  // The metaclassifier model in use (picked in the Metaclassifier view) scores every row.
  const scores = useModelScores(null, `${refreshKey}-${all.length}`)
  const genes = useMemo(() => [...new Set(all.flatMap((v) => [v.gene, ...(v.genes ?? [])]).filter((g): g is string => !!g))].sort(), [all])
  const typeCounts = useMemo(() => Object.fromEntries(TYPES.map((t) => [t, all.filter((v) => v.variant_type === t).length])), [all])
  const quickCounts = useMemo(() => Object.fromEntries(QUICK.map(([q]) => [q, all.filter((v) => quickMatch(v, q)).length])), [all])

  const shown = useMemo(() => {
    const words = search.trim().toLowerCase().split(/\s+/).filter(Boolean)
    const out = all.filter((v) => {
      if (type && v.variant_type !== type) return false
      if (gene && v.gene !== gene && !(v.genes ?? []).includes(gene)) return false
      if (cls && (cls === 'none' ? !!classOf(v, ruleSet) : classOf(v, ruleSet) !== cls)) return false
      for (const q of quick) if (!quickMatch(v, q)) return false
      if (words.length) {
        const text = [v.gene, ...(v.genes ?? []), v.hgvsc, v.hgvsp, v.build_variant_id, v.consequence, v.comment, ...v.evidence.map((e) => `${e.code} ${e.note} ${e.reference}`)]
          .filter(Boolean).join(' ').toLowerCase()
        if (!words.every((w) => text.includes(w))) return false
      }
      return true
    })
    const rank = (v: StoredVariant) => { const i = CLASSES.indexOf(classOf(v, ruleSet) ?? ''); return i < 0 ? CLASSES.length : i }
    const cmp: Record<SortKey, (a: StoredVariant, b: StoredVariant) => number> = {
      updated: (a, b) => a.updated_at - b.updated_at,
      gene: (a, b) => (a.gene ?? '~').localeCompare(b.gene ?? '~') || a.build_variant_id.localeCompare(b.build_variant_id),
      position: (a, b) => {
        const x = locus(a), y = locus(b)
        return x.rank - y.rank || x.chrom.localeCompare(y.chrom) || x.pos - y.pos || a.variant_id.localeCompare(b.variant_id)
      },
      class: (a, b) => rank(b) - rank(a),
      model: (a, b) => (prob(a) ?? 0) - (prob(b) ?? 0),
    }
    // The metaclassifier's P(pathogenic); variants it does not score (no model, another type) go last either way.
    const prob = (v: StoredVariant) => scores?.scores.get(v.variant_id)?.probability
    const key: SortKey = sort.key === 'model' && !scores ? 'updated' : sort.key
    return out.sort((a, b) => {
      if (key === 'model') {
        const x = prob(a), y = prob(b)
        if (x === undefined || y === undefined) return x === y ? 0 : x === undefined ? 1 : -1
      }
      return (sort.desc ? -1 : 1) * cmp[key](a, b)
    })
  }, [all, search, type, gene, cls, quick, sort, ruleSet, scores])

  const toggleQuick = (q: Quick) => setQuick((s) => { const n = new Set(s); if (n.has(q)) n.delete(q); else n.add(q); return n })
  const toggleRow = (id: string) => setSelected((s) => { const n = new Set(s); if (n.has(id)) n.delete(id); else n.add(id); return n })
  // Pages: back to the first whenever the filters or the order change.
  useEffect(() => setPage(0), [search, type, gene, cls, quick, sort, ruleSet])
  const pages = Math.max(1, Math.ceil(shown.length / pageSize))
  const current = Math.min(page, pages - 1)
  const pageRows = shown.slice(current * pageSize, (current + 1) * pageSize)
  const allShownSelected = pageRows.length > 0 && pageRows.every((v) => selected.has(v.variant_id))
  const selectShown = () => setSelected((s) => {
    const n = new Set(s)
    for (const v of pageRows) { if (allShownSelected) n.delete(v.variant_id); else n.add(v.variant_id) }
    return n
  })
  const chosen = all.filter((v) => selected.has(v.variant_id)).map((v) => v.variant_id)
  const stale = all.filter((v) => v.stale).map((v) => v.variant_id)
  const filtered = !!(search || type || gene || cls || quick.size)
  const clear = () => { setSearch(''); setType(''); setGene(''); setCls(''); setQuick(new Set()) }

  // The variants that pass the filters (the selected ones among them, when any are selected), in the table's order.
  const toExport = useMemo(() => {
    const picked = shown.filter((v) => selected.has(v.variant_id))
    return (picked.length ? picked : shown).map((v) => v.variant_id)
  }, [shown, selected])
  const exportPicked = shown.some((v) => selected.has(v.variant_id))

  const remove = async (v: StoredVariant) => {
    if (!window.confirm(`Remove ${v.gene ? `${v.gene} ${change(v)}` : v.build_variant_id} from the variant database, with its comment and clinical evidence? The next time it is asked about, it is annotated again.`)) return
    try {
      await api.deleteVariant(v.variant_id)
      setSelected((s) => { const n = new Set(s); n.delete(v.variant_id); return n })
      load()
    } catch (e) {
      setError((e as Error).message)
    }
  }

  const sortHead = (key: SortKey, label: string, className = '') => (
    <th className={`px-2 py-2 font-normal ${className}`}>
      <button type="button" className="inline-flex items-center gap-0.5 hover:text-foreground"
        onClick={() => setSort((s) => ({ key, desc: s.key === key ? !s.desc : !ASCENDING.includes(key) }))}>
        {label}
        {sort.key === key && (sort.desc ? <ArrowDown className="h-3 w-3" /> : <ArrowUp className="h-3 w-3" />)}
      </button>
    </th>
  )

  return (
    <div className="space-y-4">
      <div className="flex flex-wrap items-end justify-between gap-3">
        <div>
          <h2 className="text-lg font-semibold">Variant database</h2>
          <p className="text-sm text-muted-foreground">
            Every interpreted variant with its annotations. A variant asked about again is taken from here; rerun it to refresh.
          </p>
        </div>
        <div className="flex items-center gap-2 text-sm">
          <label htmlFor="stale-days" className="text-xs text-muted-foreground">Out of date after</label>
          <input id="stale-days" type="number" min={0} step={1} className={`${field} w-20`} value={staleDraft}
            onChange={(e) => setStaleDraft(e.target.value)} onBlur={saveStale}
            onKeyDown={(e) => { if (e.key === 'Enter') (e.target as HTMLInputElement).blur() }} />
          <span className="text-xs text-muted-foreground">days</span>
          <InfoTip label="About out of date" text="Variants annotated longer ago than this get an exclamation mark, here and on their card. Databases such as ClinVar, gnomAD and the literature change, so an older result may miss evidence. 0 turns the mark off." />
          {staleStatus && <span className="text-xs text-muted-foreground">{staleStatus}</span>}
        </div>
      </div>

      {error && <p className="text-sm text-destructive" role="alert">{error}</p>}

      <section className="space-y-3 rounded-lg border bg-card p-3" aria-label="Filters">
        <div className="grid gap-2 sm:grid-cols-[2fr_1fr_1fr_1fr]">
          <input className={field} placeholder="Search gene, HGVS, position, comment…" aria-label="Search" value={search}
            onChange={(e) => setSearch(e.target.value)} />
          <select className={field} aria-label="Variant type" value={type} onChange={(e) => setType(e.target.value)}>
            <option value="">All variant types</option>
            {TYPES.filter((t) => typeCounts[t]).map((t) => <option key={t} value={t}>{t === 'Repeat' ? 'Tandem repeat' : t} ({typeCounts[t]})</option>)}
          </select>
          <select className={field} aria-label="Gene" value={gene} onChange={(e) => setGene(e.target.value)}>
            <option value="">All genes</option>
            {genes.map((g) => <option key={g} value={g}>{g}</option>)}
          </select>
          <select className={field} aria-label="Class" value={cls} onChange={(e) => setCls(e.target.value)}>
            <option value="">All classes</option>
            {CLASSES.map((c) => <option key={c} value={c}>{c}</option>)}
            <option value="none">Not classified</option>
          </select>
        </div>
        <div className="flex flex-wrap items-center gap-1.5">
          {QUICK.map(([q, label, help]) => (
            <button key={q} type="button" title={help} aria-pressed={quick.has(q)} onClick={() => toggleQuick(q)}
              className={`rounded-xs border px-2 py-0.5 text-xs transition-colors ${quick.has(q) ? 'border-foreground bg-foreground text-background' : 'hover:bg-accent'}`}>
              {label} <span className="opacity-70">{quickCounts[q]}</span>
            </button>
          ))}
          {filtered && <button type="button" className="ml-1 text-xs text-muted-foreground underline-offset-2 hover:underline" onClick={clear}>Clear filters</button>}
        </div>
      </section>

      <section className="rounded-lg border bg-card" aria-label="Stored variants">
        <div className="flex flex-wrap items-center justify-between gap-2 border-b px-4 py-2.5">
          <h3 className="text-sm font-medium">
            {rows === null ? <>Loading<Dots /></> : filtered ? `${shown.length} of ${all.length} variants` : `${all.length} variant${all.length === 1 ? '' : 's'}`}
          </h3>
          <span className="flex flex-wrap items-center gap-1.5">
            {shown.length > 0 && (
              <ExportDialog variantIds={toExport} ruleSet={ruleSet} scope={exportPicked ? 'selected' : filtered ? 'filtered' : 'all'} />
            )}
            {chosen.length > 0 && (
              <Button variant="outline" size="sm" className="h-7 gap-1 px-2" onClick={() => onRerun(chosen)}
                title="Annotate the selected variants again, as one new job">
                <RefreshCw className="h-3.5 w-3.5" /> Rerun selected ({chosen.length})
              </Button>
            )}
            {stale.length > 0 && (
              <Button variant="outline" size="sm" className="h-7 gap-1 px-2" onClick={() => onRerun(stale.slice(0, 100))}
                title={stale.length > 100 ? 'The first 100 out-of-date variants, as one new job' : 'Annotate every out-of-date variant again, as one new job'}>
                <RefreshCw className="h-3.5 w-3.5" /> Rerun out of date ({stale.length})
              </Button>
            )}
          </span>
        </div>
        {rows !== null && !all.length && (
          <p className="px-4 py-6 text-sm text-muted-foreground">No variants yet. Every variant you interpret is saved here with its annotations.</p>
        )}
        {all.length > 0 && (
          <div className="overflow-x-auto">
            <table className="w-full text-sm">
              <thead className="text-left text-xs text-muted-foreground">
                <tr>
                  <th className="w-8 py-2 pl-4 pr-1 font-normal">
                    <input type="checkbox" aria-label="Select all on this page" checked={allShownSelected} onChange={selectShown} className="align-middle" />
                  </th>
                  {sortHead('gene', 'Variant')}
                  {sortHead('position', 'Position')}
                  <th className="px-2 py-2 font-normal">Type</th>
                  {sortHead('class', 'Class')}
                  <th className="px-2 py-2 font-normal">ClinVar</th>
                  {scores && (
                    <th className="px-2 py-2 font-normal">
                      <span className="inline-flex items-center gap-1" title={scores.model.name}>
                        <button type="button" className="inline-flex items-center gap-0.5 hover:text-foreground" title="Sort on P(pathogenic): most pathogenic first, again for most benign first"
                          onClick={() => setSort((s) => ({ key: 'model', desc: s.key === 'model' ? !s.desc : true }))}>
                          Model
                          {sort.key === 'model' && (sort.desc ? <ArrowDown className="h-3 w-3" /> : <ArrowUp className="h-3 w-3" />)}
                        </button>
                        <InfoTip label="About the model column"
                        text={`P(pathogenic) from the metaclassifier “${scores.model.name}”, picked in Variants › Metaclassifier. “trained on”: the model learnt from this variant, so its score is in-sample, not an independent prediction.`} /></span>
                    </th>
                  )}
                  {sortHead('updated', 'Annotated')}
                  <th className="px-2 py-2 font-normal">Notes</th>
                  <th className="px-4 py-2 font-normal"><span className="sr-only">Actions</span></th>
                </tr>
              </thead>
              <tbody>
                {pageRows.map((v) => {
                  const c = classOf(v, ruleSet)
                  return (
                    <tr key={v.variant_id} className={`border-t align-top hover:bg-accent/40 ${selected.has(v.variant_id) ? 'bg-accent/30' : ''}`}>
                      <td className="py-2 pl-4 pr-1">
                        <input type="checkbox" aria-label={`Select ${v.build_variant_id}`} checked={selected.has(v.variant_id)}
                          onChange={() => toggleRow(v.variant_id)} className="align-middle" />
                      </td>
                      <td className="min-w-[12rem] max-w-[18rem] px-2 py-2">
                        {/* pr-1: room for the slant of an italic last letter, which overflow clipping would cut off */}
                        <button type="button" className="line-clamp-2 max-w-full break-words pr-1 text-left font-medium hover:underline"
                          onClick={() => onOpen(v.variant_id)}
                          title={`${structural(v) && v.genes?.length ? `${v.genes.join(', ')}\n` : ''}Open the full result (no service is called)`}>
                          <VariantName v={v} />
                        </button>
                        <span className="block truncate pr-1 font-mono text-xs text-muted-foreground" title={v.build_variant_id}>{shortSeq(v.build_variant_id)}</span>
                      </td>
                      <td className="whitespace-nowrap px-2 py-2 font-mono text-xs tabular-nums" title="GRCh38">
                        {(({ chrom, pos }) => `chr${chrom}:${pos.toLocaleString('en-US')}`)(locus(v))}
                      </td>
                      <td className="whitespace-nowrap px-2 py-2 text-xs">
                        {v.variant_type === 'Repeat' ? 'Repeat' : v.variant_type}{v.sv_type && v.variant_type !== 'Repeat' ? ` ${v.sv_type}` : ''}
                      </td>
                      <td className="px-2 py-2">
                        {c ? (
                          <span className={`whitespace-nowrap rounded-xs px-2 py-0.5 text-xs font-medium ${CLASS_STYLE[c] ?? 'border'}`}
                            title={[v.override ? `Manual class: ${v.override.reason}` : '',
                              v.override && v.computed_classification ? `Computed: ${v.computed_classification}` : '',
                              v.auto_classification && v.auto_classification !== (v.computed_classification ?? v.classification) ? `Automatically retrieved evidence alone: ${v.auto_classification}` : '',
                            ].filter(Boolean).join('\n') || undefined}>
                            {SHORT[c] ?? c}{v.evidence.length > 0 && v.evidence_kind !== 'none' ? ' ✎' : ''}
                          </span>
                        ) : <span className="text-xs text-muted-foreground">–</span>}
                        {v.override && (
                          <span className="ml-1 inline-flex items-center gap-0.5 whitespace-nowrap align-middle text-xs text-orange-800 dark:text-orange-400"
                            title={`Manual class set by a curator: ${v.override.reason}\nComputed: ${v.computed_classification ?? '–'}`}>
                            <UserPen className="h-3 w-3" aria-label="Manual class" />
                            {v.computed_classification && v.computed_classification !== v.classification && <span className="text-muted-foreground">({SHORT[v.computed_classification] ?? v.computed_classification})</span>}
                          </span>
                        )}
                        {v.failed_tools > 0 && (
                          <span className="ml-1 whitespace-nowrap text-xs text-amber-700 dark:text-amber-400" title="Scoring tools failed; rerun to complete the evidence">
                            ⚠ {v.failed_tools}
                          </span>
                        )}
                      </td>
                      <td className="px-2 py-2 text-xs text-muted-foreground">
                        {v.clinvar?.classification
                          ? <span className={v.clinvar.agreement === 'differs' ? 'text-amber-700 dark:text-amber-400' : ''}>
                              {v.clinvar.classification} {'★'.repeat(v.clinvar.stars)}
                            </span>
                          : '–'}
                      </td>
                      {scores && <td className="px-2 py-2"><ModelScoreCell scores={scores} variantId={v.variant_id} variantType={v.variant_type} /></td>}
                      <td className="whitespace-nowrap px-2 py-2 text-xs">
                        <span className="inline-flex items-center gap-1.5" title={ageText(v.updated_at)}>
                          {fmtDate(v.updated_at)} <StaleMark info={v} />
                        </span>
                      </td>
                      <td className="max-w-[16rem] px-2 py-2 text-xs">
                        {v.evidence.length > 0 && (
                          <span className="mb-0.5 flex flex-wrap gap-1">
                            {v.evidence.map((e, i) => (
                              <span key={e.id ?? i} title={[e.note, e.reference].filter(Boolean).join(' · ')}
                                className="rounded-xs border border-orange-700/40 bg-orange-100 px-1 font-mono text-[11px] text-orange-900 dark:bg-orange-950 dark:text-orange-200">
                                {e.code}
                              </span>
                            ))}
                          </span>
                        )}
                        {v.comment && <span className="line-clamp-2 text-muted-foreground" title={v.comment}>{v.comment}</span>}
                      </td>
                      <td className="whitespace-nowrap px-4 py-1.5 text-right">
                        <CurationButton compact variantId={v.variant_id} info={v} kind={v.evidence_kind} onSaved={(r) => { load(); onCurated?.(r) }}
                          computed={v.computed_classification} />
                        <Button variant="ghost" size="sm" className="h-7 w-7 p-0" aria-label="Rerun" title="Annotate again"
                          onClick={() => onRerun([v.variant_id])}>
                          <RefreshCw className="h-3.5 w-3.5" />
                        </Button>
                        <Button variant="ghost" size="sm" className="h-7 w-7 p-0" aria-label="Open" title="Open the full result"
                          onClick={() => onOpen(v.variant_id)}>
                          <ExternalLink className="h-3.5 w-3.5" />
                        </Button>
                        <Button variant="ghost" size="sm" className="h-7 w-7 p-0" aria-label="Remove from the database" title="Remove from the database"
                          onClick={() => remove(v)}>
                          <Trash2 className="h-3.5 w-3.5" />
                        </Button>
                      </td>
                    </tr>
                  )
                })}
                {all.length > 0 && !shown.length && (
                  <tr><td colSpan={scores ? 10 : 9} className="px-4 py-6 text-center text-sm text-muted-foreground">No variant matches these filters.</td></tr>
                )}
              </tbody>
            </table>
          </div>
        )}
        {shown.length > 0 && (
          <nav className="flex flex-wrap items-center justify-between gap-2 border-t px-4 py-2 text-xs text-muted-foreground" aria-label="Pages">
            <span>
              {current * pageSize + 1}–{Math.min((current + 1) * pageSize, shown.length)} of {shown.length}
            </span>
            <span className="flex items-center gap-1">
              <Button variant="ghost" size="sm" className="h-7 w-7 p-0" aria-label="Previous page" disabled={current === 0}
                onClick={() => setPage(current - 1)}>
                <ChevronLeft className="h-4 w-4" />
              </Button>
              {pageList(current, pages).map((p, i) => p === null
                ? <span key={`gap-${i}`} className="px-1">…</span>
                : (
                  <button key={p} type="button" onClick={() => setPage(p)} aria-current={p === current ? 'page' : undefined}
                    className={`h-7 min-w-7 rounded-xs px-1.5 tabular-nums ${p === current ? 'bg-foreground text-background' : 'hover:bg-accent hover:text-foreground'}`}>
                    {p + 1}
                  </button>
                ))}
              <Button variant="ghost" size="sm" className="h-7 w-7 p-0" aria-label="Next page" disabled={current >= pages - 1}
                onClick={() => setPage(current + 1)}>
                <ChevronRight className="h-4 w-4" />
              </Button>
            </span>
            <label className="flex items-center gap-1.5">
              Rows per page
              <select className={`${field} py-0.5 text-xs`} value={pageSize} onChange={(e) => setPageSize(Number(e.target.value))}>
                {PAGE_SIZES.map((n) => <option key={n} value={n}>{n}</option>)}
              </select>
            </label>
          </nav>
        )}
      </section>
    </div>
  )
}
