// Export dialog of the Variants tab: the file format and which annotation columns to write
// (backend services/export.py, POST /variants/export and /variants/export/columns).
import { useEffect, useState } from 'react'
import { ChevronDown, ChevronRight, Download } from 'lucide-react'
import { Button } from './ui/button'
import { Dialog, DialogContent, DialogDescription, DialogTitle } from './ui/dialog'
import { Dots } from './Dots'
import { api, type ExportColumnGroup, type ExportFormat, type RuleSet } from './api'

const FORMATS: [ExportFormat, string, string][] = [
  ['csv', 'CSV', 'One row per variant, comma-separated'],
  ['tsv', 'TSV', 'One row per variant, tab-separated'],
  ['jsonl', 'JSON Lines', 'One line per variant: the chosen columns, and the full stored record if you want it'],
]

// Per viewer: the format and the columns left out, so columns that appear later are in by default.
const FORMAT_KEY = 'variants-export-format'
const LEFT_OUT_KEY = 'variants-export-left-out'
function stored<T>(key: string, fallback: T, ok: (v: unknown) => boolean): T {
  try {
    const raw = localStorage.getItem(key)
    if (raw !== null) {
      const v = JSON.parse(raw)
      if (ok(v)) return v as T
    }
  } catch { /* storage unavailable */ }
  return fallback
}
function keep(key: string, value: unknown) {
  try { localStorage.setItem(key, JSON.stringify(value)) } catch { /* storage unavailable */ }
}

export function ExportDialog({ variantIds, scope, ruleSet }: {
  variantIds: string[]; scope: string; ruleSet: RuleSet  // scope: what is exported, e.g. "filtered", for the button
}) {
  const [open, setOpen] = useState(false)
  const [format, setFormatState] = useState<ExportFormat>(() => stored(FORMAT_KEY, 'csv', (v) => FORMATS.some(([k]) => k === v)))
  const [leftOut, setLeftOutState] = useState<Set<string>>(() => new Set(stored<string[]>(LEFT_OUT_KEY, [], Array.isArray)))
  const [notes, setNotes] = useState(false)  // never remembered: patient context only when asked for each time
  const [full, setFull] = useState(true)
  const [groups, setGroups] = useState<ExportColumnGroup[] | null>(null)
  const [expanded, setExpanded] = useState<Set<string>>(new Set())
  const [busy, setBusy] = useState(false)
  const [error, setError] = useState('')

  const setFormat = (f: ExportFormat) => { setFormatState(f); keep(FORMAT_KEY, f) }
  const setLeftOut = (next: Set<string>) => { setLeftOutState(next); keep(LEFT_OUT_KEY, [...next]) }

  useEffect(() => {
    if (!open) return
    setGroups(null)
    setError('')
    api.exportColumns({ variant_ids: variantIds, rule_set: ruleSet })
      .then((out) => setGroups(out.groups))
      .catch((e) => setError(`Columns not loaded: ${(e as Error).message}`))
  }, [open, variantIds, ruleSet])

  const isOn = (g: ExportColumnGroup, c: string) => c === 'variant_id' || (g.key === 'notes' ? notes : !leftOut.has(c))
  const toggleColumn = (g: ExportColumnGroup, c: string) => {
    if (c === 'variant_id') return
    if (g.key === 'notes') { setNotes(!notes); return }
    const next = new Set(leftOut)
    if (next.has(c)) next.delete(c); else next.add(c)
    setLeftOut(next)
  }
  const toggleGroup = (g: ExportColumnGroup) => {
    if (g.key === 'notes') { setNotes(!notes); return }
    const allOn = g.columns.every((c) => isOn(g, c))
    const next = new Set(leftOut)
    for (const c of g.columns) if (c !== 'variant_id') { if (allOn) next.add(c); else next.delete(c) }
    setLeftOut(next)
  }
  const toggleExpanded = (key: string) => setExpanded((s) => { const n = new Set(s); if (n.has(key)) n.delete(key); else n.add(key); return n })
  const chosen = (groups ?? []).flatMap((g) => g.columns.filter((c) => isOn(g, c)))

  const run = async () => {
    setBusy(true)
    setError('')
    try {
      const { blob, name } = await api.exportVariants({
        variant_ids: variantIds, format, rule_set: ruleSet, include_notes: notes, columns: chosen, full_record: full,
      })
      const url = URL.createObjectURL(blob)
      const a = document.createElement('a')
      a.href = url
      a.download = name
      document.body.appendChild(a)
      a.click()
      a.remove()
      setTimeout(() => URL.revokeObjectURL(url), 1000)
      setOpen(false)
    } catch (e) {
      setError(`Export failed: ${(e as Error).message}`)
    } finally {
      setBusy(false)
    }
  }

  return (
    <Dialog open={open} onOpenChange={setOpen}>
      <Button variant="outline" size="sm" className="h-7 gap-1 px-2" onClick={() => setOpen(true)}
        title={`Download the ${scope} variants with their annotations; choose the format and columns`}>
        <Download className="h-3.5 w-3.5" /> Export {scope} ({variantIds.length})
      </Button>
      <DialogContent>
        <div className="border-b px-5 py-4 pr-12">
          <DialogTitle>Export variants</DialogTitle>
          <DialogDescription>
            {scope === 'all' ? `All ${variantIds.length}` : `${variantIds.length} ${scope}`} variant{variantIds.length === 1 ? '' : 's'}, with classes under the rule set chosen in the sidebar.
          </DialogDescription>
        </div>
        <div className="flex-1 space-y-5 overflow-y-auto px-5 py-4 text-sm">
          <section className="space-y-1.5">
            <h3 className="font-medium">Format</h3>
            <div className="flex flex-wrap gap-1.5" role="radiogroup" aria-label="Format">
              {FORMATS.map(([k, label, help]) => (
                <button key={k} type="button" role="radio" aria-checked={format === k} title={help} onClick={() => setFormat(k)}
                  className={`rounded-xs border px-2.5 py-1 text-xs transition-colors ${format === k ? 'border-foreground bg-foreground text-background' : 'hover:bg-accent'}`}>
                  {label}
                </button>
              ))}
            </div>
            <p className="text-xs text-muted-foreground">{FORMATS.find(([k]) => k === format)?.[2]}</p>
            {format === 'jsonl' && (
              <label className="flex items-center gap-2 text-xs">
                <input type="checkbox" checked={full} onChange={(e) => setFull(e.target.checked)} />
                Full stored record per variant (the result, every tool's output and the case), next to the columns
              </label>
            )}
          </section>
          <section className="space-y-1.5">
            <div className="flex items-baseline justify-between gap-2">
              <h3 className="font-medium">Columns</h3>
              {groups && <span className="text-xs text-muted-foreground">{chosen.length} chosen</span>}
            </div>
            {!groups && !error && <p className="text-xs text-muted-foreground">Loading<Dots /></p>}
            {groups && (
              <ul className="divide-y rounded-xs border">
                {groups.map((g) => {
                  const on = g.columns.filter((c) => isOn(g, c)).length
                  const unfolded = expanded.has(g.key)
                  return (
                    <li key={g.key} className="px-3 py-2">
                      <div className="flex items-start gap-2">
                        <input type="checkbox" className="mt-1" aria-label={g.label} checked={on === g.columns.length}
                          ref={(el) => { if (el) el.indeterminate = on > 0 && on < g.columns.length }}
                          disabled={g.columns.every((c) => c === 'variant_id')} onChange={() => toggleGroup(g)} />
                        <div className="min-w-0 flex-1">
                          <button type="button" className="flex w-full items-center gap-1 text-left font-medium" onClick={() => toggleExpanded(g.key)}
                            aria-expanded={unfolded}>
                            {unfolded ? <ChevronDown className="h-3.5 w-3.5 shrink-0" /> : <ChevronRight className="h-3.5 w-3.5 shrink-0" />}
                            {g.label}
                            <span className="ml-auto text-xs font-normal text-muted-foreground">{on} of {g.columns.length}</span>
                          </button>
                          <p className={`text-xs ${g.key === 'notes' ? 'text-orange-800 dark:text-orange-400' : 'text-muted-foreground'}`}>{g.description}</p>
                          {unfolded && (
                            <div className="mt-1.5 grid grid-cols-1 gap-x-3 gap-y-0.5 sm:grid-cols-2">
                              {g.columns.map((c) => (
                                <label key={c} className="flex min-w-0 items-center gap-1.5 font-mono text-xs">
                                  <input type="checkbox" checked={isOn(g, c)} disabled={c === 'variant_id'} onChange={() => toggleColumn(g, c)} />
                                  <span className="truncate" title={c === 'variant_id' ? 'Always included, so rows can be joined back' : c}>{c}</span>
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
            )}
          </section>
        </div>
        <div className="flex items-center gap-2 border-t px-5 py-3">
          <Button variant="outline" size="sm" className="gap-1" onClick={run} disabled={busy || !groups}>
            {busy ? <>Exporting<Dots /></> : <><Download className="h-3.5 w-3.5" /> Download</>}
          </Button>
          {error && <span className="text-xs text-destructive" role="alert">{error}</span>}
        </div>
      </DialogContent>
    </Dialog>
  )
}
