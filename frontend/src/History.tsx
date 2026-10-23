// Sidebar history: jobs still running (they keep going in the background) and every finished
// job saved on the backend; both can be opened.
import { FileText, Share2, X } from 'lucide-react'
import type { HistoryEntry, RuleSet } from './api'
import { Dots } from './Dots'
import { DATE_LOCALE, shortSeq } from './utils'

const DOT: Record<string, string> = {
  Pathogenic: 'bg-red-600',
  'Likely pathogenic': 'bg-orange-500',
  'Uncertain significance': 'bg-zinc-400',
  'Likely benign': 'bg-emerald-500',
  Benign: 'bg-emerald-700',
}

const SHORT: Record<string, string> = {
  Pathogenic: 'P',
  'Likely pathogenic': 'LP',
  'Uncertain significance': 'VUS',
  'Likely benign': 'LB',
  Benign: 'B',
}

function when(seconds: number): string {
  const d = new Date(seconds * 1000)
  const today = new Date()
  return d.toDateString() === today.toDateString()
    ? d.toLocaleTimeString(DATE_LOCALE, { hour: '2-digit', minute: '2-digit' })
    : d.toLocaleDateString(DATE_LOCALE, { day: 'numeric', month: 'short' })
}

export function title(e: HistoryEntry): string {
  if (e.kind === 'vcf') return e.input || 'VCF'
  const v = e.variants[0]
  if (!v) return e.input || e.id
  const change = (v.hgvsp || v.hgvsc)?.split(':').pop()
  return shortSeq(v.gene ? `${v.gene} ${change ?? ''}`.trim() : v.build_variant_id)
}

function subtitle(e: HistoryEntry): string {
  if (e.status === 'running') return e.variants[0] ? shortSeq(e.variants[0].build_variant_id) : ''
  if (e.kind === 'vcf') return `${e.variants.length} variant${e.variants.length === 1 ? '' : 's'} interpreted`
  if (e.status === 'error' && !e.variants.length) return `${shortSeq(e.input ?? '')} · failed`
  return shortSeq(e.variants[0]?.build_variant_id ?? e.input ?? '')
}

export function HistoryPanel({ entries, activeId, onOpen, onDelete, ruleSet }: {
  entries: HistoryEntry[]
  activeId: string | null
  ruleSet: RuleSet
  onOpen: (e: HistoryEntry) => void
  onDelete: (e: HistoryEntry) => void
}) {
  return (
    <section className="space-y-1 px-3 pt-5 text-sm" aria-label="History">
      <h3 className="px-1 font-medium">History</h3>
      {!entries.length && <p className="px-1 text-xs text-muted-foreground">Interpreted variants appear here.</p>}
      <ul className="space-y-0.5">
        {entries.map((e) => {
          const classes = e.variants.map((v) => v.classifications?.[ruleSet] ?? v.classification).filter((c): c is string => !!c)
          return (
            <li key={e.id} className="group relative">
              <button
                type="button"
                onClick={() => onOpen(e)}
                aria-current={e.id === activeId ? 'true' : undefined}
                className={`w-full rounded-xs px-2 py-1.5 pr-7 text-left outline-none transition-colors hover:bg-accent focus-visible:bg-accent ${
                  e.id === activeId ? 'bg-accent' : ''
                }`}
              >
                <div className="flex items-center gap-1.5">
                  {e.shared && <Share2 className="h-3.5 w-3.5 shrink-0 text-muted-foreground" aria-label="Shared analysis" />}
                  {e.kind === 'vcf' && <FileText className="h-3.5 w-3.5 shrink-0 text-muted-foreground" aria-hidden />}
                  <span className="truncate font-medium">{title(e)}</span>
                </div>
                <div className="flex items-center gap-1.5 text-xs text-muted-foreground">
                  {e.status === 'running' && (
                    <span className="flex shrink-0 items-center text-foreground">Scoring<Dots /></span>
                  )}
                  {e.status !== 'running' && e.kind !== 'vcf' && classes[0] && (
                    <span className="flex shrink-0 items-center gap-1" title={classes[0]}>
                      <span className={`h-2 w-2 rounded-[1px] ${DOT[classes[0]] ?? 'bg-zinc-400'}`} />
                      {SHORT[classes[0]] ?? classes[0]}
                    </span>
                  )}
                  <span className="truncate font-mono">{subtitle(e)}</span>
                  <span className="ml-auto shrink-0">{when(e.created_at)}</span>
                </div>
              </button>
              <button
                type="button"
                onClick={() => onDelete(e)}
                aria-label={e.status === 'running' ? `Cancel scoring ${title(e)}` : `Remove ${title(e)} from history`}
                title={e.status === 'running' ? 'Cancel this scoring' : 'Remove from history'}
                className="absolute right-1 top-1.5 rounded-xs p-0.5 text-muted-foreground opacity-0 outline-none hover:text-foreground focus-visible:opacity-100 group-hover:opacity-100 [@media(hover:none)]:opacity-100"
              >
                <X className="h-3.5 w-3.5" />
              </button>
            </li>
          )
        })}
      </ul>
    </section>
  )
}
