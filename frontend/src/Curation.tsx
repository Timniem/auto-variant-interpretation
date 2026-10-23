// A curator's comment and clinical evidence on a stored variant (backend variant_db.py, services/manual_evidence.py),
// a class set by hand, and when its annotations were last refreshed. The notepad-and-pencil button opens the editor.
import { useEffect, useState } from 'react'
import { NotebookPen, Plus, RefreshCw, Trash2, UserPen } from 'lucide-react'
import { Button } from './ui/button'
import { Dialog, DialogContent, DialogDescription, DialogTitle } from './ui/dialog'
import { Dots } from './Dots'
import { api, type CuratorEvidence, type ManualClass, type EvidenceKind, type StoredInfo, type VariantResult } from './api'
import { DATE_LOCALE } from './utils'

const field = 'w-full rounded-xs bg-background border px-2 py-1.5 text-sm outline-none focus-visible:ring-1 focus-visible:ring-ring'
const label = 'block text-xs font-medium text-muted-foreground mb-1'

const PATHOGENIC_CODES = ['PVS1', 'PS1', 'PS2', 'PS3', 'PS4', 'PM1', 'PM2', 'PM3', 'PM4', 'PM5', 'PM6', 'PP1', 'PP2', 'PP3', 'PP4', 'PP5']
const BENIGN_CODES = ['BA1', 'BS1', 'BS2', 'BS3', 'BS4', 'BP1', 'BP2', 'BP3', 'BP4', 'BP5', 'BP6', 'BP7']
const DEFAULT_STRENGTH: Record<string, string> = { PVS: 'very_strong', PS: 'strong', PM: 'moderate', PP: 'supporting', BA: 'stand_alone', BS: 'strong', BP: 'supporting' }
const STRENGTHS = ['supporting', 'moderate', 'strong', 'very_strong']
// What a curator usually adds: the evidence the rules cannot see (case data, segregation, functional studies).
const CODE_HINT: Record<string, string> = {
  PS2: 'de novo, parents confirmed', PS3: 'functional study shows damage', PS4: 'more often in affected than controls',
  PM3: 'in trans with a pathogenic variant (recessive)', PM6: 'assumed de novo', PP1: 'segregates with disease',
  PP4: 'phenotype specific for the gene', BS2: 'healthy adult carriers', BS3: 'functional study shows no damage',
  BS4: 'does not segregate', BP2: 'in cis or trans with a pathogenic variant', BP5: 'other cause found',
}
const CNV_HINT = 'Section 4 (case evidence, e.g. 4A to 4O) or 5 (inheritance, e.g. 5A to 5H), with its points'

export const CLASSES = ['Pathogenic', 'Likely pathogenic', 'Uncertain significance', 'Likely benign', 'Benign']

const defaultStrength = (code: string) => DEFAULT_STRENGTH[code.replace(/\d+$/, '')] ?? 'supporting'

export function fmtDate(seconds?: number | null): string {
  if (!seconds) return ''
  return new Date(seconds * 1000).toLocaleDateString(DATE_LOCALE, { day: 'numeric', month: 'short', year: 'numeric' })
}

export function ageText(seconds?: number | null): string {
  if (!seconds) return ''
  const days = Math.floor((Date.now() / 1000 - seconds) / 86400)
  return days < 1 ? 'today' : days === 1 ? 'yesterday' : days < 60 ? `${days} days ago` : `${Math.round(days / 30.4)} months ago`
}

// The exclamation mark of a stored variant older than the chosen term.
export function StaleMark({ info }: { info: Pick<StoredInfo, 'stale' | 'stale_after_days' | 'updated_at'> }) {
  if (!info.stale) return null
  return (
    <span role="img" aria-label="Annotations out of date"
      title={`Annotated ${ageText(info.updated_at)}, longer ago than the ${info.stale_after_days} days set in Settings. Rerun to refresh the annotations.`}
      className="inline-flex h-4 w-4 shrink-0 items-center justify-center rounded-xs bg-amber-500 text-[11px] font-bold leading-none text-white">!</span>
  )
}

function evidenceLabel(e: CuratorEvidence): string {
  if (e.points != null) return `${e.code} (${e.points > 0 ? '+' : ''}${e.points})`
  const s = e.strength && e.strength !== defaultStrength(e.code) ? `_${e.strength.replace('_', ' ')}` : ''
  return `${e.code}${s}`
}

// On the variant card: when the annotations were made, rerun, the notepad button, and the curator's notes.
export function StoredPanel({ r, onRerun, onCurated }: {
  r: VariantResult; onRerun?: (variantId: string) => void; onCurated?: (r: VariantResult) => void
}) {
  const db = r.database
  if (!db) return null
  return (
    <div className="space-y-2 rounded-lg border bg-muted/40 px-3 py-2 text-sm">
      <div className="flex flex-wrap items-center gap-x-2 gap-y-1">
        <StaleMark info={db} />
        <span className="text-xs text-muted-foreground">
          {db.reused ? 'From the variant database · ' : ''}annotated {fmtDate(db.updated_at)} ({ageText(db.updated_at)})
          {db.created_at && fmtDate(db.created_at) !== fmtDate(db.updated_at) ? ` · first ${fmtDate(db.created_at)}` : ''}
        </span>
        <span className="ml-auto flex items-center gap-1">
          {onRerun && (
            <Button variant="ghost" size="sm" className="h-7 gap-1 px-2" onClick={() => onRerun(r.variant.variant_id)}
              title="Annotate this variant again with every tool, the papers and the model. The comment and clinical evidence are kept.">
              <RefreshCw className="h-3.5 w-3.5" /> Rerun
            </Button>
          )}
          {onCurated && <CurationButton variantId={r.variant.variant_id} info={db} kind={db.evidence_kind ?? 'acmg'} onSaved={onCurated}
            computed={r.acmg?.override?.computed ?? r.acmg?.classification} />}
        </span>
      </div>
      {db.override && <ManualClassNote override={db.override} computed={r.acmg?.override?.computed} />}
      {db.comment && (
        <div>
          <p className="whitespace-pre-wrap break-words">{db.comment}</p>
          {db.comment_updated_at && <p className="text-xs text-muted-foreground">Comment, {fmtDate(db.comment_updated_at)}</p>}
        </div>
      )}
      {db.evidence.length > 0 && (
        <ul className="space-y-1">
          {db.evidence.map((e, i) => (
            <li key={e.id ?? i} className="flex gap-2 text-xs">
              <span className="shrink-0 rounded-xs border border-orange-700/40 bg-orange-100 px-1.5 py-0.5 font-mono text-orange-900 dark:bg-orange-950 dark:text-orange-200"
                title="Clinical evidence added by a curator; counted in the class">
                {evidenceLabel(e)}
              </span>
              <span className="min-w-0 pt-0.5">
                {e.note || 'No note'}
                {e.reference && <span className="text-muted-foreground"> · {e.reference}</span>}
              </span>
            </li>
          ))}
        </ul>
      )}
    </div>
  )
}

// The curator's class, its reason and the class the rules and evidence give.
export function ManualClassNote({ override, computed }: { override: ManualClass; computed?: string | null }) {
  return (
    <div className="flex gap-2 text-xs">
      <span className="inline-flex shrink-0 items-center gap-1 rounded-xs border border-orange-700/40 bg-orange-100 px-1.5 py-0.5 font-medium text-orange-900 dark:bg-orange-950 dark:text-orange-200"
        title="A class a curator set by hand. It is kept when the variant is rerun.">
        <UserPen className="h-3 w-3" /> Manual class
      </span>
      <span className="min-w-0 pt-0.5">
        <span className="font-medium">{override.classification}</span>
        {computed && computed !== override.classification && <span className="text-muted-foreground"> (computed: {computed})</span>}
        {' · '}{override.reason}
        {override.updated_at && <span className="text-muted-foreground"> · {fmtDate(override.updated_at)}</span>}
      </span>
    </div>
  )
}

type Draft = CuratorEvidence & { key: number }
let nextKey = 1

// The notepad-and-pencil button and its editor.
export function CurationButton({ variantId, info, kind, onSaved, title, compact, computed }: {
  variantId: string; info: Pick<StoredInfo, 'comment' | 'evidence' | 'override'>; kind: EvidenceKind
  onSaved: (r: VariantResult) => void; title?: string; compact?: boolean
  computed?: string | null  // the class the rules and evidence give, shown beside the manual class
}) {
  const [open, setOpen] = useState(false)
  const [comment, setComment] = useState('')
  const [items, setItems] = useState<Draft[]>([])
  const [manual, setManual] = useState('')
  const [reason, setReason] = useState('')
  const [saving, setSaving] = useState(false)
  const [error, setError] = useState('')

  useEffect(() => {
    if (!open) return
    setComment(info.comment ?? '')
    setItems(info.evidence.map((e) => ({ ...e, key: nextKey++ })))
    setManual(info.override?.classification ?? '')
    setReason(info.override?.reason ?? '')
    setError('')
  }, [open])  // loaded once per opening, so a refreshing list does not wipe the edits

  const update = (key: number, patch: Partial<Draft>) => setItems((xs) => xs.map((x) => (x.key === key ? { ...x, ...patch } : x)))
  const add = () => setItems((xs) => [...xs, kind === 'points'
    ? { key: nextKey++, code: '4A', points: 0.3, note: '', reference: '' }
    : { key: nextKey++, code: 'PS4', strength: 'strong', note: '', reference: '' }])

  const save = async () => {
    if (manual && !reason.trim()) {
      setError('Give a reason for the manual class.')
      return
    }
    setSaving(true)
    setError('')
    try {
      const evidence = kind === 'none' ? undefined : items.map(({ key: _key, ...e }) => e)
      const override = manual ? { classification: manual, reason: reason.trim() } : null
      const out = await api.saveCuration(variantId, { comment, evidence, override })
      onSaved(out.result)
      setOpen(false)
    } catch (e) {
      setError((e as Error).message)
    } finally {
      setSaving(false)
    }
  }

  const has = !!info.comment || info.evidence.length > 0 || !!info.override
  return (
    <Dialog open={open} onOpenChange={setOpen}>
      <Button variant="ghost" size="sm" className={compact ? 'h-7 w-7 p-0' : 'h-7 gap-1 px-2'} onClick={() => setOpen(true)}
        aria-label="Edit comment, clinical evidence and class" title={title ?? 'Edit the comment, clinical evidence and class'}>
        <NotebookPen className={`h-3.5 w-3.5 ${has ? 'text-orange-700 dark:text-orange-400' : ''}`} />{!compact && ' Notes'}
      </Button>
      <DialogContent>
        <div className="border-b px-5 py-4 pr-12">
          <DialogTitle>Comment, clinical evidence and class</DialogTitle>
          <DialogDescription className="font-mono text-xs">{variantId}</DialogDescription>
        </div>
        <div className="flex-1 space-y-5 overflow-y-auto px-5 py-4 text-sm">
          <section>
            <label className={label} htmlFor="curation-comment">Comment (shown on the variant card)</label>
            <textarea id="curation-comment" rows={4} className={`${field} resize-y`} value={comment}
              placeholder="e.g. Seen in two families at our lab; segregation pending."
              onChange={(e) => setComment(e.target.value)} />
          </section>
          {kind === 'none' ? (
            <p className="text-xs text-muted-foreground">
              Tandem repeats are classified by their repeat length, so clinical evidence is not counted for them. Use the comment instead.
            </p>
          ) : (
            <section className="space-y-2">
              <div>
                <h3 className="font-medium">Clinical evidence</h3>
                <p className="text-xs text-muted-foreground">
                  {kind === 'points'
                    ? `ACMG/ClinGen CNV evidence the rules cannot see: ${CNV_HINT}. The points are added to the total.`
                    : 'ACMG/AMP criteria the rules cannot see, such as case data, segregation or functional studies. They are counted in the class under every rule set, marked as manual; one with the same code as a rule-applied criterion replaces it.'}
                </p>
              </div>
              {items.map((e) => (
                <div key={e.key} className="space-y-2 rounded-lg border p-3">
                  <div className="grid grid-cols-[1fr_1fr_auto] items-end gap-2">
                    <div>
                      <label className={label} htmlFor={`code-${e.key}`}>{kind === 'points' ? 'Evidence item' : 'Criterion'}</label>
                      {kind === 'points' ? (
                        <input id={`code-${e.key}`} className={`${field} font-mono`} value={e.code} placeholder="4A"
                          onChange={(ev) => update(e.key, { code: ev.target.value.toUpperCase() })} />
                      ) : (
                        <select id={`code-${e.key}`} className={field} value={e.code}
                          onChange={(ev) => update(e.key, { code: ev.target.value, strength: defaultStrength(ev.target.value) })}>
                          <optgroup label="Pathogenic">{PATHOGENIC_CODES.map((c) => <option key={c} value={c}>{c}{CODE_HINT[c] ? ` · ${CODE_HINT[c]}` : ''}</option>)}</optgroup>
                          <optgroup label="Benign">{BENIGN_CODES.map((c) => <option key={c} value={c}>{c}{CODE_HINT[c] ? ` · ${CODE_HINT[c]}` : ''}</option>)}</optgroup>
                        </select>
                      )}
                    </div>
                    <div>
                      {kind === 'points' ? (
                        <>
                          <label className={label} htmlFor={`points-${e.key}`}>Points</label>
                          <input id={`points-${e.key}`} type="number" step={0.05} min={-2} max={2} className={field} value={e.points ?? 0}
                            onChange={(ev) => update(e.key, { points: Number(ev.target.value) })} />
                        </>
                      ) : (
                        <>
                          <label className={label} htmlFor={`strength-${e.key}`}>Strength</label>
                          <select id={`strength-${e.key}`} className={field} value={e.strength ?? defaultStrength(e.code)} disabled={e.code === 'BA1'}
                            onChange={(ev) => update(e.key, { strength: ev.target.value })}>
                            {(e.code === 'BA1' ? ['stand_alone'] : STRENGTHS).map((s) => <option key={s} value={s}>{s.replace('_', ' ')}</option>)}
                          </select>
                        </>
                      )}
                    </div>
                    <Button variant="ghost" size="icon" className="h-8 w-8" aria-label="Remove this item" title="Remove"
                      onClick={() => setItems((xs) => xs.filter((x) => x.key !== e.key))}>
                      <Trash2 className="h-4 w-4" />
                    </Button>
                  </div>
                  <div>
                    <label className={label} htmlFor={`note-${e.key}`}>What it rests on</label>
                    <input id={`note-${e.key}`} className={field} value={e.note} placeholder="e.g. Segregates in 3 affected relatives"
                      onChange={(ev) => update(e.key, { note: ev.target.value })} />
                  </div>
                  <div>
                    <label className={label} htmlFor={`ref-${e.key}`}>Reference</label>
                    <input id={`ref-${e.key}`} className={field} value={e.reference} placeholder="PMID, family or case number, lab report"
                      onChange={(ev) => update(e.key, { reference: ev.target.value })} />
                  </div>
                </div>
              ))}
              <Button variant="outline" size="sm" className="h-7 gap-1" onClick={add}><Plus className="h-3.5 w-3.5" /> Add evidence</Button>
            </section>
          )}
          <section className="space-y-2">
            <div>
              <h3 className="font-medium">Manual class</h3>
              <p className="text-xs text-muted-foreground">
                Sets the class by hand, in place of the one the rules and evidence give
                {computed ? <> (now <span className="font-medium text-foreground">{computed}</span>)</> : ''}.
                It is shown as a manual class, kept when the variant is rerun, and needs a reason.
              </p>
            </div>
            <div>
              <label className={label} htmlFor="manual-class">Class</label>
              <select id="manual-class" className={field} value={manual} onChange={(e) => setManual(e.target.value)}>
                <option value="">No manual class (use the computed class)</option>
                {CLASSES.map((c) => <option key={c} value={c}>{c}</option>)}
              </select>
            </div>
            {manual && (
              <div>
                <label className={label} htmlFor="manual-reason">Reason (required)</label>
                <textarea id="manual-reason" rows={2} className={`${field} resize-y`} value={reason} required
                  placeholder="e.g. Discussed at the MDT; functional data from a collaborating lab"
                  onChange={(e) => setReason(e.target.value)} />
              </div>
            )}
          </section>
        </div>
        <div className="flex items-center gap-2 border-t px-5 py-3">
          <Button variant="outline" size="sm" onClick={save} disabled={saving}>{saving ? <>Saving<Dots /></> : 'Save'}</Button>
          {error && <span className="text-xs text-destructive" role="alert">{error}</span>}
        </div>
      </DialogContent>
    </Dialog>
  )
}
