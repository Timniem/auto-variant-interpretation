import { useState, type ReactNode } from 'react'
import { FileDown, FileText } from 'lucide-react'
import { Markdown } from './Markdown'
import { Button } from './ui/button'
import { Dismissible } from './Dismissible'
import { DATE_LOCALE, shortSeq } from './utils'
import { CollapseGroup, CollapsibleSection } from './Collapsible'
import { Dots } from './Dots'
import { InfoTip, Term } from './Explain'
import { CnvSummary, fmtPoints } from './Cnv'
import { RepeatSummaryCard } from './Repeat'
import { GenomeLinks } from './GenomeLinks'
import { fmtDate, StaleMark, StoredPanel } from './Curation'
import { explain } from './glossary'
import { annotatedVcfUrl, reportUrl } from './api'
import type { AcmgAssessment, ClinVarCall, LovdCall, CriterionSource, RuleSet, Direction, Evidence, JobEvent, LiteratureOpinion, LiteratureQuery, NormalizedVariant, Score, VariantResult } from './api'

const CLASS_STYLE: Record<string, string> = {
  Pathogenic: 'bg-red-600 text-white',
  'Likely pathogenic': 'bg-orange-500 text-white',
  'Uncertain significance': 'bg-zinc-500 text-white',
  'Likely benign': 'bg-emerald-500 text-white',
  Benign: 'bg-emerald-700 text-white',
}

const DIRECTION_STYLE: Record<Direction, string> = {
  pathogenic: 'bg-red-100 text-red-800 dark:bg-red-950 dark:text-red-200',
  benign: 'bg-emerald-100 text-emerald-800 dark:bg-emerald-950 dark:text-emerald-200',
  neutral: 'bg-zinc-200 text-zinc-700 dark:bg-zinc-800 dark:text-zinc-200',
}

const STANCE_LABEL: Record<NonNullable<LiteratureOpinion['stance']>, [string, Direction]> = {
  pathogenic: ['supports pathogenic', 'pathogenic'],
  benign: ['supports benign', 'benign'],
  uncertain: ['uncertain', 'neutral'],
  not_about_variant: ['not about this variant', 'neutral'],
}

function Chip({ direction, children }: { direction?: Direction | null; children: ReactNode }) {
  if (!direction) return <span className="text-xs text-muted-foreground">–</span>
  return <span className={`inline-block whitespace-nowrap rounded-xs px-1.5 py-0.5 text-xs ${DIRECTION_STYLE[direction]}`}>{children}</span>
}

function Section({ title, children }: { title: string; children: ReactNode }) {
  return <CollapsibleSection title={title}>{children}</CollapsibleSection>
}

// A variant id or input with long alleles shortened (GGT...ATT); a toggle shows every nucleotide.
// Copying the shortened text copies the full one.
// A pasted VCF record: CHROM POS ID REF ALT and the rest (QUAL, FILTER, INFO, samples), which can run to pages
// of annotations (e.g. CSQ). Null when `text` is not one.
function vcfShort(text: string): string | null {
  const fields = text.trim().split(/\s+/)
  return fields.length > 5 && /^\d+$/.test(fields[1]) ? `${fields.slice(0, 5).map((f) => shortSeq(f)).join(' ')} …` : null
}

// Shortened for display: a pasted VCF record to its first five fields, long alleles to GGT...ATT.
export function clip(text: string): string {
  return vcfShort(text) ?? shortSeq(text)
}

// A message, note or step that can run past the card (a VCF line in an error, a long list): VCF lines and
// sequences shortened, then cut at `max` characters, with a toggle for the whole text. Long words always wrap.
export function LongText({ text, max = 220, className = '' }: { text: string; max?: number; className?: string }) {
  const [open, setOpen] = useState(false)
  let short = text.split(/(\s+)/).map((w) => (/\s/.test(w) ? w : clip(w))).join('')
  const vcf = vcfShort(text)
  if (vcf) short = vcf
  if (short.length > max) short = `${short.slice(0, max).trimEnd()} …`
  if (short === text) return <span className={`[overflow-wrap:anywhere] ${className}`}>{text}</span>
  return (
    <span className={`[overflow-wrap:anywhere] ${className}`} title={open ? undefined : text.slice(0, 2000)}>
      {open ? text : short}{' '}
      <button type="button" onClick={(e) => { e.preventDefault(); setOpen(!open) }} aria-expanded={open}
        className="whitespace-nowrap text-xs font-normal text-muted-foreground underline underline-offset-2 hover:text-foreground">
        {open ? 'Show less' : 'Show more'}
      </button>
    </span>
  )
}

function SeqText({ text, className = '' }: { text: string; className?: string }) {
  const [open, setOpen] = useState(false)
  const vcf = vcfShort(text)
  const short = vcf ?? shortSeq(text)
  if (short === text) return <span className={className}>{text}</span>
  return (
    <>
      <span
        className={`break-all ${className}`}
        title={open ? undefined : text}
        onCopy={(e) => {
          if (open) return
          e.clipboardData.setData('text/plain', text)
          e.preventDefault()
        }}
      >
        {open ? text : short}
      </span>{' '}
      <button
        type="button"
        onClick={() => setOpen(!open)}
        aria-expanded={open}
        className="whitespace-nowrap font-sans text-xs font-normal text-muted-foreground underline underline-offset-2 hover:text-foreground"
      >
        {open ? 'Show less' : vcf ? 'Show the whole VCF line' : text.startsWith('p.') ? 'Show all amino acids' : 'Show all nucleotides'}
      </button>
    </>
  )
}

function VariantHeader({ v, gene, hgvsc, hgvsp, ann }: {
  v: NormalizedVariant; gene?: string; hgvsc?: string; hgvsp?: string; ann?: VariantResult['annotations']
}) {
  const short = (x?: string) => x?.split(':').pop()
  return (
    <div className="space-y-1">
      <div className="font-mono text-base font-semibold break-all">
        <SeqText text={v.build_variant_id} />
      </div>
      {(gene || hgvsc) && (
        <div className="text-sm [overflow-wrap:anywhere]">
          <span className="font-medium italic">{gene}</span>{' '}
          {hgvsc && <SeqText text={short(hgvsc)!} />}{' '}
          {hgvsp && <SeqText text={short(hgvsp)!} />}
        </div>
      )}
      {ann?.transcript && hgvsc && <TranscriptLine ann={ann} />}
      <div className="text-xs text-muted-foreground">
        from <SeqText text={v.input} className="font-mono" />
        {v.lifted_from && <> · lifted from <SeqText text={v.lifted_from} /></>}
        {v.kind === 'cnv' || v.kind === 'sv' || v.kind === 'tr'
          ? !v.precise && <> · breakpoints uncertain{cnvRange(v.outer_start, v.inner_start, v.pos)}{cnvRange(v.inner_end, v.outer_end, v.end)}</>
          : !v.left_aligned && <> · not left-aligned (no reference available)</>}
      </div>
      <GenomeLinks v={v} omim={ann?.omim} gene={gene} />
      {v.ref_matches_genome === false && (
        <Dismissible className="text-xs text-destructive">REF does not match the reference genome; check the build.</Dismissible>
      )}
      {v.warnings.map((w) => (
        <Dismissible key={w} className="text-xs text-muted-foreground break-words">
          ⚠ <LongText text={w} />
        </Dismissible>
      ))}
    </div>
  )
}

// Which transcript the c. and p. notation is on: the MANE Select transcript (RefSeq and Ensembl
// have the same sequence) when there is one, otherwise the transcript VEP picked and why.
function TranscriptLine({ ann }: { ann: VariantResult['annotations'] }) {
  const mane = ann.transcript_basis === 'MANE Select' || !!ann.mane_select
  return (
    <div className="text-xs text-muted-foreground [overflow-wrap:anywhere]">
      Reference transcript:{' '}
      <span className="font-mono text-foreground">{ann.mane_select ? `${ann.mane_select} / ${ann.transcript}` : ann.transcript}</span>
      {ann.protein_id && <> (protein <span className="font-mono">{ann.protein_id}</span>)</>}
      {mane && ' · MANE Select'}
      {!mane && ann.transcript_basis && (
        <> · <span className="text-amber-700 dark:text-amber-400">{ann.transcript_basis}, not MANE Select</span></>
      )}
    </div>
  )
}

// The job's VCF back, with each variant's scores and class as INFO fields (backend services/annotated_vcf.py).
function VcfLink({ href }: { href: string }) {
  return (
    <a href={href} download className="inline-flex items-center gap-1 text-xs text-muted-foreground hover:text-foreground"
      title="The VCF with every tool's score, the criteria met and the predicted class added as INFO fields (VI_…), declared in the header">
      <FileDown className="h-3.5 w-3.5" /> Annotated VCF
    </a>
  )
}

// The class badge is always top right; the variant text wraps in the column beside it.
function ResultHeader({ r, report }: { r: VariantResult; report?: string }) {
  return (
    <div className="grid grid-cols-[minmax(0,1fr)_auto] items-start gap-3">
      <div className="min-w-0">
        <VariantHeader v={r.variant} gene={r.annotations.gene} hgvsc={r.annotations.hgvsc} hgvsp={r.annotations.hgvsp} ann={r.annotations} />
      </div>
      {r.acmg && (
        <div className="flex max-w-[14rem] flex-col items-end gap-1 text-right">
          <span className={`whitespace-nowrap rounded-xs px-3 py-1 text-sm font-medium ${CLASS_STYLE[r.acmg.classification] ?? 'border'}`}>
            {r.acmg.classification}
            <InfoTip inherit text={explain(r.acmg.classification)} label={`About ${r.acmg.classification}`} />
          </span>
          {!!r.acmg.manual_count && r.acmg.auto && (
            <span className="text-xs text-sky-700 dark:text-sky-400"
              title="The class counts clinical evidence a curator added (marked manual under ACMG criteria).">
              With clinical evidence · rules alone: {r.acmg.auto.rules_classification ?? r.acmg.auto.classification}
            </span>
          )}
          {r.acmg.classified_by === 'clinvar_expert' && (
            <span className="text-xs text-muted-foreground"
              title="A ClinGen expert panel (3 stars) or practice guideline (4 stars) in ClinVar has classified this variant with the full evidence, so its class is given. The criteria below are the rules' own.">
              Expert panel · rules: {r.acmg.rules_classification}
            </span>
          )}
          {r.acmg.clinvar && <ClinVarLine c={r.acmg.clinvar} />}
          {r.acmg.lovd?.map((c) => <LovdLine key={c.instance} c={c} />)}
          {report && (
            <a href={report} target="_blank" rel="noreferrer" className="inline-flex items-center gap-1 text-xs text-muted-foreground hover:text-foreground"
              title="Interactive report with every criterion's sources; print it to save a PDF">
              <FileText className="h-3.5 w-3.5" /> Report
            </a>
          )}
        </div>
      )}
    </div>
  )
}

// ClinVar's classification of this exact variant, under ours. Not counted as evidence (ClinGen SVI
// retired PP5/BP6); amber when a reviewed ClinVar call (2+ stars, no conflicts) points another way.
function ClinVarLine({ c }: { c: ClinVarCall }) {
  const differs = c.agreement === 'differs'
  return (
    <a
      href={`https://www.ncbi.nlm.nih.gov/clinvar/variation/${c.id}/`}
      target="_blank"
      rel="noreferrer"
      className={`text-xs underline-offset-2 hover:underline ${differs ? 'rounded-xs bg-amber-100 px-1.5 py-0.5 text-amber-900 dark:bg-amber-950 dark:text-amber-200' : 'text-muted-foreground'}`}
      title={c.review_status ?? undefined}
    >
      ClinVar: {c.classification} <span aria-label={`${c.stars} stars`}>{'★'.repeat(c.stars) || 'no stars'}</span>
      {differs && ' · differs, review the submissions'}
    </a>
  )
}

// LOVD's entries for this exact variant: the clinical classifications submitted (or, when none were given, the
// effect the curators concluded), with every entry on hover. Shown like ClinVar's call, not counted.
function LovdLine({ c }: { c: LovdCall }) {
  const classes = c.classifications ?? []
  const effects = c.concluded.filter((e) => e.code !== 'notClassified')
  const count = (n?: number) => (n && n > 1 ? ` ×${n}` : '')
  const text = classes.length
    ? classes.map((x) => `${x.label}${count(x.count)}`).join(', ')
    : (effects.length ? `effect ${effects.map((e) => `${e.label.toLowerCase()}${count(e.count)}`).join(', ')}` : 'not classified')
  const title = [`${c.instance}: ${c.entries} entr${c.entries === 1 ? 'y' : 'ies'}, reported ${c.times_reported} time(s)`,
    ...c.records.map((r) => `${r.dna.join(', ')}: ${r.classification ? `${r.classification.raw}${r.classification.method ? ` (${r.classification.method})` : ''}` : 'no classification'}; `
      + `effect concluded ${r.concluded.map((e) => e.short ?? e.label).join(', ') || '.'}, reported ${r.reported.map((e) => e.short ?? e.label).join(', ') || '.'}`
      + `${r.owned_by.length ? ` · ${r.owned_by.join(', ')}` : ''}`),
  ].join('\n')
  return (
    <a href={c.source?.url ?? undefined} target="_blank" rel="noreferrer" title={title}
      className={`text-xs underline-offset-2 hover:underline ${c.consensus === 'conflicting' ? 'rounded-xs bg-amber-100 px-1.5 py-0.5 text-amber-900 dark:bg-amber-950 dark:text-amber-200' : 'text-muted-foreground'}`}>
      LOVD: {text} <span className="whitespace-nowrap">({c.entries} entr{c.entries === 1 ? 'y' : 'ies'})</span>
      {c.consensus === 'conflicting' && ' · conflicting'}
    </a>
  )
}

const when = (iso?: string | null) => {
  if (!iso) return ''
  const d = new Date(iso)
  return Number.isNaN(d.getTime()) ? iso : d.toLocaleString(DATE_LOCALE, { dateStyle: 'medium', timeStyle: 'short' })
}

// The records a criterion rests on; hover shows the data release and when it was accessed.
function SourceLinks({ sources }: { sources: CriterionSource[] }) {
  return (
    <span className="flex flex-col gap-y-0.5 text-xs">
      {sources.map((s, i) => {
        const meta = [s.version, s.accessed && `accessed ${when(s.accessed)}`].filter(Boolean).join(' · ')
        const tip = [s.title, meta].filter(Boolean).join('\n')
        const day = s.accessed ? new Date(s.accessed).toLocaleDateString(DATE_LOCALE, { dateStyle: 'medium' }) : ''
        return (
          <span key={i} title={tip || undefined}>
            {s.url ? (
              <a href={s.url} target="_blank" rel="noreferrer"
                className="text-sky-700 underline-offset-2 hover:underline dark:text-sky-400">{s.name} ↗</a>
            ) : <span>{s.name}</span>}
            {(s.version || day) && (
              <span className="text-muted-foreground"> · {[s.version, day && `accessed ${day}`].filter(Boolean).join(', ')}</span>
            )}
          </span>
        )
      })}
    </span>
  )
}

function ScoreTable({ scores }: { scores: Score[] }) {
  if (!scores.length) return <p className="text-sm text-muted-foreground">No tool returned a score.</p>
  return (
    <div className="overflow-x-auto">
      <table className="w-full text-sm">
        <thead className="text-left text-xs text-muted-foreground">
          <tr>
            <th className="py-1 pr-3 font-medium">Tool</th>
            <th className="py-1 pr-3 font-medium"><Term>Measure and threshold</Term></th>
            <th className="py-1 pr-3 font-medium">Value</th>
            <th className="py-1 pr-3 font-medium"><Term>Points to</Term></th>
            <th className="py-1 font-medium"><Term>Criterion</Term></th>
          </tr>
        </thead>
        <tbody>
          {scores.map((s, i) => (
            <tr key={`${s.tool}-${s.name}-${i}`} className="border-t align-top">
              <td className="py-1.5 pr-3 font-medium"><Term>{s.tool}</Term></td>
              <td className="py-1.5 pr-3">
                <div className="text-muted-foreground"><Term>{s.name}</Term></div>
                {s.threshold && <div className="text-xs text-muted-foreground/80">{s.threshold}</div>}
              </td>
              <td className="py-1.5 pr-3 font-mono text-xs break-words" title={s.display !== shortSeq(s.display) ? s.display : undefined}>{shortSeq(s.display)}</td>
              <td className="py-1.5 pr-3"><Chip direction={s.direction}>{s.direction}</Chip></td>
              <td className="py-1.5 font-mono text-xs">{s.acmg ? <Term>{s.acmg}</Term> : '–'}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  )
}

function EvidenceList({ evidence }: { evidence: Evidence[] }) {
  if (!evidence.length) return <p className="text-sm text-muted-foreground">No evidence gathered.</p>
  return (
    <ul className="space-y-1.5 text-sm">
      {evidence.map((e, i) => (
        <li key={i} className="flex gap-2">
          <span className="w-28 shrink-0 font-mono text-xs text-muted-foreground pt-0.5">{e.source}</span>
          <span className="min-w-0">
            {shortSeq(e.summary.length > 400 ? `${e.summary.slice(0, 400)}…` : e.summary)}{' '}
            {e.links.slice(0, 2).map((l) => (
              <a key={l} href={l} target="_blank" rel="noreferrer" className="text-xs underline text-muted-foreground mr-1">
                link
              </a>
            ))}
          </span>
        </li>
      ))}
    </ul>
  )
}

function Pending({ results, pending }: { results: VariantResult[]; pending: NormalizedVariant[] }) {
  const done = new Set(results.map((r) => r.variant.variant_id))
  return (
    <>
      {pending.filter((v) => !done.has(v.variant_id)).map((v) => (
        <section key={v.build_variant_id} className="rounded-lg border border-dashed p-4">
          <VariantHeader v={v} />
          <p className="mt-2 text-xs text-muted-foreground">Waiting for interpretation<Dots /></p>
        </section>
      ))}
    </>
  )
}

// Headline: which way the evidence points. The applied ACMG criteria on the
// ClinGen points scale (Tavtigian et al. 2020), and which tools point where.
const DEFAULT_STRENGTH: Record<string, string> = {
  PVS: 'very_strong', PS: 'strong', PM: 'moderate', PP: 'supporting', BA: 'stand_alone', BS: 'strong', BP: 'supporting',
}
const POINTS: Record<string, number> = { supporting: 1, moderate: 2, strong: 4, very_strong: 8, stand_alone: 8 }
const STRENGTH_LABEL: Record<string, string> = {
  supporting: 'supporting', moderate: 'moderate', strong: 'strong', very_strong: 'very strong', stand_alone: 'stand-alone',
}
// Point ranges per class (Tavtigian 2020), drawn left (benign) to right (pathogenic).
// The scale is centred on the middle of the VUS band (+2.5), so uncertain sits mid-bar;
// 0 (no evidence either way) is marked at the band's left edge.
const SCALE_MIN = -10
const SCALE_MAX = 15
const ZONES: [string, number, number, string][] = [
  ['B', SCALE_MIN, -6.5, 'bg-emerald-700/70'],
  ['LB', -6.5, -0.5, 'bg-emerald-500/60'],
  ['VUS', -0.5, 5.5, 'bg-zinc-400/50'],
  ['LP', 5.5, 9.5, 'bg-orange-500/70'],
  ['P', 9.5, SCALE_MAX, 'bg-red-600/70'],
]
// The five classes as equal steps, for the rule sets that classify with the combining rules.
const CLASS_STEPS: [string, string, string][] = [
  ['B', 'Benign', 'bg-emerald-700/70'],
  ['LB', 'Likely benign', 'bg-emerald-500/60'],
  ['VUS', 'Uncertain significance', 'bg-zinc-400/50'],
  ['LP', 'Likely pathogenic', 'bg-orange-500/70'],
  ['P', 'Pathogenic', 'bg-red-600/70'],
]
const pct = (x: number) => ((Math.min(SCALE_MAX, Math.max(SCALE_MIN, x)) - SCALE_MIN) / (SCALE_MAX - SCALE_MIN)) * 100

function criterionPoints(code: string, strength?: string | null) {
  const prefix = code.replace(/\d+$/, '')
  const s = strength || DEFAULT_STRENGTH[prefix] || 'supporting'
  const benign = prefix.startsWith('B')
  return { code, strength: s, benign, points: (benign ? -1 : 1) * (POINTS[s] ?? 1) }
}

function pointsClass(points: number, standAlone: boolean): string {
  if (standAlone || points <= -7) return 'Benign'
  if (points <= -1) return 'Likely benign'
  if (points <= 5) return 'Uncertain significance'
  if (points <= 9) return 'Likely pathogenic'
  return 'Pathogenic'
}

// " start 117,479,925-117,480,125" for a CNV breakpoint known only within a range; empty when exact.
function cnvRange(lo?: number | null, hi?: number | null, at?: number) {
  if (lo == null && hi == null) return ''
  const f = (x?: number | null) => (x == null ? '?' : x.toLocaleString('en-US'))
  return lo === hi ? '' : `; ${at === undefined ? '' : f(at) + ' within '}${f(lo)}-${f(hi)}`
}

function EvidenceSummary({ r }: { r: VariantResult }) {
  if (r.acmg?.framework === 'cnv' || r.acmg?.framework === 'sv') return <CnvSummary r={r} />
  if (r.acmg?.framework === 'tr') return <RepeatSummaryCard r={r} />
  const criteria = (r.acmg?.criteria ?? []).map((c) => ({ ...criterionPoints(c.code, c.strength), manual: !!c.manual }))
  const total = criteria.reduce((sum, c) => sum + c.points, 0)
  const standAlone = criteria.some((c) => c.strength === 'stand_alone' && c.benign)
  const toward = (benign: boolean) => criteria.filter((c) => c.benign === benign).sort((a, b) => Math.abs(b.points) - Math.abs(a.points))
  // Under the combining-rule sets the class does not come from the points, so the bar shows the class
  // itself (five equal steps) and the points only as a side note; under ClinGen it is the points scale.
  const table5 = !!r.acmg?.framework && r.acmg.framework !== 'clingen'
  const step = r.acmg ? CLASS_STEPS.findIndex(([, cls]) => cls === r.acmg!.classification) : -1

  // One vote per tool: the first scored direction it gives.
  const tools: Record<Direction, string[]> = { pathogenic: [], benign: [], neutral: [] }
  const seen = new Set<string>()
  for (const s of r.scores) {
    if (!s.direction || seen.has(s.tool)) continue
    seen.add(s.tool)
    tools[s.direction].push(s.tool)
  }
  const counted = tools.pathogenic.length + tools.benign.length + tools.neutral.length

  const chips = (list: ReturnType<typeof toward>) => list.length
    ? list.map((c) => (
      <span key={c.code} className={`inline-flex items-baseline gap-1 rounded-xs px-1.5 py-0.5 text-xs ${DIRECTION_STYLE[c.benign ? 'benign' : 'pathogenic']}`}>
        <Term>{c.code}</Term>
        <span className="opacity-80">{STRENGTH_LABEL[c.strength] ?? c.strength}</span>
        <span className="font-mono tabular-nums">{c.points > 0 ? `+${c.points}` : c.points}</span>
        {c.manual && <span title="Clinical evidence added by a curator">✎</span>}
      </span>
    ))
    : <span className="text-xs text-muted-foreground">none</span>

  return (
    <div className="space-y-3 rounded-lg border px-4 py-3" aria-label="Evidence summary">
      <div className="flex flex-wrap items-baseline justify-between gap-x-4 gap-y-1">
        <span className="text-xs font-medium text-muted-foreground">
          Evidence summary
          <InfoTip
            label="About the evidence summary"
            text={'Each applied ACMG criterion counts as points by strength (supporting 1, moderate 2, strong 4, very strong 8; ' +
              'benign criteria count negative), following the ClinGen Bayesian points scale (Tavtigian et al. 2020): ' +
              '10 or more pathogenic, 6 to 9 likely pathogenic, 0 to 5 uncertain, -1 to -6 likely benign, -7 or less benign. ' +
              (r.acmg?.framework === 'clingen'
                ? 'The class badge follows these points. '
                : 'With this rule set the class comes from the ACMG/AMP 2015 combining rules (Table 5) instead, so the bar ' +
                  'shows that class and the points are given for comparison; the two can differ (e.g. PVS1 + PM2 moderate ' +
                  'is likely pathogenic by the rules but 10 points). ') +
              'Below, the evidence by category: each ' +
              'category gives at most one criterion however many tools feed it (ACMG 2015: computational evidence is used only once).'}
          />
        </span>
        {r.acmg && !table5 && (
          <span className="text-sm">
            <span className="text-2xl font-semibold tabular-nums">{total > 0 ? `+${total}` : total}</span>
            <span className="ml-1.5 text-muted-foreground">points, {(r.acmg.rules_classification || r.acmg.classification || pointsClass(total, standAlone)).toLowerCase()} range</span>
          </span>
        )}
        {r.acmg && table5 && (
          <span className="text-sm text-muted-foreground">
            <span className="font-medium text-foreground">{r.acmg.rules_classification ?? r.acmg.classification}</span> by the ACMG 2015 combining rules
            <span className="ml-1.5 text-xs">({total > 0 ? `+${total}` : total} on the ClinGen points scale)</span>
          </span>
        )}
      </div>

      {r.acmg ? (
        <>
          {table5 ? (
          <div className="space-y-1" aria-hidden>
            <div className="flex h-2.5 w-full gap-0.5 overflow-hidden rounded-xs">
              {CLASS_STEPS.map(([label, , color]) => (
                <div key={label} className={`h-full flex-1 ${color}`} />
              ))}
            </div>
            <div className="relative h-3">
              {step >= 0 && (
                <div className="absolute -top-[18px] h-4 w-1 -translate-x-1/2 rounded-[1px] bg-foreground ring-2 ring-card"
                  style={{ left: `${(step + 0.5) * 20}%` }} />
              )}
              {CLASS_STEPS.map(([label], i) => (
                <span key={label} className={`absolute -translate-x-1/2 text-[10px] ${i === step ? 'font-medium text-foreground' : 'text-muted-foreground'}`}
                  style={{ left: `${(i + 0.5) * 20}%` }}>{label}</span>
              ))}
            </div>
          </div>
          ) : (
          <div className="space-y-1" aria-hidden>
            <div className="relative h-2.5 w-full overflow-hidden rounded-xs bg-muted">
              {ZONES.map(([label, lo, hi, color]) => (
                <div key={label} className={`absolute inset-y-0 ${color}`} style={{ left: `${pct(lo)}%`, width: `${pct(hi) - pct(lo)}%` }} />
              ))}
              <div className="absolute inset-y-0 w-px bg-foreground/40" style={{ left: `${pct(0)}%` }} />
            </div>
            <div className="relative h-3">
              <div className="absolute -top-[18px] h-4 w-1 -translate-x-1/2 rounded-[1px] bg-foreground ring-2 ring-card" style={{ left: `${pct(total)}%` }} />
              {ZONES.map(([label, lo, hi]) => (
                <span key={label} className="absolute -translate-x-1/2 text-[10px] text-muted-foreground" style={{ left: `${(pct(lo) + pct(hi)) / 2}%` }}>{label}</span>
              ))}
              <span className="absolute -translate-x-1/2 text-[10px] text-muted-foreground" style={{ left: `${pct(0)}%` }}>0</span>
            </div>
          </div>
          )}
          <div className="grid gap-x-3 gap-y-1.5 text-sm sm:grid-cols-[9rem_1fr]">
            <span className="text-muted-foreground">Towards pathogenic</span>
            <div className="flex flex-wrap gap-1">{chips(toward(false))}</div>
            <span className="text-muted-foreground">Towards benign</span>
            <div className="flex flex-wrap gap-1">{chips(toward(true))}</div>
          </div>
        </>
      ) : (
        <p className="text-sm text-muted-foreground">No ACMG criteria were applied: no model ran for this variant.</p>
      )}

      {r.acmg?.categories ? (
        <div className="space-y-1.5 border-t pt-3 text-sm">
          {r.acmg.categories.map((g) => {
            const applied = criteria.filter((c) => g.criteria.includes(c.code))
            const present = g.sources.filter((src) => src === 'PubMed' ? r.literature.length > 0 : r.scores.some((s) => s.tool === src))
            return (
              <div key={g.name} className="grid gap-x-3 gap-y-0.5 sm:grid-cols-[13rem_1fr]">
                <span className="text-muted-foreground">{g.name}</span>
                <div className="flex flex-wrap items-baseline gap-x-2 gap-y-1">
                  {applied.length ? chips(applied) : <span className="text-xs text-muted-foreground">no criterion met</span>}
                  <span className="text-xs text-muted-foreground">
                    {present.length ? `from ${present.join(', ')}` : 'no data'}
                  </span>
                </div>
              </div>
            )
          })}
        </div>
      ) : counted > 0 && (
        <div className="grid gap-x-3 gap-y-1.5 border-t pt-3 text-sm sm:grid-cols-[9rem_1fr]">
          <span className="text-muted-foreground">Tools ({counted})</span>
          <div className="space-y-1.5">
            {(['pathogenic', 'benign', 'neutral'] as Direction[]).map((d) => tools[d].length > 0 && (
              <div key={d} className="flex flex-wrap items-baseline gap-x-2 gap-y-0.5">
                <Chip direction={d}>{tools[d].length} {d}</Chip>
                <span className="text-xs text-muted-foreground">{tools[d].join(', ')}</span>
              </div>
            ))}
          </div>
        </div>
      )}
    </div>
  )
}

// PMIDs in the summary become links.
function withPmidLinks(text: string): ReactNode[] {
  return text.split(/(PMID:?\s*\d+)/g).map((part, i) => {
    const pmid = part.match(/^PMID:?\s*(\d+)$/)?.[1]
    return pmid
      ? <a key={i} href={`https://pubmed.ncbi.nlm.nih.gov/${pmid}/`} target="_blank" rel="noreferrer" className="underline">{part}</a>
      : part
  })
}

// What the rules counted from a paper (functional result, patients, de novo, segregation).
function facts(p: LiteratureOpinion): string {
  return [
    p.functional && p.functional !== 'none' ? `functional study, ${p.functional}` : '',
    p.probands ? `${p.probands} affected patient${p.probands === 1 ? '' : 's'}` : '',
    p.de_novo && p.de_novo !== 'none' ? `de novo (${p.de_novo})` : '',
    p.meioses ? `${p.meioses} segregating meioses` : '',
  ].filter(Boolean).join(' · ')
}

// The literature searches behind the paper list (PubMed, LitVar2), each linking to the same papers on PubMed.
function LiteratureQueries({ queries }: { queries: LiteratureQuery[] }) {
  if (!queries.length) return null
  return (
    <div className="space-y-1 text-xs text-muted-foreground">
      {queries.map((q) => (
        <div key={q.query}>
          {q.source === 'LitVar2' ? 'LitVar2 variant' : `${q.source ?? 'PubMed'} query`}:{' '}
          {q.link
            ? <a href={q.link} target="_blank" rel="noreferrer" className="font-mono text-foreground underline">{q.query}</a>
            : <span className="font-mono text-foreground">{q.query}</span>}
          {' '}({q.count} paper{q.count === 1 ? '' : 's'}){q.note ? `, ${q.note}` : ''}
          {q.translation && q.translation !== q.query && <div className="font-mono" title="How PubMed expanded the query">searched as: {q.translation}</div>}
        </div>
      ))}
    </div>
  )
}

function LiteratureList({ papers, summary, queries = [] }: { papers: LiteratureOpinion[]; summary?: string | null; queries?: LiteratureQuery[] }) {
  if (!papers.length) return (
    <div className="space-y-2">
      <p className="text-sm text-muted-foreground">LitVar2 links no papers to this variant.</p>
      <LiteratureQueries queries={queries} />
    </div>
  )
  const order = { pathogenic: 0, benign: 1, uncertain: 2, not_about_variant: 3 }
  const rank = (p: LiteratureOpinion) => (p.stance ? order[p.stance] : 4)
  return (
    <div className="space-y-3">
      <LiteratureQueries queries={queries} />
      {summary
        ? <p className="text-sm">{withPmidLinks(summary)}</p>
        : <p className="text-xs text-muted-foreground">No model is configured, so the papers are listed without a summary.</p>}
      <ul className="space-y-2 text-sm">
        {[...papers].sort((a, b) => rank(a) - rank(b)).map((p) => {
          const [label, direction] = p.stance ? STANCE_LABEL[p.stance] : [null, null]
          return (
            <li key={p.pmid} className="space-y-0.5">
              <div className="flex flex-wrap items-baseline gap-2">
                {label && <Chip direction={direction}>{label}</Chip>}
                <a href={p.link} target="_blank" rel="noreferrer" className="underline">PMID {p.pmid}</a>
                {p.year && <span className="text-xs text-muted-foreground">{p.year}{p.journal ? `, ${p.journal}` : ''}</span>}
              </div>
              {p.title && <div className="text-xs text-muted-foreground">{p.title}</div>}
              {p.finding && <div>{p.finding}</div>}
              {facts(p) && <div className="text-xs text-muted-foreground">Counted: {facts(p)}</div>}
              {!p.retrieved && <div className="text-xs text-destructive">This PMID was not in the search results; check it.</div>}
            </li>
          )
        })}
      </ul>
    </div>
  )
}

// The criteria the rules applied (services/acmg_rules.py), and what they could not evaluate.
function AcmgCriteria({ r }: { r: VariantResult }) {
  if (!r.acmg) return <p className="text-sm text-muted-foreground">No criteria were evaluated for this variant.</p>
  return (
    <div className="space-y-2">
      <p className="text-xs text-muted-foreground">
        Applied by fixed rules from the tool results and the facts read from the papers; the class ({r.acmg.rules_classification ?? r.acmg.classification})
        follows from them with {r.acmg.framework === 'cnv'
          ? `the ACMG/ClinGen CNV points (Riggs 2020; ${fmtPoints(r.acmg.points ?? 0)} points)`
          : r.acmg.framework === 'tr'
          ? 'the repeat count against the disease ranges (gnomAD STR, else STRchive) or, elsewhere, how common the length is (TRExplorer); ACMG criteria are not used for repeats'
          : r.acmg.framework === 'sv'
          ? `the ACMG/ClinGen CNV points carried over to the breakpoints (no published standard exists; ${fmtPoints(r.acmg.points ?? 0)} points)`
          : r.acmg.framework === 'clingen'
          ? `the ClinGen points scale (${r.acmg.points ?? 0} points; the ACMG 2015 combining rules give ${r.acmg.table5 ?? 'the same'})`
          : `the ACMG/AMP 2015 combining rules${r.acmg.framework === 'clingen_table5' ? ' over the ClinGen SVI criteria' : ''}`}.
        Each criterion names its source and guideline.
      </p>
      <ul className="space-y-1 text-sm">
        {r.acmg.criteria.map((c) => (
          <li key={c.code + c.rationale + (c.manual ? 'm' : '')} className="flex gap-2">
            <span className="w-36 shrink-0 font-mono text-xs pt-0.5">
              <Term>{c.code}</Term>{c.points != null ? ` (${fmtPoints(c.points)})` : c.strength ? ` (${c.strength.replace('_', ' ')})` : ''}
              {c.manual && (
                <span className="ml-1 rounded-xs border border-sky-600/40 bg-sky-100 px-1 font-sans text-[10px] text-sky-900 dark:bg-sky-950 dark:text-sky-200"
                  title="Clinical evidence added by a curator">manual</span>
              )}
            </span>
            <span className="space-y-0.5">
              <span className="block">{c.rationale}</span>
              {c.manual && c.added_at && <span className="block text-xs text-muted-foreground">Added {fmtDate(c.added_at)}</span>}
              {(c.source || c.ref) && (
                <span className="block text-xs text-muted-foreground">
                  {c.source && <>From {c.source}</>}{c.source && c.ref && ' · '}{c.ref}
                </span>
              )}
              {c.departure && (
                <span className="block text-xs text-amber-700 dark:text-amber-400">Departs from the guideline: {c.departure}</span>
              )}
              {!!c.sources?.length && <SourceLinks sources={c.sources} />}
            </span>
          </li>
        ))}
        {!r.acmg.criteria.length && <li className="text-muted-foreground">No criteria met.</li>}
        {(r.acmg.replaced ?? []).map((c) => (
          <li key={`replaced-${c.code}`} className="flex gap-2 opacity-60">
            <span className="w-36 shrink-0 font-mono text-xs pt-0.5 line-through">
              {c.code}{c.points != null ? ` (${fmtPoints(c.points)})` : c.strength ? ` (${c.strength.replace('_', ' ')})` : ''}
            </span>
            <span className="space-y-0.5">
              <span className="block">{c.rationale}</span>
              <span className="block text-xs text-muted-foreground">Applied by the rules, not counted: the curator's {c.code} replaces it.</span>
            </span>
          </li>
        ))}
      </ul>
      {(r.acmg.notes ?? []).map((n) => <p key={n} className="text-xs text-muted-foreground"><LongText text={n} /></p>)}
      <Markdown text={r.acmg.rationale} className="text-xs text-muted-foreground" />
    </div>
  )
}

// Score tab: the verdict and everything behind it. The class, every tool's raw
// score against its threshold, what the papers say, what the model concluded,
// the report, and (collapsed) every step the job took. A VCF first shows a ranked
// list; clicking a variant opens its full result.
export function ScoreView({ results, pending, events, ruleSet, selected, onSelect, onRerun, onRefresh, onCurated, jobId }: {
  results: VariantResult[]; pending: NormalizedVariant[]; events: JobEvent[]; ruleSet: RuleSet
  selected: string | null; onSelect: (variantId: string | null) => void; onRerun?: Rerun; jobId?: string | null
  onRefresh?: (variantId: string) => void; onCurated?: (r: VariantResult) => void
}) {
  // Show the assessment for the rule set picked in the sidebar (older saved jobs only have the default one).
  const shown = results.map((r) => ({ ...r, acmg: r.acmg_by_framework?.[ruleSet] ?? r.acmg }))
  const bulk = events.some((e) => e.type === 'vcf_parsed') || pending.length > 1
  const open = bulk ? shown.find((r) => r.variant.variant_id === selected) : undefined
  const notices = events.filter((e) => e.type === 'notice')
  return (
    <div className="space-y-4">
      {bulk && !open && notices.map((e, i) => (
        <Dismissible key={i} role="alert" className="rounded-lg bg-amber-100 px-3 py-2 pr-8 text-sm text-amber-900 dark:bg-amber-950 dark:text-amber-200">
          <LongText text={e.message as string} />
        </Dismissible>
      ))}
      {bulk && open && (
        <button type="button" onClick={() => onSelect(null)} className="text-sm text-muted-foreground hover:text-foreground">
          ← All variants ({pending.length || results.length})
        </button>
      )}
      {bulk && !open && <VariantList results={shown} pending={pending} events={events} onOpen={onSelect} ruleSet={ruleSet}
        vcf={jobId && results.length > 0 && events.some((e) => e.type === 'vcf_parsed') ? annotatedVcfUrl(jobId, ruleSet) : undefined} />}
      {(bulk ? (open ? [open] : []) : shown).length > 0 && (
        <CollapseGroup label="score sections">{(bulk ? (open ? [open] : []) : shown).map((r) => (
          <VariantSection key={r.variant.build_variant_id} r={r} onRerun={onRerun} onRefresh={onRefresh} onCurated={onCurated}
            report={jobId ? reportUrl(jobId, r.variant.variant_id, ruleSet) : undefined} />
        ))}</CollapseGroup>
      )}
      {!bulk && <Pending results={results} pending={pending} />}
      {events.length > 0 && !open && (
        <details className="rounded-lg border p-4" open={!results.length && !bulk}>
          <summary className="cursor-pointer text-sm font-medium">Steps ({events.length})</summary>
          <div className="mt-3"><StepList events={events} /></div>
        </details>
      )}
    </div>
  )
}

const TOOL_LABEL: Record<string, string> = {
  ensembl_vep: 'Ensembl VEP', gnomad: 'gnomAD', clinvar: 'ClinVar', alphagenome_avi: 'AlphaGenome', gene_context: 'Gene context',
  pvs1_helper: 'PVS1 helper', mavedb_functional: 'MaveDB', pubmed_literature: 'Literature (LitVar2)', lovd: 'LOVD',
}
const toolLabel = (name: string) => TOOL_LABEL[name] ?? name.replace(/_/g, ' ')

export type Rerun = (variantId: string, skills?: string[]) => Promise<void>

// Scoring tools that failed (often a public service briefly down), each with a rerun; the
// variant is rescored with what comes back.
function FailedTools({ r, onRerun }: { r: VariantResult; onRerun?: Rerun }) {
  const [busy, setBusy] = useState<string | null>(null)
  const [error, setError] = useState('')
  const failed = r.failed_tools ?? []
  if (!failed.length) return null
  const run = async (key: string, skills?: string[]) => {
    if (!onRerun) return
    setBusy(key)
    setError('')
    try {
      await onRerun(r.variant.variant_id, skills)
    } catch (e) {
      setError((e as Error).message)
    } finally {
      setBusy(null)
    }
  }
  return (
    <Dismissible role="alert" className="space-y-1.5 rounded-lg bg-amber-100 px-3 py-2 pr-8 text-sm text-amber-900 dark:bg-amber-950 dark:text-amber-200">
      <div className="flex flex-wrap items-center justify-between gap-2">
        <span className="font-medium">
          {failed.length === 1 ? 'One tool' : `${failed.length} tools`} failed, so the class may miss evidence.
        </span>
        {onRerun && failed.length > 1 && (
          <Button size="sm" variant="outline" className="h-7 bg-transparent px-2" disabled={!!busy} onClick={() => run('all')}>
            {busy === 'all' ? <>Rerunning<Dots /></> : 'Rerun all'}
          </Button>
        )}
      </div>
      <ul className="space-y-1">
        {failed.map((f) => (
          <li key={f.skill} className="flex items-start justify-between gap-2">
            <span className="min-w-0 break-words text-xs">
              <span className="font-medium">{toolLabel(f.skill)}</span>{f.error && <>: <LongText text={f.error} max={160} /></>}
            </span>
            {onRerun && (
              <Button size="sm" variant="ghost" className="h-6 shrink-0 px-2 text-xs" disabled={!!busy} onClick={() => run(f.skill, [f.skill])}>
                {busy === f.skill ? <>Rerunning<Dots /></> : 'Rerun'}
              </Button>
            )}
          </li>
        ))}
      </ul>
      {error && <p className="text-xs text-destructive"><LongText text={error} /></p>}
    </Dismissible>
  )
}

function VariantSection({ r, onRerun, onRefresh, onCurated, report }: {
  r: VariantResult; onRerun?: Rerun; onRefresh?: (variantId: string) => void; onCurated?: (r: VariantResult) => void; report?: string
}) {
  return (
    <section className="min-w-0 break-words rounded-lg border bg-card p-4 space-y-5">
      <ResultHeader r={r} report={report} />
      <StoredPanel r={r} onRerun={onRefresh} onCurated={onCurated} />
      <FailedTools r={r} onRerun={onRerun} />
      <EvidenceSummary r={r} />
      <Section title="Scores">
        <ScoreTable scores={r.scores} />
      </Section>
      <Section title="ACMG criteria">
        <AcmgCriteria r={r} />
      </Section>
      <Section title="Literature">
        <LiteratureList papers={r.literature} summary={r.literature_summary} queries={r.literature_queries} />
      </Section>
      {r.report && (
        <Section title="Report">
          <Markdown text={r.report} />
        </Section>
      )}
      <details>
        <summary className="cursor-pointer text-sm font-medium">All evidence ({r.evidence.length})</summary>
        <div className="mt-2"><EvidenceList evidence={r.evidence} /></div>
      </details>
      {r.errors.map((e) => (
        <Dismissible key={e} className="text-xs text-destructive"><LongText text={e} /></Dismissible>
      ))}
    </section>
  )
}

const CLASS_RANK = ['Pathogenic', 'Likely pathogenic', 'Uncertain significance', 'Likely benign', 'Benign']
const CLASS_SHORT: Record<string, string> = {
  Pathogenic: 'P', 'Likely pathogenic': 'LP', 'Uncertain significance': 'VUS', 'Likely benign': 'LB', Benign: 'B',
}

function resultPoints(r: VariantResult): number {
  if (typeof r.acmg?.points === 'number') return r.acmg.points
  if (r.acmg?.framework === 'tr') return 0
  return (r.acmg?.criteria ?? []).reduce((sum, c) => sum + criterionPoints(c.code, c.strength).points, 0)
}

// A VCF's variants, most pathogenic first: by class, then by ClinGen points. Failed and
// still-running variants follow.
// What decided the class, for the list: the ClinGen total points (BA1 counted as −8), or under the combining-rule
// sets the criteria met, since there the class does not follow from points.
function ClassBasis({ r, ruleSet }: { r: VariantResult; ruleSet: RuleSet }) {
  if (!r.acmg) return <span className="text-muted-foreground">–</span>
  const criteria = r.acmg.criteria ?? []
  if (r.acmg.framework === 'tr') {
    const s = r.acmg.repeat
    return <span className="font-sans text-xs">{s ? `${s.count} × ${s.motif}` : `${r.variant.repeat_count ?? '?'} × ${r.variant.motif ?? '?'}`}</span>
  }
  if (ruleSet === 'clingen') {
    const pts = resultPoints(r)
    const ba1 = criteria.some((c) => c.code === 'BA1') ? ' BA1 (stand-alone benign) counts as −8 and gives Benign on its own.' : ''
    return <span title={`${pts} points: ≥10 P, 6 to 9 LP, 0 to 5 VUS, −1 to −6 LB, ≤ −7 B.${ba1}`}>{pts > 0 ? `+${pts}` : pts}</span>
  }
  const short = (c: { code: string; strength?: string | null }) => {
    const p = criterionPoints(c.code, c.strength)
    const def = criterionPoints(c.code).strength
    return p.strength === def ? c.code : `${c.code}_${STRENGTH_SHORT[p.strength] ?? p.strength}`
  }
  return criteria.length
    ? <span className="whitespace-normal font-sans text-xs">{criteria.map(short).join(' ')}</span>
    : <span className="font-sans text-xs text-muted-foreground">none</span>
}
const STRENGTH_SHORT: Record<string, string> = { supporting: 'P', moderate: 'M', strong: 'S', very_strong: 'VS', stand_alone: 'A' }

function VariantList({ results, pending, events, onOpen, ruleSet, vcf }: {
  results: VariantResult[]; pending: NormalizedVariant[]; events: JobEvent[]; onOpen: (variantId: string) => void; ruleSet: RuleSet
  vcf?: string
}) {
  const rank = (r: VariantResult) => {
    const i = CLASS_RANK.indexOf(r.acmg?.classification ?? '')
    return i < 0 ? CLASS_RANK.length : i
  }
  const ranked = [...results].sort((a, b) => rank(a) - rank(b) || resultPoints(b) - resultPoints(a))
  const done = new Set(results.map((r) => r.variant.variant_id))
  const failed = new Map(events.filter((e) => e.type === 'variant_error').map((e) => [e.variant_id as string, e.error as string]))
  const waiting = pending.filter((v) => !done.has(v.variant_id))
  const started = new Set(events.filter((e) => e.type === 'variant_started').map((e) => e.variant_id as string))
  const finished = events.some((e) => e.type === 'job_finished')
  const counts = CLASS_RANK.map((c) => [c, results.filter((r) => r.acmg?.classification === c).length] as const).filter(([, n]) => n)
  return (
    <section className="rounded-lg border bg-card" aria-label="Variants">
      <div className="flex flex-wrap items-baseline justify-between gap-2 border-b px-4 py-3">
        <h3 className="text-sm font-medium">
          {results.length} of {pending.length || results.length} variants interpreted
        </h3>
        <span className="flex flex-wrap gap-1.5 text-xs">
          {counts.map(([c, n]) => (
            <span key={c} className={`rounded-xs px-2 py-0.5 ${CLASS_STYLE[c] ?? 'border'}`}>{CLASS_SHORT[c]} {n}</span>
          ))}
          {vcf && <VcfLink href={vcf} />}
        </span>
      </div>
      <div className="overflow-x-auto">
        <table className="w-full text-sm">
          <thead className="text-left text-xs text-muted-foreground">
            <tr>
              <th className="px-4 py-2 font-normal">#</th>
              <th className="px-2 py-2 font-normal">Variant</th>
              <th className="px-2 py-2 font-normal">Class</th>
              <th className="px-2 py-2 text-right font-normal">{ruleSet === 'clingen' ? 'Points' : 'Criteria'}</th>
              <th className="px-4 py-2 font-normal">ClinVar</th>
            </tr>
          </thead>
          <tbody>
            {ranked.map((r, i) => {
              const change = (r.annotations.hgvsp || r.annotations.hgvsc)?.split(':').pop()
              return (
                <tr key={r.variant.variant_id} onClick={() => onOpen(r.variant.variant_id)}
                  className="cursor-pointer border-t hover:bg-accent/50">
                  <td className="px-4 py-2 tabular-nums text-muted-foreground">{i + 1}</td>
                  <td className="max-w-[22rem] px-2 py-2">
                    <button type="button" className="block max-w-full truncate text-left font-medium hover:underline"
                      onClick={(e) => { e.stopPropagation(); onOpen(r.variant.variant_id) }}
                      title={[r.annotations.gene, change].filter(Boolean).join(' ')}>
                      {r.annotations.gene ? `${r.annotations.gene} ${shortSeq(change ?? '')}` : shortSeq(r.variant.build_variant_id)}
                    </button>
                    <span className="block truncate font-mono text-xs text-muted-foreground" title={r.variant.build_variant_id}>
                      {shortSeq(r.variant.build_variant_id)}
                    </span>
                  </td>
                  <td className="px-2 py-2">
                    <span className="inline-flex items-center gap-1">
                    {r.acmg
                      ? <span className={`whitespace-nowrap rounded-xs px-2 py-0.5 text-xs font-medium ${CLASS_STYLE[r.acmg.classification] ?? 'border'}`}>{r.acmg.classification}</span>
                      : <span className="text-xs text-muted-foreground">–</span>}
                    {r.database && <StaleMark info={r.database} />}
                    </span>
                    {!!r.failed_tools?.length && (
                      <span className="ml-1.5 whitespace-nowrap text-xs text-amber-700 dark:text-amber-400"
                        title={`Failed: ${r.failed_tools.map((f) => toolLabel(f.skill)).join(', ')}`}>
                        ⚠ {r.failed_tools.length} failed
                      </span>
                    )}
                  </td>
                  <td className="px-2 py-2 text-right font-mono tabular-nums"><ClassBasis r={r} ruleSet={ruleSet} /></td>
                  <td className="px-4 py-2 text-xs text-muted-foreground">
                    {r.acmg?.clinvar
                      ? <span className={r.acmg.clinvar.agreement === 'differs' ? 'text-amber-700 dark:text-amber-400' : ''}>
                          {r.acmg.clinvar.classification} {'★'.repeat(r.acmg.clinvar.stars)}
                        </span>
                      : '–'}
                  </td>
                </tr>
              )
            })}
            {waiting.map((v) => (
              <tr key={v.variant_id} className="border-t text-muted-foreground">
                <td className="px-4 py-2">–</td>
                <td className="max-w-[22rem] px-2 py-2">
                  <span className="block truncate font-mono text-xs" title={v.build_variant_id}>{shortSeq(v.build_variant_id)}</span>
                </td>
                <td className="px-2 py-2 text-xs" colSpan={4}>
                  {failed.has(v.variant_id)
                    ? <span className="text-destructive">Failed: <LongText text={failed.get(v.variant_id) ?? ''} max={120} /></span>
                    : finished ? 'Not interpreted' : started.has(v.variant_id) ? <>Scoring<Dots /></> : 'Waiting'}
                </td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </section>
  )
}

function describe(e: JobEvent): { title: string; detail?: string; tone?: 'error' | 'muted' } {
  const agent = (e.agent as string) ?? ''
  switch (e.type) {
    case 'normalizing':
      return { title: `Normalizing ${clip(e.input as string)}` }
    case 'vcf_parsed':
      return { title: `VCF read: ${e.records as number} records, ${e.build as string}` }
    case 'normalized':
      return { title: `Normalized → ${(e.variants as NormalizedVariant[]).map((v) => shortSeq(v.build_variant_id)).join(', ')}` }
    case 'normalization_error':
      return { title: `Could not normalize ${clip(e.input as string)}`, detail: `${e.error as string}\n\nInput: ${e.input as string}`, tone: 'error' }
    case 'variant_started':
      return { title: `Interpreting ${shortSeq(e.variant_id as string)} (${(e.index as number) + 1}/${e.total as number})` }
    case 'agent_started':
      return { title: `Agent ${agent} started`, detail: `${e.model as string} · tools: ${(e.tools as string[]).join(', ') || 'none'}` }
    case 'agent_note':
      return { title: `${agent} says`, detail: e.text as string, tone: 'muted' }
    case 'tool_call':
      return { title: `${agent} → ${e.skill as string}`, detail: Object.keys(e.arguments as object).length ? JSON.stringify(e.arguments) : undefined }
    case 'tool_result': {
      if (!e.ok) return { title: `${e.skill as string} failed`, detail: e.error as string, tone: 'error' }
      const ev = e.evidence as Evidence[]
      return { title: `${e.skill as string} returned ${ev.length} finding(s)`, detail: ev.map((x) => `• ${x.summary}`).join('\n'), tone: 'muted' }
    }
    case 'agent_retry':
      return { title: `${agent} output invalid, retrying`, detail: e.error as string, tone: 'error' }
    case 'agent_output':
      return { title: `${agent} finished`, detail: typeof e.output === 'string' ? e.output : JSON.stringify(e.output, null, 1), tone: 'muted' }
    case 'agent_error':
      return { title: `${agent} failed`, detail: e.error as string, tone: 'error' }
    case 'acmg_rules': {
      const a = e.acmg as AcmgAssessment
      return { title: `Rules applied: ${a.criteria.map((c) => c.code + (c.strength ? `_${c.strength}` : '')).join(', ') || 'no criteria'} → ${a.classification}` }
    }
    case 'batch_preloaded':
    case 'llm_unavailable':
    case 'notice':
      return { title: e.message as string, tone: 'muted' }
    case 'variant_result':
      return { title: e.from_database ? `${shortSeq(e.variant_id as string)} taken from the variant database` : `Done with ${shortSeq(e.variant_id as string)}` }
    case 'variant_from_database':
      return { title: `${shortSeq(e.variant_id as string)} is in the variant database (annotated ${fmtDate(e.updated_at as number)}${e.stale ? ', out of date' : ''}); no service called` }
    case 'job_error':
      return { title: 'Job failed', detail: e.error as string, tone: 'error' }
    case 'variant_rescored': {
      const rerun = (e.rerun as { skill: string; ok: boolean }[]) ?? []
      return { title: `Reran ${rerun.map((x) => `${toolLabel(x.skill)} (${x.ok ? 'ok' : 'failed'})`).join(', ')}` }
    }
    case 'variant_error':
      return { title: `Variant failed: ${e.variant_id as string}`, detail: e.error as string, tone: 'error' }
    case 'job_finished':
      return { title: e.status === 'cancelled' ? 'Scoring cancelled' : `Job ${e.status as string}` }
    default:
      return { title: e.type }
  }
}

function StepList({ events }: { events: JobEvent[] }) {
  return (
    <ol className="space-y-2 text-sm">
      {events.map((e) => {
        const { title, detail, tone } = describe(e)
        return (
          <li key={e.seq} className="border-l-2 pl-3">
            <div className={tone === 'error' ? 'text-destructive' : ''}><LongText text={title} /></div>
            {detail && (
              <details>
                <summary className="cursor-pointer text-xs text-muted-foreground">details</summary>
                <pre className="mt-1 max-h-96 overflow-auto whitespace-pre-wrap text-xs text-muted-foreground [overflow-wrap:anywhere]">{detail}</pre>
              </details>
            )}
          </li>
        )
      })}
    </ol>
  )
}

// What the job is doing now; empty once it finished fine (the results show that).
export function statusLine(events: JobEvent[], running: boolean): string {
  if (!events.length) return running ? 'Starting' : ''
  const last = events[events.length - 1]
  if (!running && last.type === 'job_finished' && last.status === 'done') return ''
  if (!running && last.type === 'job_finished') {
    const problem = [...events].reverse().find((e) => describe(e).tone === 'error')
    return problem ? describe(problem).title : describe(last).title
  }
  return describe(last).title
}
