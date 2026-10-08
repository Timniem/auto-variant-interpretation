import { useState, type ReactNode } from 'react'
import { Markdown } from './Markdown'
import { shortSeq } from './utils'
import { CollapseGroup, CollapsibleSection } from './Collapsible'
import { Dots } from './Dots'
import { InfoTip, Term } from './Explain'
import { explain } from './glossary'
import type { AcmgAssessment, ClinVarCall, RuleSet, Direction, Evidence, JobEvent, LiteratureOpinion, NormalizedVariant, Score, VariantResult } from './api'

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
  return <span className={`inline-block whitespace-nowrap rounded px-1.5 py-0.5 text-xs ${DIRECTION_STYLE[direction]}`}>{children}</span>
}

function Section({ title, children }: { title: string; children: ReactNode }) {
  return <CollapsibleSection title={title}>{children}</CollapsibleSection>
}

// A variant id or input with long alleles shortened (GGT...ATT); a toggle shows every nucleotide.
// Copying the shortened text copies the full one.
function SeqText({ text, className = '' }: { text: string; className?: string }) {
  const [open, setOpen] = useState(false)
  const short = shortSeq(text)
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
        {open ? 'Show less' : 'Show all nucleotides'}
      </button>
    </>
  )
}

function VariantHeader({ v, gene, hgvsc, hgvsp }: { v: NormalizedVariant; gene?: string; hgvsc?: string; hgvsp?: string }) {
  const short = (x?: string) => x?.split(':').pop()
  return (
    <div className="space-y-1">
      <div className="font-mono text-base font-semibold break-all">
        <SeqText text={v.build_variant_id} />
      </div>
      {(gene || hgvsc) && (
        <div className="text-sm">
          <span className="font-medium italic">{gene}</span> {short(hgvsc)} {short(hgvsp)}
        </div>
      )}
      <div className="text-xs text-muted-foreground">
        from <SeqText text={v.input} className="font-mono" />
        {v.lifted_from && <> · lifted from {v.lifted_from}</>}
        {!v.left_aligned && <> · not left-aligned (no reference available)</>}
      </div>
      {v.ref_matches_genome === false && (
        <div className="text-xs text-destructive">REF does not match the reference genome; check the build.</div>
      )}
      {v.warnings.map((w) => (
        <div key={w} className="text-xs text-muted-foreground break-words" title={w !== shortSeq(w) ? w : undefined}>⚠ {shortSeq(w)}</div>
      ))}
    </div>
  )
}

function ResultHeader({ r }: { r: VariantResult }) {
  return (
    <div className="flex flex-wrap items-start justify-between gap-3">
      <VariantHeader v={r.variant} gene={r.annotations.gene} hgvsc={r.annotations.hgvsc} hgvsp={r.annotations.hgvsp} />
      {r.acmg && (
        <div className="flex flex-col items-end gap-1">
          <span className={`rounded-full px-3 py-1 text-sm font-medium ${CLASS_STYLE[r.acmg.classification] ?? 'border'}`}>
            {r.acmg.classification}
            <InfoTip inherit text={explain(r.acmg.classification)} label={`About ${r.acmg.classification}`} />
          </span>
          {r.acmg.clinvar && <ClinVarLine c={r.acmg.clinvar} />}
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
      className={`text-xs underline-offset-2 hover:underline ${differs ? 'rounded bg-amber-100 px-1.5 py-0.5 text-amber-900 dark:bg-amber-950 dark:text-amber-200' : 'text-muted-foreground'}`}
      title={c.review_status ?? undefined}
    >
      ClinVar: {c.classification} <span aria-label={`${c.stars} stars`}>{'★'.repeat(c.stars) || 'no stars'}</span>
      {differs && ' · differs, review the submissions'}
    </a>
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
              <td className="py-1.5 pr-3 font-mono text-xs">{s.display}</td>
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
            {e.summary.length > 400 ? `${e.summary.slice(0, 400)}…` : e.summary}{' '}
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
        <section key={v.build_variant_id} className="rounded-xl border border-dashed p-4">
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

function EvidenceSummary({ r }: { r: VariantResult }) {
  const criteria = (r.acmg?.criteria ?? []).map((c) => criterionPoints(c.code, c.strength))
  const total = criteria.reduce((sum, c) => sum + c.points, 0)
  const standAlone = criteria.some((c) => c.strength === 'stand_alone' && c.benign)
  const toward = (benign: boolean) => criteria.filter((c) => c.benign === benign).sort((a, b) => Math.abs(b.points) - Math.abs(a.points))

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
      <span key={c.code} className={`inline-flex items-baseline gap-1 rounded px-1.5 py-0.5 text-xs ${DIRECTION_STYLE[c.benign ? 'benign' : 'pathogenic']}`}>
        <Term>{c.code}</Term>
        <span className="opacity-80">{STRENGTH_LABEL[c.strength] ?? c.strength}</span>
        <span className="font-mono tabular-nums">{c.points > 0 ? `+${c.points}` : c.points}</span>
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
                : 'The class badge uses the ACMG/AMP 2015 combining rules (Table 5), which usually agree. ') +
              'Below, the evidence by category: each ' +
              'category gives at most one criterion however many tools feed it (ACMG 2015: computational evidence is used only once).'}
          />
        </span>
        {r.acmg && (
          <span className="text-sm">
            <span className="text-2xl font-semibold tabular-nums">{total > 0 ? `+${total}` : total}</span>
            <span className="ml-1.5 text-muted-foreground">points, {pointsClass(total, standAlone).toLowerCase()} range</span>
          </span>
        )}
      </div>

      {r.acmg ? (
        <>
          <div className="space-y-1" aria-hidden>
            <div className="relative h-2.5 w-full overflow-hidden rounded-full bg-muted">
              {ZONES.map(([label, lo, hi, color]) => (
                <div key={label} className={`absolute inset-y-0 ${color}`} style={{ left: `${pct(lo)}%`, width: `${pct(hi) - pct(lo)}%` }} />
              ))}
              <div className="absolute inset-y-0 w-px bg-foreground/40" style={{ left: `${pct(0)}%` }} />
            </div>
            <div className="relative h-3">
              <div className="absolute -top-[18px] h-4 w-1 -translate-x-1/2 rounded-full bg-foreground ring-2 ring-card" style={{ left: `${pct(total)}%` }} />
              {ZONES.map(([label, lo, hi]) => (
                <span key={label} className="absolute -translate-x-1/2 text-[10px] text-muted-foreground" style={{ left: `${(pct(lo) + pct(hi)) / 2}%` }}>{label}</span>
              ))}
              <span className="absolute -translate-x-1/2 text-[10px] text-muted-foreground" style={{ left: `${pct(0)}%` }}>0</span>
            </div>
          </div>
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

function LiteratureList({ papers, summary }: { papers: LiteratureOpinion[]; summary?: string | null }) {
  if (!papers.length) return <p className="text-sm text-muted-foreground">No papers found in PubMed for this variant.</p>
  const order = { pathogenic: 0, benign: 1, uncertain: 2, not_about_variant: 3 }
  const rank = (p: LiteratureOpinion) => (p.stance ? order[p.stance] : 4)
  return (
    <div className="space-y-3">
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
        Applied by fixed rules from the tool results and the facts read from the papers; the class ({r.acmg.classification})
        follows from them with {r.acmg.framework === 'clingen'
          ? `the ClinGen points scale (${r.acmg.points ?? 0} points; the ACMG 2015 combining rules give ${r.acmg.table5 ?? 'the same'})`
          : `the ACMG/AMP 2015 combining rules${r.acmg.framework === 'clingen_table5' ? ' over the ClinGen SVI criteria' : ''}`}.
        Each criterion names its source and guideline.
      </p>
      <ul className="space-y-1 text-sm">
        {r.acmg.criteria.map((c) => (
          <li key={c.code + c.rationale} className="flex gap-2">
            <span className="w-36 shrink-0 font-mono text-xs pt-0.5">
              <Term>{c.code}</Term>{c.strength ? ` (${c.strength.replace('_', ' ')})` : ''}
            </span>
            <span className="space-y-0.5">
              <span className="block">{c.rationale}</span>
              {(c.source || c.ref) && (
                <span className="block text-xs text-muted-foreground">
                  {c.source && <>From {c.source}</>}{c.source && c.ref && ' · '}{c.ref}
                </span>
              )}
              {c.departure && (
                <span className="block text-xs text-amber-700 dark:text-amber-400">Departs from the guideline: {c.departure}</span>
              )}
            </span>
          </li>
        ))}
        {!r.acmg.criteria.length && <li className="text-muted-foreground">No criteria met.</li>}
      </ul>
      {(r.acmg.notes ?? []).map((n) => <p key={n} className="text-xs text-muted-foreground">{n}</p>)}
      <Markdown text={r.acmg.rationale} className="text-xs text-muted-foreground" />
    </div>
  )
}

// Score tab: the verdict and everything behind it. The class, every tool's raw
// score against its threshold, what the papers say, what the model concluded,
// the report, and (collapsed) every step the job took.
export function ScoreView({ results, pending, events, ruleSet }: {
  results: VariantResult[]; pending: NormalizedVariant[]; events: JobEvent[]; ruleSet: RuleSet
}) {
  // Show the assessment for the rule set picked in the sidebar (older saved jobs only have the default one).
  const shown = results.map((r) => ({ ...r, acmg: r.acmg_by_framework?.[ruleSet] ?? r.acmg }))
  return (
    <div className="space-y-4">
      {shown.length > 0 && <CollapseGroup label="score sections">{shown.map((r) => (
        <section key={r.variant.build_variant_id} className="rounded-xl border bg-card p-4 space-y-5">
          <ResultHeader r={r} />
          <EvidenceSummary r={r} />
          <Section title="Scores">
            <ScoreTable scores={r.scores} />
          </Section>
          <Section title="ACMG criteria">
            <AcmgCriteria r={r} />
          </Section>
          <Section title="Literature">
            <LiteratureList papers={r.literature} summary={r.literature_summary} />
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
            <p key={e} className="text-xs text-destructive">{e}</p>
          ))}
        </section>
      ))}</CollapseGroup>}
      <Pending results={results} pending={pending} />
      {events.length > 0 && (
        <details className="rounded-xl border p-4" open={!results.length}>
          <summary className="cursor-pointer text-sm font-medium">Steps ({events.length})</summary>
          <div className="mt-3"><StepList events={events} /></div>
        </details>
      )}
    </div>
  )
}

function describe(e: JobEvent): { title: string; detail?: string; tone?: 'error' | 'muted' } {
  const agent = (e.agent as string) ?? ''
  switch (e.type) {
    case 'normalizing':
      return { title: `Normalizing ${e.input as string}` }
    case 'vcf_parsed':
      return { title: `VCF read: ${e.records as number} records, ${e.build as string}` }
    case 'normalized':
      return { title: `Normalized → ${(e.variants as NormalizedVariant[]).map((v) => shortSeq(v.build_variant_id)).join(', ')}` }
    case 'normalization_error':
      return { title: `Could not normalize ${e.input as string}`, detail: e.error as string, tone: 'error' }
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
    case 'llm_unavailable':
    case 'notice':
      return { title: e.message as string, tone: 'muted' }
    case 'variant_result':
      return { title: `Done with ${shortSeq(e.variant_id as string)}` }
    case 'job_error':
      return { title: 'Job failed', detail: e.error as string, tone: 'error' }
    case 'job_finished':
      return { title: `Job ${e.status as string}` }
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
            <div className={tone === 'error' ? 'text-destructive' : ''}>{title}</div>
            {detail && (
              <details>
                <summary className="cursor-pointer text-xs text-muted-foreground">details</summary>
                <pre className="mt-1 whitespace-pre-wrap break-words text-xs text-muted-foreground">{detail}</pre>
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
