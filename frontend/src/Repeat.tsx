// Evidence summary for a tandem repeat (backend services/tr_rules.py): at a disease locus the allele's repeat count
// against the curated ranges (gnomAD STR, else STRchive); everywhere, how common the length is in the population
// (gnomAD STR at disease loci, TRExplorer's TenK10K, HPRC and All of Us elsewhere).
import { InfoTip, Term } from './Explain'
import type { RepeatPopulation, RepeatSummary, VariantResult } from './api'

const ZONES: [keyof RepeatSummary['ranges'], string, string][] = [
  ['benign', 'normal', 'bg-emerald-500/60'],
  ['intermediate', 'intermediate', 'bg-amber-400/70'],
  ['pathogenic', 'pathogenic', 'bg-red-600/70'],
]
const fmtRange = (r: [number | null, number | null] | null) =>
  !r ? 'not defined' : r[0] != null && r[1] != null ? `${r[0]}–${r[1]}` : r[0] != null ? `${r[0]} or more` : `up to ${r[1]}`
const pctText = (f: number) => (f === 0 ? '0%' : f < 0.001 ? '<0.1%' : `${(f * 100).toFixed(f < 0.1 ? 1 : 0)}%`)

function PopulationTable({ rows, count }: { rows: RepeatPopulation[]; count: number }) {
  return (
    <div className="border-t pt-3">
      <p className="mb-1.5 text-xs text-muted-foreground">How common this length is</p>
      <div className="overflow-x-auto">
        <table className="w-full text-sm tabular-nums">
          <thead className="text-left text-xs text-muted-foreground">
            <tr>
              <th className="py-1 pr-3 font-normal">Population</th>
              <th className="py-1 pr-3 font-normal">Alleles</th>
              <th className="py-1 pr-3 font-normal">≥ {count} repeats</th>
              <th className="py-1 pr-3 font-normal">Most common</th>
              <th className="py-1 pr-3 font-normal">99th pct.</th>
              <th className="py-1 font-normal">Longest</th>
            </tr>
          </thead>
          <tbody>
            {rows.map((p) => (
              <tr key={p.cohort} title={p.description}>
                <td className="py-1 pr-3">{p.cohort}</td>
                <td className="py-1 pr-3">{p.alleles.toLocaleString('en-US')}</td>
                <td className="py-1 pr-3">{p.fraction != null ? `${(p.at_least ?? 0).toLocaleString('en-US')} (${pctText(p.fraction)})` : '–'}</td>
                <td className="py-1 pr-3">{p.mode ?? p.median ?? '–'}</td>
                <td className="py-1 pr-3">{p.p99 ?? '–'}</td>
                <td className="py-1">{p.max ?? '–'}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </div>
  )
}

export function RepeatSummaryCard({ r }: { r: VariantResult }) {
  const a = r.acmg!
  const s = a.repeat
  const v = r.variant
  const count = s?.count ?? v.repeat_count ?? 0
  const hasRanges = !!s && Object.values(s.ranges).some(Boolean)
  const top = s ? (s.ranges.pathogenic?.[0] ?? s.ranges.intermediate?.[1] ?? s.ranges.benign?.[1] ?? count) : count
  const max = Math.max(count * 1.15, top * 1.5, 10)
  const pct = (x: number) => (Math.min(max, Math.max(0, x)) / max) * 100
  const locusLine = a.criteria.find((c) => c.code === 'Locus')?.rationale

  return (
    <div className="space-y-3 rounded-lg border px-4 py-3" aria-label="Evidence summary">
      <div className="flex flex-wrap items-baseline justify-between gap-x-4 gap-y-1">
        <span className="text-xs font-medium text-muted-foreground">
          Tandem repeat summary
          <InfoTip
            label="About repeat classification"
            text={'Repeat expansions are not scored with ACMG criteria. At a known disease locus the class follows from the ' +
              "range the allele's repeat count falls in (gnomAD STR, or STRchive for loci gnomAD lacks): normal is benign, " +
              'intermediate or reduced penetrance is uncertain, pathogenic is pathogenic; a repeat unit other than the ' +
              'pathogenic one changes this. Elsewhere the population decides (TRExplorer): a length carried by at least 1% of ' +
              'alleles in a population is likely benign, a rarer one stays uncertain. The other allele, interruptions, ' +
              'mosaicism and methylation are not evaluated.'}
          />
        </span>
        <span className="text-sm">
          <span className="text-2xl font-semibold tabular-nums">{count}</span>
          <span className="ml-1.5 text-muted-foreground">× {s?.motif ?? v.motif}, {a.classification.toLowerCase()}</span>
        </span>
      </div>
      <p className="text-xs text-muted-foreground">
        {s?.disease
          ? <>
              {s.gene ? <Term>{s.gene}</Term> : null} ({s.locus_id}): {s.disease}
              {s.range_source ? `; ranges from ${s.range_source}` : ''}
              {s.motif_class !== 'pathogenic' && s.motif_class !== 'reference' ? `; ${s.motif_class === 'benign' ? 'benign' : 'unrecognised'} repeat unit` : ''}
            </>
          : <>{locusLine}{v.ref_count != null ? ` Reference: ${v.ref_count} copies.` : ''}</>}
      </p>
      {s && hasRanges && (
        <>
          <div className="space-y-1" aria-hidden>
            <div className="relative h-2.5 w-full overflow-hidden rounded-full bg-muted">
              {ZONES.map(([key, , color]) => {
                const range = s.ranges[key]
                if (!range) return null
                const lo = range[0] ?? 0
                const hi = range[1] ?? max
                return <div key={key} className={`absolute inset-y-0 ${color}`} style={{ left: `${pct(lo)}%`, width: `${Math.max(0.5, pct(hi) - pct(lo))}%` }} />
              })}
            </div>
            <div className="relative h-3">
              <div className="absolute -top-[18px] h-4 w-1 -translate-x-1/2 rounded-full bg-foreground ring-2 ring-card" style={{ left: `${pct(count)}%` }} />
            </div>
          </div>
          <div className="grid gap-x-4 gap-y-0.5 text-sm sm:grid-cols-3">
            {ZONES.map(([key, label]) => (
              <span key={key}>
                <span className="text-muted-foreground">{label[0].toUpperCase() + label.slice(1)}: </span>
                <span className="tabular-nums">{fmtRange(s.ranges[key])}</span>
              </span>
            ))}
          </div>
        </>
      )}
      {s?.population && s.population.length > 0 && <PopulationTable rows={s.population} count={count} />}
    </div>
  )
}
