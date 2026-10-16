// Evidence summary for a CNV: the ACMG/ClinGen CNV points (Riggs et al. 2020, backend services/cnv_rules.py).
// Each criterion carries its own points (e.g. 2A +1.00, 3B +0.45, 4O -1.00); the total gives the class:
// >= 0.99 pathogenic, 0.90 to 0.98 likely pathogenic, -0.89 to 0.89 uncertain, -0.90 to -0.98 likely benign, <= -0.99 benign.
import { InfoTip, Term } from './Explain'
import type { VariantResult } from './api'

const MIN = -2
const MAX = 2
const ZONES: [string, number, number, string][] = [
  ['B', MIN, -0.985, 'bg-emerald-700/70'],
  ['LB', -0.985, -0.895, 'bg-emerald-500/60'],
  ['VUS', -0.895, 0.895, 'bg-zinc-400/50'],
  ['LP', 0.895, 0.985, 'bg-orange-500/70'],
  ['P', 0.985, MAX, 'bg-red-600/70'],
]
const pct = (x: number) => ((Math.min(MAX, Math.max(MIN, x)) - MIN) / (MAX - MIN)) * 100
export const fmtPoints = (p: number) => (p > 0 ? `+${p.toFixed(2)}` : p.toFixed(2))

const CHIP = {
  pathogenic: 'bg-red-100 text-red-800 dark:bg-red-950 dark:text-red-200',
  benign: 'bg-emerald-100 text-emerald-800 dark:bg-emerald-950 dark:text-emerald-200',
  neutral: 'bg-zinc-200 text-zinc-700 dark:bg-zinc-800 dark:text-zinc-200',
}

const SV_INFO = 'No ACMG/ClinGen standard exists for inversions, insertions, translocations or complex SVs. They are ' +
  'scored with the CNV points (Riggs et al. 2020) carried over to the breakpoints: a breakpoint that splits a ' +
  'haploinsufficient gene inside its coding sequence counts as losing that gene (2E, +0.90), no gene nearby gives 1B ' +
  '(-0.60) and a common gnomAD-SV event gives 4O (-1.00). Dosage-sensitive genes within 1 Mb are listed as possible ' +
  'position effects (PE) without points. The class thresholds are the CNV ones.'

const SV_WORDS: Record<string, string> = { INV: 'Inversion', INS: 'Insertion', BND: 'Translocation or breakend', CPX: 'Complex rearrangement' }

function describeSv(v: VariantResult['variant']): string {
  const word = SV_WORDS[v.sv_type ?? ''] ?? 'Structural variant'
  if (v.sv_type === 'BND') {
    const at = (c: string, p: number) => `${c}:${p.toLocaleString('en-US')}`
    return v.mate_chrom && v.mate_pos ? `${word} joining ${at(v.chrom, v.pos)} to ${at(v.mate_chrom, v.mate_pos)}` : `Single breakend at ${at(v.chrom, v.pos)}`
  }
  return v.subtype ? `${word} (${v.subtype})` : word
}

export function CnvSummary({ r }: { r: VariantResult }) {
  const a = r.acmg!
  const criteria = a.criteria.map((c) => ({ code: c.code, points: c.points ?? 0 }))
  const total = a.points ?? criteria.reduce((s, c) => s + c.points, 0)
  const v = r.variant
  const sv = r.acmg?.framework === 'sv'
  const length = v.sv_type === 'INS' ? v.svlen ?? null : v.sv_type !== 'BND' && v.end ? v.end - v.pos + 1 : null
  const genes = (r.annotations as { protein_coding_genes?: number }).protein_coding_genes
  const morbid = r.annotations.omim_morbid_genes
  const chips = (codes: string[]) => {
    const hit = criteria.filter((c) => codes.includes(c.code))
    return hit.length
      ? hit.map((c, i) => (
        <span key={c.code + i} className={`inline-flex items-baseline gap-1 rounded-xs px-1.5 py-0.5 text-xs ${CHIP[c.points > 0 ? 'pathogenic' : c.points < 0 ? 'benign' : 'neutral']}`}>
          <Term>{c.code}</Term>
          <span className="font-mono tabular-nums">{fmtPoints(c.points)}</span>
        </span>
      ))
      : <span className="text-xs text-muted-foreground">not met</span>
  }

  return (
    <div className="space-y-3 rounded-lg border px-4 py-3" aria-label="Evidence summary">
      <div className="flex flex-wrap items-baseline justify-between gap-x-4 gap-y-1">
        <span className="text-xs font-medium text-muted-foreground">
          {sv ? 'Structural variant evidence summary' : 'CNV evidence summary'}
          <InfoTip
            label={sv ? 'About the SV points' : 'About the CNV points'}
            text={sv ? SV_INFO : 'CNVs are scored with the ACMG/ClinGen CNV technical standards (Riggs et al. 2020), not the sequence-variant ' +
              'criteria. Each section adds points: genomic content (1), dosage-sensitive genes and regions (2), number of ' +
              'genes (3), population and published evidence (4) and inheritance (5). 0.99 or more is pathogenic, 0.90 to 0.98 ' +
              'likely pathogenic, -0.89 to 0.89 uncertain, -0.90 to -0.98 likely benign, -0.99 or less benign. Sections 4A-4N ' +
              'and 5 need case data and are not scored automatically.'}
          />
        </span>
        <span className="text-sm">
          <span className="text-2xl font-semibold tabular-nums">{fmtPoints(total)}</span>
          <span className="ml-1.5 text-muted-foreground">points, {a.classification.toLowerCase()}</span>
        </span>
      </div>
      <p className="text-xs text-muted-foreground">
        {sv ? describeSv(v) : `Copy-number ${v.sv_type === 'DUP' ? 'gain' : 'loss'}`}
        {length ? `, ${length >= 1e6 ? `${(length / 1e6).toFixed(2)} Mb` : `${(length / 1e3).toFixed(1)} kb`}` : ''}
        {v.copy_number != null ? `, ${v.copy_number} ${v.copy_number === 1 ? 'copy' : 'copies'}` : ''}
        {typeof genes === 'number' ? `, ${genes} protein-coding gene${genes === 1 ? '' : 's'}` : ''}
      </p>
      {morbid && (
        <p className="text-xs" title="Genes OMIM links to at least one phenotype (OMIM morbid map)">
          <span className="text-muted-foreground">OMIM morbid {sv ? 'genes at a breakpoint' : 'genes'}: </span>
          {morbid.length ? <i>{morbid.slice(0, 30).join(', ')}{morbid.length > 30 ? ` and ${morbid.length - 30} more` : ''}</i> : 'none'}
        </p>
      )}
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
        </div>
      </div>
      {a.categories && (
        <div className="space-y-1.5 border-t pt-3 text-sm">
          {a.categories.map((g) => (
            <div key={g.name} className="grid gap-x-3 gap-y-0.5 sm:grid-cols-[13rem_1fr]">
              <span className="text-muted-foreground">{g.name}</span>
              <div className="flex flex-wrap items-baseline gap-x-2 gap-y-1">
                {chips(g.codes)}
                <span className="text-xs text-muted-foreground">from {g.sources.join(', ')}</span>
              </div>
            </div>
          ))}
        </div>
      )}
    </div>
  )
}
