// Near the top of a variant card: the genes a CNV or SV involves (backend skills/cnv_genes.py, sv_breakpoints.py,
// clingen_cnv.py), with the clinically relevant ones first and marked; and the pseudogene warning, shown only as
// the warning box on the card (backend services/pseudogenes.py).
import { useState } from 'react'
import { TriangleAlert } from 'lucide-react'
import type { CnvGene, SvGene, VariantResult } from './api'

const SHOWN = 24  // chips before "Show all"
const DOSAGE_LABEL: Record<string, string> = { '3': 'sufficient', '2': 'emerging', '1': 'little', '30': 'autosomal recessive' }

type Chip = {
  symbol: string; whole: boolean; where: string  // where: how the variant touches it, in words
  morbid: boolean; hi?: string; ts?: string
}

const relevant = (c: Chip, loss: boolean) => c.morbid || (loss ? c.hi === '3' : c.ts === '3')

function cnvWhere(g: CnvGene): string {
  const exons = g.effect?.exons_hit
  const ex = exons?.length ? `, exon${exons.length > 1 ? 's' : ''} ${exons.length > 1 ? `${exons[0]}–${exons[exons.length - 1]}` : exons[0]}${g.effect?.exon_count ? ` of ${g.effect.exon_count}` : ''}` : ''
  switch (g.overlap) {
    case 'contained': return 'whole gene'
    case 'intragenic': return `inside the gene${ex}`
    case '5prime': return `5′ end${ex}`
    case '3prime': return `3′ end${ex}`
  }
}

function svWhere(g: SvGene, side: string): string {
  const e = g.effect
  return e ? `breakpoint ${side} in ${e.where}${e.number ? ` ${e.number}` : ''}${e.exon_count ? ` of ${e.exon_count}` : ''} (${e.part})` : `breakpoint ${side}`
}

// ClinGen HI and TS scores by gene, from the clingen_cnv evidence.
function dosageScores(r: VariantResult): Record<string, { hi?: string; ts?: string }> {
  const ev = r.evidence.find((e) => e.source === 'clingen_cnv')
  const genes = (ev?.data?.genes as { name: string; hi: string; ts: string }[] | undefined) ?? []
  return Object.fromEntries(genes.map((g) => [g.name.toUpperCase(), { hi: g.hi, ts: g.ts }]))
}

function GeneChip({ c, loss }: { c: Chip; loss: boolean }) {
  const dose = loss ? c.hi : c.ts
  const tags = [
    c.morbid && 'OMIM disease gene',
    c.hi && DOSAGE_LABEL[c.hi] && `ClinGen HI: ${DOSAGE_LABEL[c.hi]}`,
    c.ts && DOSAGE_LABEL[c.ts] && `ClinGen TS: ${DOSAGE_LABEL[c.ts]}`,
  ].filter(Boolean)
  const strong = relevant(c, loss)
  return (
    <span title={[`${c.symbol}: ${c.where}`, ...tags].join('\n')}
      className={`inline-flex items-center gap-1 rounded-xs border px-1.5 py-0.5 text-xs ${c.whole ? '' : 'border-dashed'} ${strong ? 'border-foreground/60 bg-background font-medium' : 'text-muted-foreground'}`}>
      <i>{c.symbol}</i>
      {!c.whole && <span className="font-normal text-muted-foreground">{c.where.startsWith('5′') ? '5′' : c.where.startsWith('3′') ? '3′' : c.where.startsWith('breakpoint') ? 'cut' : 'part'}</span>}
      {c.morbid && <span className="rounded-[2px] bg-red-100 px-1 text-[10px] font-medium text-red-800 dark:bg-red-950 dark:text-red-200">OMIM</span>}
      {dose === '3' && <span className="rounded-[2px] bg-orange-100 px-1 text-[10px] font-medium text-orange-800 dark:bg-orange-950 dark:text-orange-200">{loss ? 'HI 3' : 'TS 3'}</span>}
      {dose === '30' && <span className="rounded-[2px] bg-zinc-200 px-1 text-[10px] text-zinc-700 dark:bg-zinc-800 dark:text-zinc-200">AR</span>}
    </span>
  )
}

export function InvolvedGenes({ r }: { r: VariantResult }) {
  const [all, setAll] = useState(false)
  const ann = r.annotations
  if (!ann.cnv_genes && !ann.sv_breakpoints) return null
  const loss = r.variant.sv_type === 'DEL'
  const morbid = new Set(ann.omim_morbid_genes ?? [])
  const scores = dosageScores(r)

  let chips: Chip[] = []
  let nearby: SvGene[] = []
  let noncoding = 0
  if (ann.cnv_genes) {
    const coding = ann.cnv_genes.filter((g) => g.biotype === 'protein_coding')
    noncoding = ann.cnv_genes.length - coding.length
    chips = coding.map((g) => ({
      symbol: g.symbol, whole: g.overlap === 'contained', where: cnvWhere(g), morbid: !!g.omim?.morbid || morbid.has(g.symbol),
      hi: scores[g.symbol.toUpperCase()]?.hi, ts: scores[g.symbol.toUpperCase()]?.ts,
    }))
  } else if (ann.sv_breakpoints) {
    const seen = new Set<string>()
    ann.sv_breakpoints.forEach((p, i) => {
      for (const g of p.genes) {
        if (g.biotype !== 'protein_coding') { noncoding++; continue }
        if (seen.has(g.symbol)) continue
        seen.add(g.symbol)
        chips.push({ symbol: g.symbol, whole: false, where: svWhere(g, ann.sv_breakpoints!.length > 1 ? String(i + 1) : ''),
          morbid: morbid.has(g.symbol), hi: g.hi, ts: g.ts })
      }
    })
    nearby = ann.sv_breakpoints.flatMap((p) => p.nearby_dosage).filter((g, i, xs) => xs.findIndex((x) => x.symbol === g.symbol) === i)
  }
  // Clinically relevant genes first, then in genomic order.
  chips = [...chips.filter((c) => relevant(c, loss)), ...chips.filter((c) => !relevant(c, loss))]
  const whole = chips.filter((c) => c.whole).length
  const shown = all ? chips : chips.slice(0, SHOWN)
  const keyCount = chips.filter((c) => relevant(c, loss)).length

  return (
    <div className="space-y-2 rounded-lg border px-3 py-2" aria-label="Genes involved">
      <div className="flex flex-wrap items-baseline gap-x-2 text-sm">
        <span className="font-medium">Genes involved</span>
        <span className="text-xs text-muted-foreground">
          {ann.cnv_genes
            ? `${chips.length} protein-coding: ${whole} whole, ${chips.length - whole} partly`
            : `${chips.length} protein-coding gene${chips.length === 1 ? '' : 's'} cut at a breakpoint`}
          {noncoding ? ` · ${noncoding} non-coding not shown` : ''}
          {keyCount ? ` · ${keyCount} clinically relevant, listed first` : ''}
        </span>
      </div>
      {chips.length ? (
        <div className="flex flex-wrap gap-1">
          {shown.map((c) => <GeneChip key={c.symbol} c={c} loss={loss} />)}
          {chips.length > SHOWN && (
            <button type="button" onClick={() => setAll((x) => !x)} className="rounded-xs px-1.5 py-0.5 text-xs text-sky-700 hover:underline dark:text-sky-400">
              {all ? 'Show fewer' : `Show all ${chips.length}`}
            </button>
          )}
        </div>
      ) : <p className="text-xs text-muted-foreground">No protein-coding gene {ann.cnv_genes ? 'overlaps it' : 'is cut'}.</p>}
      {nearby.length > 0 && (
        <p className="text-xs">
          <span className="text-muted-foreground">Dosage-sensitive genes within 1 Mb (possible position effect): </span>
          {nearby.map((g) => <i key={g.symbol} className="mr-1.5">{g.symbol}</i>)}
        </p>
      )}
      <p className="text-[11px] text-muted-foreground">
        Solid border: whole gene; dashed: partly. OMIM: disease gene; {loss ? 'HI 3: established haploinsufficient' : 'TS 3: established triplosensitive'} (ClinGen); AR: autosomal recessive.
      </p>
    </div>
  )
}

export function PseudogeneWarning({ r }: { r: VariantResult }) {
  const w = r.pseudogenes
  if (!w?.genes.length) return null
  return (
    <div role="note" className="flex gap-2 rounded-lg border border-amber-500/50 bg-amber-50 px-3 py-2 text-sm text-amber-950 dark:bg-amber-950/40 dark:text-amber-100">
      <TriangleAlert className="mt-0.5 h-4 w-4 shrink-0 text-amber-600" />
      <div className="min-w-0 space-y-1">
        <p className="font-medium">
          {w.structural ? 'This region overlaps genes with a pseudogene or near-identical paralog' : 'This gene has a pseudogene or near-identical paralog'}
        </p>
        <ul className="space-y-0.5 text-xs">
          {w.genes.map((g) => (
            <li key={g.gene}>
              <i className="font-medium">{g.gene}</i>: {g.pseudogenes.join(', ')}{g.region ? ` (${g.region})` : ''}
              {g.source === 'HGNC' && <span className="opacity-70"> · HGNC</span>}
            </li>
          ))}
        </ul>
        <p className="text-xs">{w.why}</p>
      </div>
    </div>
  )
}
