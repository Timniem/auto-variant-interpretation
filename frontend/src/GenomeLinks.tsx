// Links that open a variant's region in the UCSC Genome Browser, IGV-Web and a running IGV desktop (batch port 60151).
// Small variants get a little flank; CNVs and other SVs their whole interval plus 5%; insertions and breakends a
// window around each breakpoint (a breakend gets a link per side).
import type { NormalizedVariant, OmimStatus } from './api'

type Region = { label?: string; chrom: string; start: number; end: number; mark: [number, number] }

const ucscDb = (build: string) => (build === 'GRCh37' ? 'hg19' : 'hg38')
const chr = (c: string) => (c === 'MT' ? 'chrM' : `chr${c}`)

export function variantRegions(v: NormalizedVariant): Region[] {
  const around = (chrom: string, pos: number, label?: string): Region =>
    ({ label, chrom, start: Math.max(1, pos - 100), end: pos + 100, mark: [pos, pos] })
  if (v.kind && v.end != null) {
    if (v.sv_type === 'BND') {
      return [around(v.chrom, v.pos, v.mate_chrom ? 'side 1' : undefined)]
        .concat(v.mate_chrom && v.mate_pos ? [around(v.mate_chrom, v.mate_pos, 'side 2')] : [])
    }
    if (v.sv_type === 'INS') return [around(v.chrom, v.pos)]
    const pad = Math.max(50, Math.round((v.end - v.pos + 1) * 0.05))
    return [{ chrom: v.chrom, start: Math.max(1, (v.outer_start ?? v.pos) - pad), end: (v.outer_end ?? v.end) + pad, mark: [v.pos, v.end] }]
  }
  const last = v.pos + Math.max(v.ref.length, 1) - 1
  return [{ chrom: v.chrom, start: Math.max(1, v.pos - 25), end: last + 25, mark: [v.pos, last] }]
}

export function genomeLinks(v: NormalizedVariant, r: Region) {
  const db = ucscDb(v.build)
  const locus = `${chr(r.chrom)}:${r.start}-${r.end}`
  const highlight = encodeURIComponent(`${db}.${chr(r.chrom)}:${r.mark[0]}-${r.mark[1]}#FFAA00`)
  return {
    ucsc: `https://genome.ucsc.edu/cgi-bin/hgTracks?db=${db}&position=${encodeURIComponent(locus)}&highlight=${highlight}`,
    igvWeb: `https://igv.org/app/?genome=${db}&locus=${encodeURIComponent(locus)}`,
    igvDesktop: `http://localhost:60151/goto?locus=${encodeURIComponent(locus)}`,
  }
}

// Small inline marks in the text colour (black in light mode, white in dark mode), with no external images so they
// also work offline; the full name shows on hover.
function UcscIcon() {
  return (
    <svg viewBox="0 0 24 24" className="h-5 w-5" fill="none" stroke="currentColor" strokeWidth="1.6" aria-hidden>
      <rect x="1.5" y="1.5" width="21" height="21" rx="5" />
      <rect x="4.5" y="9" width="15" height="6" rx="3" />
      <path d="M8 9v6M10 9v6M14.5 9v6M16 9v6" strokeWidth="1.2" />
      <path d="M12 5.5v2.5M12 16v2.5" />
    </svg>
  )
}

function IgvIcon({ desktop }: { desktop?: boolean }) {
  return (
    <svg viewBox="0 0 24 24" className="h-5 w-5" aria-hidden>
      {desktop
        ? <path d="M3.5 2.5h17a2 2 0 0 1 2 2v11a2 2 0 0 1-2 2h-17a2 2 0 0 1-2-2v-11a2 2 0 0 1 2-2zM8 21.5h8M12 17.5v4"
                fill="none" stroke="currentColor" strokeWidth="1.6" strokeLinecap="round" />
        : <circle cx="12" cy="12" r="10.5" fill="none" stroke="currentColor" strokeWidth="1.6" />}
      <text x="12" y={desktop ? 13.2 : 15} textAnchor="middle" fontSize="7.5" fontWeight="700" fill="currentColor"
            fontFamily="ui-sans-serif, system-ui, sans-serif">IGV</text>
    </svg>
  )
}

// OMIM (skills/omim.py): a filled circle when the gene is OMIM morbid, an outline when it only has an OMIM entry,
// nothing when it has none or the source cannot tell. Phenotypes on hover; links to the gene's entry.
function OmimLink({ o, gene }: { o: OmimStatus; gene?: string }) {
  if (!o.morbid && !o.in_omim) return null
  const lines = o.phenotypes.map((p) =>
    `${p.kind === 'disease' ? '' : `(${p.kind}) `}${p.name}${p.mim ? ` ${p.mim}` : ''}${p.inheritance ? `, ${p.inheritance}` : ''}${p.key ? `, key ${p.key}` : ''}`)
  const title = o.morbid
    ? `OMIM morbid${gene ? ` (${gene})` : ''}: ${o.count} phenotype${o.count === 1 ? '' : 's'} (${o.source})\n` + lines.join('\n')
    : `In OMIM${o.gene_mim ? ` (MIM ${o.gene_mim})` : ''}, not morbid: no phenotype linked (${o.source})`
  const href = o.gene_mim ? `https://omim.org/entry/${o.gene_mim}` : `https://omim.org/search?search=${encodeURIComponent(gene ?? '')}`
  return (
    <a className={LINK} href={href} target="_blank" rel="noreferrer" title={title}
       aria-label={o.morbid ? 'OMIM morbid gene' : 'Gene in OMIM, not morbid'}>
      <svg viewBox="0 0 24 24" className="h-5 w-5" aria-hidden>
        <circle cx="12" cy="12" r="10.5" stroke="currentColor" strokeWidth="1.6" fill={o.morbid ? 'currentColor' : 'none'} />
        <text x="12" y="14.1" textAnchor="middle" fontSize="5.6" fontWeight="700" letterSpacing="-0.15"
              className={o.morbid ? 'fill-background' : 'fill-current'} fontFamily="ui-sans-serif, system-ui, sans-serif">OMIM</text>
      </svg>
    </a>
  )
}

const LINK = 'inline-flex items-center rounded-xs text-foreground opacity-70 transition hover:opacity-100 focus-visible:outline focus-visible:outline-2'

export function GenomeLinks({ v, omim, gene }: { v: NormalizedVariant; omim?: OmimStatus; gene?: string }) {
  return (
    <div className="flex flex-wrap items-center gap-x-4 gap-y-1 text-xs text-muted-foreground">
      {variantRegions(v).map((r, i) => {
        const l = genomeLinks(v, r)
        const where = `${chr(r.chrom)}:${r.start.toLocaleString('en-US')}-${r.end.toLocaleString('en-US')}`
        return (
          <span key={`${r.chrom}:${r.start}`} className="inline-flex items-center gap-x-1.5">
            {r.label && <span>{r.label}:</span>}
            <a className={LINK} href={l.ucsc} target="_blank" rel="noreferrer"
               title={`UCSC Genome Browser (${where})`} aria-label="Open in the UCSC Genome Browser">
              <UcscIcon />
            </a>
            <a className={LINK} href={l.igvWeb} target="_blank" rel="noreferrer"
               title={`IGV-Web (${where})`} aria-label="Open in IGV-Web">
              <IgvIcon />
            </a>
            <a className={LINK} href={l.igvDesktop} target="_blank" rel="noreferrer"
               title={`IGV desktop (${where}): jumps a running IGV to this region; needs its batch port 60151 enabled (View > Preferences > Advanced)`}
               aria-label="Open in IGV desktop">
              <IgvIcon desktop />
            </a>
            {i === 0 && omim && <OmimLink o={omim} gene={gene} />}
          </span>
        )
      })}
    </div>
  )
}
