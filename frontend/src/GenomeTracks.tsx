// AlphaGenome REF vs ALT tracks with transcripts underneath, drawn with Plotly.
// Layout follows molgenis/interAGt (frontend/src/trackFigure.ts, transcriptFigure.ts):
// one subplot per track on a shared, zoomable x-axis, the variant as a dashed line.
import createPlotlyComponent from 'react-plotly.js/factory'
import Plotly from 'plotly.js-dist-min'
import { useIsDark } from './theme'
import type { GenomeTracks } from './api'

const Plot = createPlotlyComponent(Plotly)

const REF_COLOR = '#999999'
const ALT_COLOR = '#FF0C57'
const TX_COLORS = ['#2a78d6', '#1baf7a', '#eda100', '#4a3aa7']
const LANE = 0.7 // vertical pitch of transcript lanes
const EXON = 0.15 // half-height of a UTR exon box
const CDS = 0.3 // half-height of a coding exon box

const axis = (n: number, kind: 'x' | 'y') => (n === 1 ? kind : `${kind}${n}`)
const axisKey = (n: number, kind: 'x' | 'y') => (n === 1 ? `${kind}axis` : `${kind}axis${n}`)

type Tx = GenomeTracks['transcripts'][number]

// Greedy interval packing: each transcript goes in the first lane it fits.
function lanes(txs: Tx[]): Map<Tx, number> {
  const ends: number[] = []
  const out = new Map<Tx, number>()
  for (const tx of txs) {
    const start = tx.exons[0].start
    const end = tx.exons[tx.exons.length - 1].end
    let lane = ends.findIndex((e) => start > e)
    if (lane < 0) lane = ends.push(end) - 1
    else ends[lane] = end
    out.set(tx, lane)
  }
  return out
}

export default function GenomeTracksPlot({ data }: { data: GenomeTracks }) {
  const dark = useIsDark()
  const fg = dark ? '#e2e8f0' : '#0f172a'
  const grid = dark ? 'rgba(148,163,184,0.2)' : 'rgba(100,116,139,0.2)'
  const { tracks, transcripts, interval, variant } = data

  const txLanes = lanes(transcripts)
  const nLanes = transcripts.length ? Math.max(...txLanes.values()) + 1 : 0
  const rows = tracks.length + (transcripts.length ? 1 : 0)
  // Row weights: tracks 1 each, transcripts by lane count.
  const weights = [...tracks.map(() => 1), ...(transcripts.length ? [Math.max(0.5, nLanes * 0.35)] : [])]
  const gap = 0.06
  const total = weights.reduce((a, b) => a + b, 0)
  let top = 1
  const domains = weights.map((w) => {
    const h = (w / total) * (1 - gap * (rows - 1))
    const d: [number, number] = [top - h, top]
    top -= h + gap
    return d
  })

  const traces: unknown[] = []
  const shapes: unknown[] = []
  const annotations: unknown[] = []
  const layout: Record<string, unknown> = {
    height: 90 + 150 * tracks.length + (transcripts.length ? 40 + 28 * nLanes : 0),
    margin: { l: 50, r: 16, t: 30, b: 40 },
    paper_bgcolor: 'rgba(0,0,0,0)',
    plot_bgcolor: 'rgba(0,0,0,0)',
    font: { color: fg, size: 11 },
    hovermode: 'x unified',
    showlegend: true,
    legend: { orientation: 'h', x: 1, xanchor: 'right', y: 1, yanchor: 'bottom' },
    shapes,
    annotations,
  }

  tracks.forEach((t, i) => {
    const row = i + 1
    const x = t.ref.map((_, j) => t.x0 + j * t.step)
    for (const [name, values, color] of [['REF', t.ref, REF_COLOR], ['ALT', t.alt, ALT_COLOR]] as const) {
      traces.push({
        type: 'scatter', mode: 'lines', x, y: values, name, legendgroup: name, showlegend: i === 0,
        line: { color, width: 1.5, shape: t.step > 1 ? 'hv' : 'linear' },
        hovertemplate: `${name}: %{y:.3f}<extra></extra>`,
        xaxis: axis(row, 'x'), yaxis: axis(row, 'y'),
      })
    }
    annotations.push({
      text: t.label, showarrow: false, xref: 'paper', yref: `${axis(row, 'y')} domain`, x: 0, y: 1,
      xanchor: 'left', yanchor: 'bottom', font: { size: 11, color: fg },
    })
  })

  if (transcripts.length) {
    const row = rows
    const xa = axis(row, 'x')
    const ya = axis(row, 'y')
    transcripts.forEach((tx, k) => {
      const y = -(txLanes.get(tx) ?? 0) * LANE
      const color = TX_COLORS[k % TX_COLORS.length]
      const start = tx.exons[0].start
      const end = tx.exons[tx.exons.length - 1].end
      shapes.push({ type: 'line', xref: xa, yref: ya, x0: start, x1: end, y0: y, y1: y, line: { color, width: 1 } })
      for (const e of tx.exons) {
        shapes.push({ type: 'rect', xref: xa, yref: ya, x0: e.start, x1: e.end, y0: y - EXON, y1: y + EXON, fillcolor: color, line: { width: 0 } })
      }
      for (const c of tx.cds) {
        shapes.push({ type: 'rect', xref: xa, yref: ya, x0: c.start, x1: c.end, y0: y - CDS, y1: y + CDS, fillcolor: color, line: { width: 0 } })
      }
      // An invisible line along the transcript carries its hover text.
      traces.push({
        type: 'scatter', mode: 'lines', x: [Math.max(start, interval.start), Math.min(end, interval.end)], y: [y, y],
        line: { color: 'rgba(0,0,0,0)', width: 8 }, showlegend: false, xaxis: xa, yaxis: ya,
        hovertemplate: `${tx.name} (${tx.id}), ${tx.strand} strand<extra></extra>`,
      })
      annotations.push({
        text: `${tx.name} ${tx.strand === '+' ? '→' : '←'}`, showarrow: false, xref: xa, yref: ya,
        x: Math.max(start, interval.start), y: y + CDS, xanchor: 'left', yanchor: 'bottom', font: { size: 10, color },
      })
    })
    layout[axisKey(row, 'y')] = {
      domain: domains[row - 1], anchor: xa, fixedrange: true, showticklabels: false, showgrid: false, zeroline: false,
      range: [-(nLanes - 1) * LANE - 0.6, 0.8],
    }
  }

  for (let row = 1; row <= rows; row++) {
    layout[axisKey(row, 'x')] = {
      anchor: axis(row, 'y'), showticklabels: row === rows, gridcolor: grid, linecolor: grid, zeroline: false,
      ...(row === 1 ? { range: [interval.start, interval.end], autorange: false } : { matches: 'x' }),
      ...(row === rows ? { title: { text: `${interval.chromosome} position`, standoff: 6 } } : {}),
    }
    if (row <= tracks.length) {
      layout[axisKey(row, 'y')] = { domain: domains[row - 1], anchor: axis(row, 'x'), fixedrange: true, gridcolor: grid, zerolinecolor: grid }
    }
    shapes.push({
      type: 'line', xref: axis(row, 'x'), yref: `${axis(row, 'y')} domain`, x0: variant.position, x1: variant.position, y0: 0, y1: 1,
      line: { dash: 'dash', color: fg, width: 1 },
    })
  }
  annotations.push({
    text: variant.label, showarrow: false, xref: 'x', yref: 'y domain', x: variant.position, y: 1,
    xanchor: 'left', yanchor: 'top', xshift: 4, font: { size: 10, color: fg },
  })

  return (
    <Plot
      data={traces}
      layout={layout}
      config={{ displaylogo: false, responsive: true, displayModeBar: false }}
      useResizeHandler
      style={{ width: '100%' }}
    />
  )
}
