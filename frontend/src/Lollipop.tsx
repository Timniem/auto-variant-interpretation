// Variants along a protein as lollipops (ClinVar above the axis, gnomAD below), drawn with Plotly.
import { useState } from 'react'
import createPlotlyComponent from 'react-plotly.js/factory'
import Plotly from 'plotly.js-dist-min'
import { useIsDark } from './theme'
import type { Lollipop } from './api'

const Plot = createPlotlyComponent(Plotly)
const MARK = '#a1a1aa' // light grey
const DOMAIN = 0.35 // half-height of the domain bar on the axis
// Residues shown either side of the variant; 0 = the whole protein. The plot opens on the first.
const WINDOWS = [25, 50, 100, 0]

export default function LollipopPlot({ data }: { data: Lollipop }) {
  const dark = useIsDark()
  const [half, setHalf] = useState(data.mark !== undefined ? WINDOWS[0] : 0)
  const lo = half && data.mark !== undefined ? Math.max(0, data.mark - half) : 0
  const hi = half && data.mark !== undefined ? Math.min(data.length + 1, data.mark + half) : data.length + 1
  const inView = (p: { pos: number }) => p.pos >= lo && p.pos <= hi
  const fg = dark ? '#e2e8f0' : '#0f172a'
  const grid = dark ? 'rgba(148,163,184,0.2)' : 'rgba(100,116,139,0.2)'
  const traces: unknown[] = []
  const shapes: unknown[] = []
  const annotations: unknown[] = []

  for (const s of data.series) {
    const sign = s.side === 'up' ? 1 : -1
    const visible = s.visible ? true : 'legendonly'
    const stems = { x: [] as (number | null)[], y: [] as (number | null)[] }
    for (const p of s.points) {
      stems.x.push(p.pos, p.pos, null)
      stems.y.push(sign * DOMAIN, sign * (DOMAIN + p.height), null)
    }
    traces.push({
      type: 'scatter', mode: 'lines', ...stems, line: { color: s.color, width: 1 }, opacity: 0.6,
      legendgroup: s.name, showlegend: false, hoverinfo: 'skip', visible,
    })
    traces.push({
      type: 'scatter', mode: 'markers', name: s.name, legendgroup: s.name, visible,
      x: s.points.map((p) => p.pos), y: s.points.map((p) => sign * (DOMAIN + p.height)), text: s.points.map((p) => p.label),
      marker: { color: s.color, size: 7, line: { color: dark ? '#0b1220' : '#ffffff', width: 0.5 } },
      hovertemplate: '%{text}<extra></extra>',
    })
  }

  // The protein on the axis, with its domains.
  shapes.push({ type: 'rect', x0: 1, x1: data.length, y0: -DOMAIN / 3, y1: DOMAIN / 3, fillcolor: grid, line: { width: 0 } })
  for (const d of data.domains) {
    shapes.push({ type: 'rect', x0: d.start, x1: d.end, y0: -DOMAIN, y1: DOMAIN, fillcolor: d.color, opacity: 0.85, line: { width: 0 } })
    traces.push({
      type: 'scatter', mode: 'lines', x: [d.start, d.end], y: [0, 0], line: { color: 'rgba(0,0,0,0)', width: 12 },
      showlegend: false, hovertemplate: `${d.name} (${d.start}-${d.end})<extra></extra>`,
    })
    if (half && d.end >= lo && d.start <= hi) {  // zoomed in: name the domain on the bar
      annotations.push({ x: (Math.max(d.start, lo) + Math.min(d.end, hi)) / 2, y: 0, text: d.name, showarrow: false,
        font: { color: '#ffffff', size: 10 } })
    }
  }
  if (data.mark !== undefined) {
    const color = half ? fg : MARK
    shapes.push({ type: 'line', x0: data.mark, x1: data.mark, yref: 'paper', y0: 0, y1: 1, line: { color, width: 1.5, dash: 'dash' } })
    annotations.push({ x: data.mark, yref: 'paper', y: 1, text: String(data.mark), showarrow: false, yanchor: 'bottom', font: { color, size: 11 } })
  }

  const up = Math.max(1, ...data.series.filter((s) => s.side === 'up').flatMap((s) => s.points.filter(inView).map((p) => p.height)))
  const down = Math.max(0, ...data.series.filter((s) => s.side === 'down').flatMap((s) => s.points.filter(inView).map((p) => p.height)))
  // Up: review stars + 1. Down: 7 + log10(AF), so 1 = AF 1e-6 and 5 = AF 1e-2.
  const upTicks = [1, 2, 3, 4, 5].filter((t) => t <= up)
  const downTicks = [1, 3, 5].filter((t) => t <= down + 0.5)
  const layout = {
    height: 360,
    margin: { l: 60, r: 16, t: 24, b: 44 },
    paper_bgcolor: 'rgba(0,0,0,0)',
    plot_bgcolor: 'rgba(0,0,0,0)',
    font: { color: fg, size: 11 },
    hovermode: 'closest',
    legend: { orientation: 'h', x: 0, y: -0.18, yanchor: 'top' },
    uirevision: half,
    xaxis: { range: [lo, hi], title: { text: 'residue', standoff: 4 }, gridcolor: grid, zeroline: false },
    yaxis: {
      range: [-(down + DOMAIN + 0.6), up + DOMAIN + 0.6], fixedrange: true, gridcolor: grid, zeroline: false,
      tickvals: [...upTicks.map((t) => t + DOMAIN), ...downTicks.map((t) => -(t + DOMAIN))],
      ticktext: [...upTicks.map((t) => `${t - 1}★`), ...downTicks.map((t) => `AF 1e-${7 - t}`)],
    },
    shapes,
    annotations,
  }

  const btn = (on: boolean) =>
    `rounded-xs border px-2 py-0.5 text-xs ${on ? 'border-foreground bg-foreground text-background' : 'text-muted-foreground hover:text-foreground'}`
  return (
    <div>
      {data.mark !== undefined && (
        <div className="flex flex-wrap items-center gap-1.5" role="group" aria-label="Residues shown">
          <span className="mr-1 text-xs text-muted-foreground">Show</span>
          {WINDOWS.map((w) => (
            <button key={w} type="button" className={btn(half === w)} aria-pressed={half === w} onClick={() => setHalf(w)}>
              {w ? `±${w} residues` : `whole protein (${data.length})`}
            </button>
          ))}
        </div>
      )}
      <Plot data={traces} layout={layout} config={{ displaylogo: false, responsive: true, displayModeBar: false }}
        useResizeHandler style={{ width: '100%' }} />
    </div>
  )
}
