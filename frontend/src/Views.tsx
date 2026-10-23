// Renders the `views` a Toolbox skill returns: tables, line charts, images, protein maps,
// HTML pages (py3Dmol structures) and genome tracks (Plotly, loaded on first use).
import { lazy, Suspense, useEffect, useMemo, useRef, useState } from 'react'
import type { Alignment, Bars, ProteinMap, View } from './api'
import { InfoTip, Term } from './Explain'
import { explain } from './glossary'
import { useIsDark } from './theme'

const GenomeTracksPlot = lazy(() => import('./GenomeTracks'))
const LollipopPlot = lazy(() => import('./Lollipop'))
const loading = <p className="text-xs text-muted-foreground">Loading plot…</p>

const SERIES_COLORS = ['#6b7280', '#f97316', '#2563eb', '#16a34a']
export function ViewBlock({ view }: { view: View }) {
  return (
    <figure className="space-y-2">
      <figcaption>
        <div className="text-sm font-medium">{view.title}<InfoTip text={axisHelp(view)} label={`About ${view.title}`} /></div>
        {view.caption && <div className="text-xs text-muted-foreground">{view.caption}</div>}
      </figcaption>
      {view.kind === 'table' && <TableView data={view.data} />}
      {view.kind === 'chart' && <ChartView data={view.data} />}
      {view.kind === 'image' && (
        <img src={`data:${view.data.mime};base64,${view.data.base64}`} alt={view.title} className="w-full rounded-xs border bg-white" />
      )}
      {view.kind === 'html' && <HtmlView data={view.data} title={view.title} />}
      {view.kind === 'track' && <ProteinMapView data={view.data} />}
      {view.kind === 'genome_tracks' && <Suspense fallback={loading}><GenomeTracksPlot data={view.data} /></Suspense>}
      {view.kind === 'lollipop' && <Suspense fallback={loading}><LollipopPlot data={view.data} /></Suspense>}
      {view.kind === 'bars' && <BarsView data={view.data} />}
      {view.kind === 'alignment' && <AlignmentView data={view.data} />}
    </figure>
  )
}

// What the y-axis of a chart means, when the glossary knows its label.
function axisHelp(view: View): string | undefined {
  if (view.kind !== 'chart' && view.kind !== 'bars') return undefined
  const label = view.data.y_label
  const text = explain(label)
  return text && `${label}: ${text}`
}

// Long text in a table cell (e.g. SAE feature descriptions) starts collapsed to two lines.
const LONG = 110

function LongText({ text }: { text: string }) {
  const [open, setOpen] = useState(false)
  return (
    <span className="block">
      <span className={open ? '' : 'line-clamp-2'}>{text}</span>
      <button type="button" onClick={() => setOpen((o) => !o)} className="mt-0.5 font-sans text-xs text-muted-foreground underline underline-offset-2 hover:text-foreground">
        {open ? 'Show less' : 'Show more'}
      </button>
    </span>
  )
}

function TableView({ data }: { data: Extract<View, { kind: 'table' }>['data'] }) {
  return (
    <div className="overflow-x-auto">
      <table className="w-full text-sm">
        <thead className="text-left text-xs text-muted-foreground">
          <tr>{data.columns.map((c) => <th key={c} className="py-1 pr-3 font-medium"><Term>{c}</Term></th>)}</tr>
        </thead>
        <tbody>
          {data.rows.map((row, i) => (
            <tr key={i} className="border-t">
              {row.map((cell, j) => (
                <td key={j} className={`py-1 pr-3 ${j === 0 ? '' : 'font-mono text-xs'}`}>
                  {j === 0 && typeof cell === 'string' ? <Term>{cell}</Term>
                    : typeof cell === 'string' && cell.length > LONG ? <LongText text={cell} /> : cell ?? '–'}
                </td>
              ))}
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  )
}

function ticks(min: number, max: number, n = 5): number[] {
  if (max === min) return [min]
  const step = (max - min) / (n - 1)
  return Array.from({ length: n }, (_, i) => min + i * step)
}

// Tick labels with as many decimals as the tick spacing needs.
const fmt = (v: number, step = 1) => v.toFixed(Math.abs(v) >= 100 || step >= 5 ? 0 : step >= 0.5 ? 1 : 2)

function ChartView({ data }: { data: Extract<View, { kind: 'chart' }>['data'] }) {
  const W = 640, H = 220, L = 44, R = 12, T = 10, B = 34
  const xs = data.series.flatMap((s) => s.x)
  const ys = data.series.flatMap((s) => s.y)
  if (!xs.length) return null
  const [x0, x1] = [Math.min(...xs), Math.max(...xs)]
  const [y0, y1] = [Math.min(...ys), Math.max(...ys)]
  const pad = (y1 - y0) * 0.08 || 1
  const [ylo, yhi] = data.y_range ?? [y0 - pad, y1 + pad]
  const ystep = (yhi - ylo) / 4
  const sx = (x: number) => L + ((x - x0) / (x1 - x0 || 1)) * (W - L - R)
  const sy = (y: number) => T + (1 - (y - ylo) / (yhi - ylo)) * (H - T - B)
  return (
    <div className="space-y-1">
      <svg viewBox={`0 0 ${W} ${H}`} className="w-full text-muted-foreground" role="img" aria-label={data.y_label}>
        {ticks(ylo, yhi).map((t) => (
          <g key={`y${t}`}>
            <line x1={L} x2={W - R} y1={sy(t)} y2={sy(t)} stroke="currentColor" strokeOpacity={0.12} />
            <text x={L - 6} y={sy(t) + 3} textAnchor="end" fontSize={10} fill="currentColor">{fmt(t, ystep)}</text>
          </g>
        ))}
        {ticks(x0, x1).map((t, i, all) => (
          <text key={`x${t}`} x={sx(t)} y={H - B + 14} fontSize={10} fill="currentColor"
            textAnchor={i === 0 ? 'start' : i === all.length - 1 ? 'end' : 'middle'}>{Math.round(t)}</text>
        ))}
        <text x={(L + W - R) / 2} y={H - 4} textAnchor="middle" fontSize={10} fill="currentColor">{data.x_label}</text>
        <text x={10} y={(T + H - B) / 2} textAnchor="middle" fontSize={10} fill="currentColor" transform={`rotate(-90 10 ${(T + H - B) / 2})`}>
          {data.y_label}
        </text>
        {data.mark_x !== undefined && (
          <line x1={sx(data.mark_x)} x2={sx(data.mark_x)} y1={T} y2={H - B} stroke="#a1a1aa" strokeDasharray="4 3" />
        )}
        {/* Drawn last-first so the first series (usually wildtype) stays visible where they overlap */}
        {data.series.map((s, i) => (
          <polyline key={s.name} fill="none" stroke={SERIES_COLORS[i % SERIES_COLORS.length]} strokeWidth={i === 0 ? 1.4 : 2.2}
            strokeDasharray={i === 0 && data.series.length > 1 ? '5 3' : undefined}
            points={s.x.map((x, j) => `${sx(x).toFixed(1)},${sy(s.y[j]).toFixed(1)}`).join(' ')} />
        )).reverse()}
      </svg>
      <Legend items={data.series.map((s, i) => [SERIES_COLORS[i % SERIES_COLORS.length], s.name])} />
    </div>
  )
}

function Legend({ items }: { items: (readonly [string, string])[] }) {
  return (
    <div className="flex flex-wrap gap-x-4 gap-y-1 text-xs text-muted-foreground">
      {items.map(([color, label]) => (
        <span key={label} className="inline-flex items-center gap-1.5">
          <span className="inline-block h-2.5 w-2.5 rounded-[1px]" style={{ background: color }} /> {label}
        </span>
      ))}
    </div>
  )
}

// A standalone page from the backend (e.g. a py3Dmol structure view), sandboxed:
// its scripts run, but it cannot reach this app.
// Background of the py3Dmol frame per theme (dark matches the card colour).
const FRAME_BG = { light: '#ffffff', dark: '#25292d' }

// Runs inside the sandboxed frame: paints the page and every py3Dmol viewer in the theme
// the app posts, and keeps retrying until the viewer (created once 3Dmol loads) exists.
const THEME_SCRIPT = `<script>(function(){
var bg=null;
function paint(){if(!bg)return false;var imp='important';document.documentElement.style.setProperty('background',bg,imp);
if(document.body)document.body.style.setProperty('background',bg,imp);var found=false;
for(var k in window){if(k.indexOf('viewer_')===0&&window[k]&&window[k].setBackgroundColor){
try{window[k].setBackgroundColor(bg);window[k].render();found=true}catch(e){}}}return found}
window.addEventListener('message',function(e){if(!e.data||!e.data.background)return;bg=e.data.background;
if(paint())return;var n=0,t=setInterval(function(){if(paint()||++n>50)clearInterval(t)},200)});
})();</script>`

// A standalone page from the backend (a py3Dmol structure), following the app theme.
// The theme is baked in for the first paint and posted on later changes, so turning
// the structure is kept when the theme switches.
function withTheme(html: string, background: string): string {
  const style = `<style>html,body{background:${background}!important}</style>`
  const head = html.indexOf('</head>')
  return head >= 0 ? html.slice(0, head) + style + THEME_SCRIPT + html.slice(head) : style + THEME_SCRIPT + html
}

function HtmlView({ data, title }: { data: Extract<View, { kind: 'html' }>['data']; title: string }) {
  const dark = useIsDark()
  const background = dark ? FRAME_BG.dark : FRAME_BG.light
  const frame = useRef<HTMLIFrameElement>(null)
  const first = useRef(background)
  const srcDoc = useMemo(() => withTheme(data.html, first.current), [data.html])
  const post = () => frame.current?.contentWindow?.postMessage({ background }, '*')
  useEffect(post, [background])
  return (
    <div className="space-y-2">
      <iframe
        ref={frame}
        title={title}
        srcDoc={srcDoc}
        sandbox="allow-scripts"
        onLoad={post}
        className="w-full rounded-xs border"
        style={{ height: data.height ?? 420, background }}
      />
      {data.legend && <Legend items={data.legend} />}
    </div>
  )
}

// Features along the protein, one row per track; hover a box for its name.
function ProteinMapView({ data }: { data: ProteinMap }) {
  const [hover, setHover] = useState<{ text: string; x: number; y: number } | null>(null)
  const W = 640, L = 64, R = 10, ROW = 20, TOP = 18
  const H = TOP + data.tracks.length * ROW + 22
  const sx = (r: number) => L + ((r - 1) / Math.max(1, data.length - 1)) * (W - L - R)
  const ticks = [1, ...[0.25, 0.5, 0.75].map((f) => Math.round(f * data.length)), data.length]
  return (
    <div className="relative" onMouseLeave={() => setHover(null)}>
    <svg viewBox={`0 0 ${W} ${H}`} className="w-full text-muted-foreground" role="img" aria-label="Protein feature map">
      {data.tracks.map((t, i) => {
        const y = TOP + i * ROW
        return (
          <g key={t.label}>
            <text x={0} y={y + 12} fontSize={10} fill="currentColor">{t.label}</text>
            <line x1={L} x2={W - R} y1={y + 8} y2={y + 8} stroke="currentColor" strokeOpacity={0.25} />
            {t.features.map((f, j) => (
              <rect key={j} x={sx(f.start)} y={y + 2} width={Math.max(4, sx(f.end) - sx(f.start))} height={12} rx={2}
                fill={f.color} fillOpacity={0.85} className="cursor-default hover:fill-opacity-100" stroke="transparent" strokeWidth={4}
                onMouseMove={(e) => {
                  const box = (e.currentTarget.ownerSVGElement?.parentElement as HTMLElement).getBoundingClientRect()
                  setHover({ text: `${t.label}: ${f.name} (${f.start === f.end ? f.start : `${f.start}-${f.end}`})`,
                             x: Math.min(box.width - 144, Math.max(144, e.clientX - box.left)), y: e.clientY - box.top })
                }}
                onClick={(e) => {
                  const box = (e.currentTarget.ownerSVGElement?.parentElement as HTMLElement).getBoundingClientRect()
                  setHover({ text: `${t.label}: ${f.name} (${f.start === f.end ? f.start : `${f.start}-${f.end}`})`,
                             x: Math.min(box.width - 144, Math.max(144, e.clientX - box.left)), y: e.clientY - box.top })
                }}
                onMouseLeave={() => setHover(null)} />
            ))}
          </g>
        )
      })}
      {ticks.map((t) => (
        <text key={t} x={sx(t)} y={H - 4} fontSize={10} textAnchor="middle" fill="currentColor">{t}</text>
      ))}
      {data.mark !== undefined && (
        <g>
          <line x1={sx(data.mark)} x2={sx(data.mark)} y1={TOP - 4} y2={H - 16} stroke="#a1a1aa" strokeWidth={1.5} />
          <text x={sx(data.mark)} y={TOP - 7} fontSize={10} textAnchor="middle" fill="#a1a1aa">{data.mark}</text>
        </g>
      )}
    </svg>
    {hover && (
      <div className="pointer-events-none absolute z-10 w-max max-w-[18rem] -translate-x-1/2 -translate-y-full rounded-xs border bg-popover px-2 py-1 text-xs text-popover-foreground shadow-md"
        style={{ left: hover.x, top: hover.y - 8 }}>
        {hover.text}
      </div>
    )}
    </div>
  )
}

// Vertical bars around zero (e.g. ESM LLR per amino acid): the variant in orange with its value above the
// bar, the wildtype (the reference, usually 0) in blue with a marker on the zero line; a legend says which is which.
const VARIANT = '#ea580c'
const WILDTYPE = '#2563eb'

function BarsView({ data }: { data: Bars }) {
  const W = 640, H = 240, L = 44, R = 10, T = 22, B = 26
  const values = [...data.items.map((i) => i.value), 0, ...(data.threshold !== undefined ? [data.threshold] : [])]
  const [lo, hi] = [Math.min(...values), Math.max(...values)]
  const pad = (hi - lo) * 0.06 || 1
  const sy = (v: number) => T + (1 - (v - (lo - pad)) / (hi - lo + 2 * pad)) * (H - T - B)
  const slot = (W - L - R) / Math.max(1, data.items.length)
  const role = (item: Bars['items'][number]) => item.role ?? (item.highlight ? 'variant' : undefined)
  const variant = data.items.find((i) => role(i) === 'variant')
  const wildtype = data.items.find((i) => role(i) === 'wildtype')
  return (
    <div>
      <svg viewBox={`0 0 ${W} ${H}`} className="w-full text-muted-foreground" role="img" aria-label={data.y_label}>
        {ticks(lo - pad, hi + pad).map((t) => (
          <g key={t}>
            <line x1={L} x2={W - R} y1={sy(t)} y2={sy(t)} stroke="currentColor" strokeOpacity={0.12} />
            <text x={L - 6} y={sy(t) + 3} textAnchor="end" fontSize={10} fill="currentColor">{fmt(t, (hi - lo) / 4)}</text>
          </g>
        ))}
        <line x1={L} x2={W - R} y1={sy(0)} y2={sy(0)} stroke="currentColor" strokeOpacity={0.5} />
        {data.items.map((item, i) => {
          const x = L + i * slot + slot * 0.15
          const cx = x + slot * 0.35
          const [y0, y1] = [sy(Math.max(0, item.value)), sy(Math.min(0, item.value))]
          const r = role(item)
          const color = r === 'variant' ? VARIANT : r === 'wildtype' ? WILDTYPE : '#94a3b8'
          return (
            <g key={item.label}>
              {r && <rect x={L + i * slot} y={T - 4} width={slot} height={H - T - B + 8} fill={color} fillOpacity={0.08} rx={2} />}
              <rect x={x} y={y0} width={slot * 0.7} height={Math.max(1, y1 - y0)} rx={1.5} fill={color}>
                <title>{`${item.label}${r ? ` (${r})` : ''}: ${item.value}`}</title>
              </rect>
              {r === 'wildtype' && Math.abs(y1 - y0) < 3 && (
                <circle cx={cx} cy={sy(0)} r={4} fill={WILDTYPE}><title>{`${item.label} (wildtype): ${item.value}`}</title></circle>
              )}
              {r === 'variant' && (
                <text x={cx} y={(item.value < 0 ? y1 + 12 : y0 - 4)} textAnchor="middle" fontSize={10} fontWeight={700} fill={VARIANT}>
                  {item.value.toFixed(2)}
                </text>
              )}
              <text x={cx} y={H - 8} textAnchor="middle" fontSize={r ? 13 : 11} fill={r ? color : 'currentColor'} fontWeight={r ? 700 : 400}>
                {item.label}
              </text>
            </g>
          )
        })}
        {data.threshold !== undefined && (
          <line x1={L} x2={W - R} y1={sy(data.threshold)} y2={sy(data.threshold)} stroke="#dc2626" strokeDasharray="5 3" />
        )}
        <text x={10} y={(T + H - B) / 2} textAnchor="middle" fontSize={10} fill="currentColor" transform={`rotate(-90 10 ${(T + H - B) / 2})`}>
          {data.y_label}
        </text>
      </svg>
      {(variant || wildtype) && (
        <div className="mt-1 flex flex-wrap gap-x-4 gap-y-1 text-xs text-muted-foreground">
          {variant && <span className="inline-flex items-center gap-1.5"><span className="h-2.5 w-2.5 rounded-[1px]" style={{ background: VARIANT }} />
            Variant {variant.label}: {variant.value.toFixed(2)}</span>}
          {wildtype && <span className="inline-flex items-center gap-1.5"><span className="h-2.5 w-2.5 rounded-[1px]" style={{ background: WILDTYPE }} />
            Wildtype {wildtype.label}: {wildtype.value.toFixed(2)}</span>}
          {data.threshold !== undefined && <span className="inline-flex items-center gap-1.5"><span className="h-0 w-4 border-t-2 border-dashed border-red-600" />
            Cut-off {data.threshold}</span>}
        </div>
      )}
    </div>
  )
}

// Residue colours by chemistry (Clustal-like).
const AA_CLASS: Record<string, string> = {
  ...Object.fromEntries([...'AVLIMFWC'].map((a) => [a, 'text-blue-600 dark:text-blue-400'])),
  ...Object.fromEntries([...'STNQ'].map((a) => [a, 'text-emerald-600 dark:text-emerald-400'])),
  ...Object.fromEntries([...'DE'].map((a) => [a, 'text-fuchsia-600 dark:text-fuchsia-400'])),
  ...Object.fromEntries([...'KRH'].map((a) => [a, 'text-red-600 dark:text-red-400'])),
  ...Object.fromEntries([...'GPY'].map((a) => [a, 'text-amber-600 dark:text-amber-400'])),
}

// A window of a protein alignment: human on top, other species below; residues that differ from human in bold.
function AlignmentView({ data }: { data: Alignment }) {
  // Show as many columns as fit the card, centred on the variant; when the window is
  // shorter than the card, the columns widen so the alignment still spans the full width.
  const seqCell = useRef<HTMLTableCellElement>(null)
  const [width, setWidth] = useState(490)
  useEffect(() => {
    if (!seqCell.current) return
    const ro = new ResizeObserver(([e]) => setWidth(e.contentRect.width))
    ro.observe(seqCell.current)
    return () => ro.disconnect()
  }, [])
  const [human, ...others] = data.rows
  const total = human.seq.length
  const markAt = data.mark - data.start
  const CELL = 13.2 // 1.1em at 12px
  const fit = Math.max(11, Math.floor(width / CELL))
  const from = Math.max(0, Math.min(markAt - Math.floor(fit / 2), total - fit))
  const to = Math.min(total, from + fit)
  const col = markAt - from
  const slice = (seq: string) => seq.slice(from, to)
  const ref = slice(human.seq)
  const grid = { gridTemplateColumns: `repeat(${to - from}, minmax(1.1em, 1fr))` }
  const cell = (aa: string, i: number, reference: boolean) => {
    const same = !reference && aa === ref[i]
    const atMark = i === col
    const isMutant = !reference && atMark && aa === data.mutant
    return (
      <span key={i}
        className={`text-center ${atMark ? 'bg-zinc-200 dark:bg-zinc-700' : ''} ${
          isMutant ? 'font-bold underline' : `${AA_CLASS[aa] ?? 'text-muted-foreground'} ${reference || same ? '' : 'font-bold'}`}`}>
        {aa}
      </span>
    )
  }
  return (
    <div className="overflow-x-auto">
      <table className="w-full font-mono text-xs leading-5">
        <tbody>
          <tr className="text-muted-foreground">
            <td className="w-px pr-3" />
            <td className="w-px pr-3" />
            <td ref={seqCell}>
              <div className="grid" style={grid}>
                {[...ref].map((_, i) => {
                  const n = data.start + from + i
                  return (
                    <span key={i} className={`text-center ${i === col ? 'font-bold bg-zinc-200 dark:bg-zinc-700' : ''}`}>
                      {i === col ? '▼' : n % 10 === 0 ? '|' : n % 5 === 0 ? '·' : ''}
                    </span>
                  )
                })}
              </div>
            </td>
          </tr>
          {[human, ...others].map((row, r) => (
            <tr key={row.name}>
              <td className="whitespace-nowrap pr-3 font-sans">{row.name}</td>
              <td className="pr-3 text-right text-muted-foreground">{r === 0 ? '' : `${row.identity}%`}</td>
              <td><div className="grid" style={grid}>{[...slice(row.seq)].map((aa, i) => cell(aa, i, r === 0))}</div></td>
            </tr>
          ))}
          <tr className="text-muted-foreground">
            <td className="pr-3" />
            <td className="pr-3" />
            <td>
              <div className="flex justify-between whitespace-nowrap">
                <span>{data.start + from}</span>
                <span>{data.start + to - 1}</span>
              </div>
            </td>
          </tr>
        </tbody>
      </table>
    </div>
  )
}
