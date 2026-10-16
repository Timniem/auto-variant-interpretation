import type { ReactNode } from 'react'

// Small Markdown renderer for model output: headings, paragraphs, bullet and
// numbered lists, **bold**, *italic*, `code` and [links](url). Builds React
// elements only (no raw HTML), so model text cannot inject markup.

const INLINE = /(\*\*[^*]+\*\*|__[^_]+__|\*[^*\s][^*]*\*|_[^_\s][^_]*_|`[^`]+`|\[[^\]]+\]\([^)\s]+\))/g

function inline(text: string, keyBase: string): ReactNode[] {
  return text.split(INLINE).filter(Boolean).map((part, i) => {
    const key = `${keyBase}-${i}`
    if (/^(\*\*|__)/.test(part) && part.length > 4) return <strong key={key}>{inline(part.slice(2, -2), key)}</strong>
    if (part.startsWith('`')) return <code key={key} className="rounded-xs bg-muted px-1 font-mono text-[0.9em]">{part.slice(1, -1)}</code>
    if (part.startsWith('[')) {
      const m = part.match(/^\[([^\]]+)\]\(([^)\s]+)\)$/)
      if (m && /^https?:\/\//.test(m[2])) {
        return <a key={key} href={m[2]} target="_blank" rel="noreferrer" className="underline">{m[1]}</a>
      }
      return part
    }
    if (/^[*_]/.test(part) && part.length > 2) return <em key={key}>{inline(part.slice(1, -1), key)}</em>
    return part
  })
}

type Block =
  | { kind: 'heading'; level: number; text: string }
  | { kind: 'list'; ordered: boolean; items: string[] }
  | { kind: 'para'; text: string }

function parse(source: string): Block[] {
  const blocks: Block[] = []
  let para: string[] = []
  const flush = () => {
    if (para.length) blocks.push({ kind: 'para', text: para.join(' ') })
    para = []
  }
  for (const raw of source.replace(/\r/g, '').split('\n')) {
    const line = raw.trim()
    const heading = line.match(/^(#{1,6})\s+(.*)$/)
    const bullet = line.match(/^[-*+]\s+(.*)$/)
    const numbered = line.match(/^\d+[.)]\s+(.*)$/)
    if (!line) {
      flush()
    } else if (heading) {
      flush()
      blocks.push({ kind: 'heading', level: heading[1].length, text: heading[2] })
    } else if (bullet || numbered) {
      flush()
      const ordered = !!numbered
      const last = blocks[blocks.length - 1]
      const text = (bullet ?? numbered)![1]
      if (last?.kind === 'list' && last.ordered === ordered) last.items.push(text)
      else blocks.push({ kind: 'list', ordered, items: [text] })
    } else {
      const last = blocks[blocks.length - 1]
      // A wrapped line right after a list item continues that item.
      if (!para.length && last?.kind === 'list' && /^\s{2,}/.test(raw)) last.items[last.items.length - 1] += ` ${line}`
      else para.push(line)
    }
  }
  flush()
  return blocks
}

export function Markdown({ text, className = '' }: { text: string; className?: string }) {
  return (
    <div className={`space-y-2 text-sm leading-relaxed ${className}`}>
      {parse(text).map((b, i) => {
        const key = `b${i}`
        if (b.kind === 'heading') {
          return <p key={key} className={b.level <= 2 ? 'font-semibold' : 'font-medium'}>{inline(b.text, key)}</p>
        }
        if (b.kind === 'list') {
          const items = b.items.map((it, j) => <li key={j}>{inline(it, `${key}-${j}`)}</li>)
          return b.ordered
            ? <ol key={key} className="list-decimal space-y-0.5 pl-5">{items}</ol>
            : <ul key={key} className="list-disc space-y-0.5 pl-5">{items}</ul>
        }
        return <p key={key}>{inline(b.text, key)}</p>
      })}
    </div>
  )
}
