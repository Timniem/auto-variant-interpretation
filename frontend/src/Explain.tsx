// Tooltips: hover (or focus) on a desktop, tap on a phone. Built on Radix Popover
// rather than Tooltip so touch works too.
import { useRef, useState, type ReactNode } from 'react'
import * as Popover from '@radix-ui/react-popover'
import { Info } from 'lucide-react'
import { explain } from './glossary'

function Tip({ text, children, label }: { text: string; children: ReactNode; label: string }) {
  const [open, setOpen] = useState(false)
  const timer = useRef<number | undefined>(undefined)
  const hover = (next: boolean) => {
    window.clearTimeout(timer.current)
    timer.current = window.setTimeout(() => setOpen(next), next ? 150 : 100)
  }
  return (
    <Popover.Root open={open} onOpenChange={setOpen}>
      <Popover.Trigger asChild>
        <button type="button" aria-label={label} onPointerEnter={(e) => e.pointerType === 'mouse' && hover(true)}
          onPointerLeave={(e) => e.pointerType === 'mouse' && hover(false)} onClick={() => setOpen((o) => !o)}
          className="inline cursor-help rounded-sm text-left align-baseline outline-none">
          {children}
        </button>
      </Popover.Trigger>
      <Popover.Portal>
        <Popover.Content side="top" align="start" sideOffset={6} collisionPadding={12}
          onPointerEnter={() => hover(true)} onPointerLeave={() => hover(false)} onOpenAutoFocus={(e) => e.preventDefault()} onCloseAutoFocus={(e) => e.preventDefault()}
          className="z-50 max-w-[min(22rem,calc(100vw-2rem))] rounded-md border bg-popover px-3 py-2 text-xs font-normal leading-relaxed text-popover-foreground shadow-md">
          {text}
        </Popover.Content>
      </Popover.Portal>
    </Popover.Root>
  )
}

/** A small (i) after a heading that explains it. */
export function InfoTip({ text, label = 'What is this?', inherit = false }: { text?: string; label?: string; inherit?: boolean }) {
  if (!text) return null
  // `inherit`: take the surrounding text colour, lighter (for coloured badges).
  const tone = inherit ? 'text-current opacity-70 hover:opacity-100' : 'text-muted-foreground hover:text-foreground'
  return (
    <Tip text={text} label={label}>
      <Info className={`ml-1 inline h-3.5 w-3.5 -translate-y-px ${tone}`} aria-hidden />
    </Tip>
  )
}

/** A label with a dotted underline that explains itself, when the glossary knows it (or `help` is given). */
export function Term({ children, help }: { children: string; help?: string }) {
  const text = help ?? explain(children)
  if (!text) return <>{children}</>
  return (
    <Tip text={text} label={`${children}: explanation`}>
      <span className="underline decoration-dotted decoration-muted-foreground/60 underline-offset-2">{children}</span>
    </Tip>
  )
}
