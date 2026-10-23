// Collapsible cards and sections, with a "Collapse all / Expand all" control per view.
// Everything starts expanded; the control sets every card in its view at once,
// after which each card can still be toggled on its own.
import { createContext, useContext, useEffect, useState, type ReactNode } from 'react'
import { ChevronDown, ChevronsDownUp, ChevronsUpDown } from 'lucide-react'

type All = { open: boolean; version: number }
const AllContext = createContext<All>({ open: true, version: 0 })

// `leading` sits at the left of the control row (e.g. Share analysis).
export function CollapseGroup({ children, label, leading }: { children: ReactNode; label: string; leading?: ReactNode }) {
  const [all, setAll] = useState<All>({ open: true, version: 0 })
  const set = (open: boolean) => setAll((a) => ({ open, version: a.version + 1 }))
  return (
    <AllContext.Provider value={all}>
      <div className="flex items-center gap-1">
        {leading}
        <button type="button" onClick={() => set(false)} className={`ml-auto ${BAR}`} aria-label={`Collapse all ${label}`}>
          <ChevronsDownUp className="h-3.5 w-3.5" aria-hidden /> Collapse all
        </button>
        <button type="button" onClick={() => set(true)} className={BAR} aria-label={`Expand all ${label}`}>
          <ChevronsUpDown className="h-3.5 w-3.5" aria-hidden /> Expand all
        </button>
      </div>
      {children}
    </AllContext.Provider>
  )
}

const BAR = 'inline-flex items-center gap-1 rounded-xs px-2 py-1 text-xs text-muted-foreground outline-none hover:bg-accent hover:text-foreground focus-visible:bg-accent'

// Open state that follows the group's "Collapse all / Expand all".
export function useCollapsed(): [boolean, (open: boolean) => void] {
  const all = useContext(AllContext)
  const [open, setOpen] = useState(all.open)
  useEffect(() => setOpen(all.open), [all.version, all.open])
  return [open, setOpen]
}

export function Chevron({ open }: { open: boolean }) {
  return <ChevronDown className={`h-4 w-4 shrink-0 text-muted-foreground transition-transform ${open ? '' : '-rotate-90'}`} aria-hidden />
}

// A titled section whose body collapses.
export function CollapsibleSection({ title, children }: { title: ReactNode; children: ReactNode }) {
  const [open, setOpen] = useCollapsed()
  return (
    <div className="space-y-2">
      <button type="button" onClick={() => setOpen(!open)} aria-expanded={open}
        className="flex w-full items-center gap-1.5 rounded-xs text-left text-sm font-medium outline-none focus-visible:ring-2 focus-visible:ring-ring">
        <Chevron open={open} />
        {title}
      </button>
      {open && children}
    </div>
  )
}
