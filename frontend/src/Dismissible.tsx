// A warning or error the reader can close with an x (it comes back when the page is reloaded).
import { useState, type ReactNode } from 'react'
import { X } from 'lucide-react'

export function Dismissible({ children, className = '', role }: { children: ReactNode; className?: string; role?: string }) {
  const [closed, setClosed] = useState(false)
  if (closed) return null
  return (
    <div role={role} className={`relative pr-6 ${className}`}>
      {children}
      <button
        type="button"
        onClick={() => setClosed(true)}
        aria-label="Close"
        title="Close"
        className="absolute right-0.5 top-0.5 rounded-xs p-0.5 opacity-80 outline-none hover:opacity-100 focus-visible:opacity-100"
      >
        <X className="h-3.5 w-3.5" />
      </button>
    </div>
  )
}
