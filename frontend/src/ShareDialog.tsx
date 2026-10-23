// Share an analysis with colleagues (backend services/share.py): one zip with every tool result, the Toolbox runs
// and the classes. They read it in a browser (index.html) or open it with "Open shared analysis", without running
// any tool again.
import { useState } from 'react'
import { Share2 } from 'lucide-react'
import { Button } from './ui/button'
import { Dialog, DialogContent, DialogDescription, DialogTitle } from './ui/dialog'
import { Dots } from './Dots'
import { api } from './api'

export function ShareDialog({ jobId, variants }: { jobId: string; variants: number }) {
  const [open, setOpen] = useState(false)
  const [notes, setNotes] = useState(false)  // never remembered: patient context only when asked for each time
  const [busy, setBusy] = useState(false)
  const [error, setError] = useState('')

  const run = async () => {
    setBusy(true)
    setError('')
    try {
      const { blob, name } = await api.shareJob(jobId, notes)
      const url = URL.createObjectURL(blob)
      const a = document.createElement('a')
      a.href = url
      a.download = name
      document.body.appendChild(a)
      a.click()
      a.remove()
      setTimeout(() => URL.revokeObjectURL(url), 1000)
      setOpen(false)
    } catch (e) {
      setError(`Export failed: ${(e as Error).message}`)
    } finally {
      setBusy(false)
    }
  }

  return (
    <Dialog open={open} onOpenChange={(o) => { setOpen(o); if (o) setNotes(false) }}>
      <Button variant="outline" size="sm" className="h-7 gap-1 px-2" onClick={() => setOpen(true)}
        title="Download this analysis with every tool result, so colleagues can see it without running the tools again">
        <Share2 className="h-3.5 w-3.5" /> Share analysis
      </Button>
      <DialogContent>
        <div className="border-b px-5 py-4 pr-12">
          <DialogTitle>Share analysis</DialogTitle>
          <DialogDescription>
            {variants === 1 ? 'The variant' : `All ${variants} variants`} with the class, criteria, papers, every scoring tool's result and the
            Toolbox analyses you ran, as one zip.
          </DialogDescription>
        </div>
        <div className="flex-1 space-y-4 overflow-y-auto px-5 py-4 text-sm">
          <ul className="list-disc space-y-1 pl-5 text-xs text-muted-foreground">
            <li>Colleagues open <span className="font-mono">index.html</span> in the zip to read the reports and tool results in a browser.</li>
            <li>In their own copy of the app, <span className="font-medium text-foreground">Open shared analysis</span> in the sidebar shows it
              exactly as here, Toolbox views included. No tool is run again and their variant database is not changed.</li>
            <li>The VCF's sample columns (genotypes) are never included.</li>
          </ul>
          <label className="flex items-start gap-2">
            <input type="checkbox" className="mt-1" checked={notes} onChange={(e) => setNotes(e.target.checked)} />
            <span>
              Include curator notes
              <span className="block text-xs text-orange-800 dark:text-orange-400">
                Comments, evidence notes, the reason for a manual class and the HPO terms. They can hold patient context; leave
                them out for files that leave the lab. Curator criteria and a manual class are counted either way.
              </span>
            </span>
          </label>
        </div>
        <div className="flex items-center gap-2 border-t px-5 py-3">
          <Button variant="outline" size="sm" className="gap-1" onClick={run} disabled={busy}>
            {busy ? <>Preparing<Dots /></> : <><Share2 className="h-3.5 w-3.5" /> Download zip</>}
          </Button>
          {error && <span className="text-xs text-destructive" role="alert">{error}</span>}
        </div>
      </DialogContent>
    </Dialog>
  )
}
