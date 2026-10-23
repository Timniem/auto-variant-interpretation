// Toolbox tab: heavier, on-demand analyses of the current variant (skills with toolbox = True).
import { useEffect, useState, type ReactNode } from 'react'
import { Loader2, Play } from 'lucide-react'
import { Button } from './ui/button'
import { ViewBlock } from './Views'
import { InfoTip } from './Explain'
import { TOOL_HELP } from './glossary'
import { Dismissible } from './Dismissible'
import { shortSeq } from './utils'
import { Chevron, CollapseGroup, useCollapsed } from './Collapsible'
import { api, type NormalizedVariant, type Skill, type SkillResult, type VariantResult } from './api'

// Short names and blurbs for people; a skill's own description is longer.
const TOOLS: Record<string, [string, string]> = {
  protein_change: ['Protein change', 'Biopython: how the residue and the sequence around it change (Grantham, BLOSUM62, size, charge, hydropathy).'],
  protein_structure: ['Folded protein', 'The AlphaFold model with the residue marked, and ESMFold folds of the region, wildtype vs mutant (ESMFold2 on Biohub when a key is set).'],
  alphagenome_plots: ['AlphaGenome tracks', 'Predicted RNA-seq and splice-site usage, REF vs ALT, in the tissue you pick.'],
  esm_variant_score: ['ESM variant score', 'How unlikely the ESM C protein language model (Biohub) finds the mutant residue, and all 19 substitutions here.'],
  esm_sae_features: ['ESM features (SAE)', ''],
  esm_inverse_folding: ['Inverse folding', 'Whether the AlphaFold backbone still fits the mutant: ESM3 scores the residue given the structure and redesigns the sequence for it.'],
  missense_landscape: ['Missense landscape', 'ClinVar and gnomAD missense along the protein, and what lies near this residue (PS1, PM5, PM1 context).'],
  conservation: ['Conservation', 'The residue across species from chimpanzee to yeast, conservation along the protein, and phyloP at the position.'],
  gene_context: ['Gene and disease', 'gnomAD constraint, ClinGen dosage and gene-disease validity, and Monarch diseases: is loss of function the mechanism?'],
  mavedb_functional: ['Functional assays', 'Lab-measured scores from MaveDB assays, with the calibrated normal or abnormal class (PS3/BS3).'],
  pvs1_helper: ['PVS1 helper', 'The ClinGen PVS1 decision tree for null variants: mechanism, NMD, how much protein is lost, suggested strength.'],
  uniprot_features: ['UniProt', ''],
}

const title = (name: string) => TOOLS[name]?.[0] ?? name.replace(/_/g, ' ').replace(/^./, (c) => c.toUpperCase())

type Run = { loading: boolean; result?: SkillResult; error?: string }

export function ToolboxView({ jobId, results, pending, variantId: shared, onVariant, share }: {
  jobId: string | null; results: VariantResult[]; pending: NormalizedVariant[]
  variantId?: string | null; onVariant?: (variantId: string) => void  // shared with the Score tab's open variant
  share?: ReactNode  // Share analysis button, left of Collapse all / Expand all
}) {
  const [skills, setSkills] = useState<Skill[]>([])
  const [loadError, setLoadError] = useState('')
  const [own, setOwn] = useState('')
  const variantId = shared ?? own
  const setVariantId = onVariant ?? setOwn
  const [args, setArgs] = useState<Record<string, Record<string, string>>>({})
  const [runs, setRuns] = useState<Record<string, Run>>({})

  // Only tools that can run: a missing key or package hides the tool until it is set up.
  useEffect(() => {
    const load = () =>
      api.skills().then((all) => setSkills(all.filter((s) => s.toolbox && s.available))).catch((e: Error) => setLoadError(e.message))
    load()
    window.addEventListener('skills-changed', load)
    return () => window.removeEventListener('skills-changed', load)
  }, [jobId])

  // A new job starts with a clean toolbox.
  useEffect(() => {
    setRuns({})
    setVariantId('')
  }, [jobId])

  const variants = results.length ? results.map((r) => r.variant) : pending
  const current = variants.find((v) => v.variant_id === variantId) ?? variants[0]
  const interpreted = !!current && results.some((r) => r.variant.variant_id === current.variant_id)

  // Results the job already holds (Toolbox runs, a scoring tool's result, a shared analysis) show without running
  // anything; a tool's latest run wins, with its arguments.
  useEffect(() => {
    if (!jobId || !current || !interpreted) return
    let live = true
    const vid = current.variant_id
    api.toolResults(jobId, vid).then((stored) => {
      if (!live || !stored.length) return
      setRuns((prev) => {
        const next = { ...prev }
        for (const s of stored) if (!next[`${vid}|${s.skill}`]?.loading) next[`${vid}|${s.skill}`] = { loading: false, result: s.result }
        return next
      })
      setArgs((prev) => {
        const next = { ...prev }
        for (const s of stored) if (Object.keys(s.args).length) next[s.skill] = { ...s.args }
        return next
      })
    }).catch(() => {})
    return () => { live = false }
  }, [jobId, current?.variant_id, interpreted])

  // Which tools fit this variant's effect (a missense tool does not fit a splice variant).
  const [fit, setFit] = useState<Record<string, string | null>>({})
  useEffect(() => {
    setFit({})
    if (!jobId || !current || !interpreted) return
    let live = true
    api.toolFit(jobId, current.variant_id).then((f) => live && setFit(f)).catch(() => {})
    return () => { live = false }
  }, [jobId, current?.variant_id, interpreted])

  if (loadError) return <p className="text-sm text-destructive">Could not load the toolbox: {loadError}</p>
  if (!jobId || !current) {
    return <p className="text-sm text-muted-foreground">Run a variant first; the toolbox analyses its result.</p>
  }

  const run = async (skill: Skill) => {
    const a = args[skill.name] ?? {}
    const key = `${current.variant_id}|${skill.name}`
    setRuns((prev) => ({ ...prev, [key]: { loading: true } }))
    try {
      const result = await api.runTool(jobId, skill.name, current.variant_id, a)
      setRuns((prev) => ({ ...prev, [key]: { loading: false, result } }))
    } catch (e) {
      setRuns((prev) => ({ ...prev, [key]: { loading: false, error: (e as Error).message } }))
    }
  }

  return (
    <div className="space-y-4">
      {variants.length > 1 && (
        <label className="flex items-center gap-2 text-sm">
          Variant
          <select
            value={current.variant_id}
            onChange={(e) => setVariantId(e.target.value)}
            className="rounded-xs border bg-background px-2 py-1 font-mono text-xs"
          >
            {variants.map((v) => <option key={v.variant_id} value={v.variant_id}>{shortSeq(v.build_variant_id)}</option>)}
          </select>
        </label>
      )}
      <CollapseGroup label="tools" leading={share}>
      {[...skills].sort((a, b) => Number(!!fit[a.name]) - Number(!!fit[b.name])).map((skill) => {
        const state = runs[`${current.variant_id}|${skill.name}`]
        const misfit = fit[skill.name]
        return (
          <ToolCard key={skill.name} name={skill.name} misfit={misfit ?? undefined} hasBody={!!(state?.result || state?.error)}
            description={TOOLS[skill.name]?.[1] ?? skill.description} controls={<>
                {Object.entries(skill.parameters.properties ?? {}).filter(([, p]) => p.enum).map(([param, p]) => (
                  <select
                    key={param}
                    aria-label={param.replace(/_/g, ' ')}
                    value={args[skill.name]?.[param] ?? p.enum![0]}
                    onChange={(e) => setArgs((prev) => ({ ...prev, [skill.name]: { ...prev[skill.name], [param]: e.target.value } }))}
                    className="rounded-xs border bg-background px-2 py-1 text-xs"
                  >
                    {p.enum!.map((v) => <option key={v} value={v}>{skill.labels[v] ?? v}</option>)}
                  </select>
                ))}
                <Button size="sm" onClick={() => run(skill)} disabled={!!misfit || state?.loading} className="gap-1.5">
                  {state?.loading ? <Loader2 className="h-3.5 w-3.5 animate-spin" /> : <Play className="h-3.5 w-3.5" />}
                  {state?.result ? 'Run again' : 'Run'}
                </Button>
            </>}>
            {state?.error && <Dismissible key={state.error} className="text-xs text-destructive">{state.error}</Dismissible>}
            {state?.result && !state.result.ok && (
              <Dismissible key={state.result.error ?? ''} className="text-xs text-destructive">{state.result.error}</Dismissible>
            )}
            {state?.result?.ok && state.result.evidence.map((ev, i) => (
              <div key={i} className="space-y-4 border-t pt-3">
                <p className="text-sm">{shortSeq(ev.summary)}</p>
                {(ev.views ?? []).map((view, j) => <ViewBlock key={j} view={view} />)}
                {ev.links.length > 0 && (
                  <div className="flex flex-wrap gap-3 text-xs">
                    {ev.links.map((l) => <a key={l} href={l} target="_blank" rel="noreferrer" className="underline text-muted-foreground">{new URL(l).hostname}</a>)}
                  </div>
                )}
              </div>
            ))}
          </ToolCard>
        )
      })}
      </CollapseGroup>
    </div>
  )
}

// One tool: header with its controls, and the result (or the reason it does not apply) below, which collapses.
function ToolCard({ name, description, misfit, hasBody, controls, children }: {
  name: string; description?: string; misfit?: string; hasBody: boolean; controls: ReactNode; children: ReactNode
}) {
  const [open, setOpen] = useCollapsed()
  return (
    <section className={`min-w-0 break-words rounded-lg border bg-card p-4 space-y-3 ${misfit ? 'opacity-60' : ''}`}
      aria-label={title(name)} aria-disabled={misfit ? true : undefined}>
      <div className="flex flex-col gap-3 sm:flex-row sm:items-start sm:justify-between">
        <div className="min-w-0 flex-1 space-y-1">
          <h3 className="flex items-center font-medium">
            <button type="button" onClick={() => setOpen(!open)} aria-expanded={open}
              aria-label={`${open ? 'Collapse' : 'Expand'} ${title(name)}`}
              className="-ml-1 mr-1 rounded-xs p-0.5 outline-none hover:bg-accent focus-visible:ring-2 focus-visible:ring-ring">
              <Chevron open={open} />
            </button>
            {title(name)}<InfoTip text={TOOL_HELP[name]} label={`About ${title(name)}`} />
            {!open && hasBody && <span className="ml-2 text-xs font-normal text-muted-foreground">result hidden</span>}
          </h3>
          {open && description && <p className="text-xs text-muted-foreground">{description}</p>}
        </div>
        <div className="flex shrink-0 items-center gap-2">{controls}</div>
      </div>
      {open && misfit && <p className="text-xs text-muted-foreground">{misfit}.</p>}
      {open && children}
    </section>
  )
}
