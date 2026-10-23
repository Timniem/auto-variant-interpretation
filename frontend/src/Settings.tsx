import { useEffect, useState } from 'react'
import { Settings as Cog } from 'lucide-react'
import { Button } from './ui/button'
import { Dialog, DialogContent, DialogDescription, DialogTitle, DialogTrigger } from './ui/dialog'
import { api, RULE_SETS, type LogLevel, type McModel, type RuleSet, type Settings, type Skill, type UnreachableService } from './api'
import { InfoTip } from './Explain'
import { refreshActiveModel } from './ModelScore'

const field = 'w-full rounded-xs bg-background border px-2 py-1.5 text-sm outline-none focus-visible:ring-1 focus-visible:ring-ring'
const label = 'block text-xs font-medium text-muted-foreground mb-1'

// The rule set, kept in the sidebar: it classifies the open results and the variant database alike.
type CaseProps = { ruleSet: RuleSet; setRuleSet: (v: RuleSet) => void }

export function CasePanel({ ruleSet, setRuleSet }: CaseProps) {
  return (
    <section className="space-y-3 px-3 text-sm">
      <div>
        <label className={label} htmlFor="rule-set">
          ACMG rule set
          <InfoTip
            label="About the rule sets"
            text={'ClinGen SVI, points: the ClinGen refinements (PM2 supporting, PVS1 decision tree, calibrated predictors, ' +
              'de novo points) classified with the Bayesian points scale (Tavtigian 2020), as GeneBe does. ' +
              'ClinGen SVI, ACMG 2015 combining: the same criteria, classified with the original combining rules (Table 5). ' +
              'ACMG/AMP 2015: the original strengths (PM2 moderate) and combining rules (Richards et al. 2015). ' +
              'Switching applies to all results, also earlier ones.'}
          />
        </label>
        <select id="rule-set" className={field} value={ruleSet} onChange={(e) => setRuleSet(e.target.value as RuleSet)}>
          {RULE_SETS.map(([value, name]) => <option key={value} value={value}>{name}</option>)}
        </select>
      </div>
    </section>
  )
}

const clock = (iso: string) => iso.slice(11, 16)

// Skills, API keys and public-service options, behind the cogwheel at the bottom of the sidebar.
// The default input genome build is kept in this browser and applies as soon as it is picked.
type SettingsProps = { build: string; setBuild: (v: string) => void }

export function SettingsDialog({ build, setBuild }: SettingsProps) {
  const [open, setOpen] = useState(false)
  const [settings, setSettings] = useState<Settings | null>(null)
  const [skills, setSkills] = useState<Skill[]>([])
  const [secretDrafts, setSecretDrafts] = useState<Record<string, string>>({})
  const [logLevel, setLogLevel] = useState<LogLevel>('INFO')
  const [contact, setContact] = useState('')
  const [cacheHours, setCacheHours] = useState(4)
  const [downMinutes, setDownMinutes] = useState(60)
  const [unreachable, setUnreachable] = useState<UnreachableService[]>([])
  const [staleDays, setStaleDays] = useState(90)
  const [models, setModels] = useState<McModel[]>([])
  const [scoringModel, setScoringModel] = useState('')
  const [status, setStatus] = useState<string>('')

  const load = async () => {
    try {
      const [s, sk, down, ms] = await Promise.all([api.settings(), api.skills(), api.unreachable(), api.mcModels().catch(() => [] as McModel[])])
      setModels(ms)
      setScoringModel(s.scoring_model?.id ?? '')
      setSettings(s)
      setSkills(sk)
      setLogLevel(s.log_level)
      setContact(s.contact_email ?? '')
      setCacheHours(s.http_cache_hours ?? 4)
      setDownMinutes(s.host_down_minutes ?? 60)
      setUnreachable(down)
      setStaleDays(s.stale_after_days ?? 90)
      setStatus('')
    } catch (e) {
      setStatus(`Backend not reachable: ${(e as Error).message}`)
    }
  }

  useEffect(() => {
    if (open) load()
  }, [open])

  const save = async () => {
    if (!settings) return
    setStatus('Saving…')
    try {
      const secrets = Object.fromEntries(Object.entries(secretDrafts).filter(([, v]) => v.trim()))
      await api.saveSettings({ secrets, log_level: logLevel,
        contact_email: contact, http_cache_hours: Math.max(0, cacheHours),
        host_down_minutes: Math.max(0, downMinutes),
        stale_after_days: Math.max(0, Math.round(staleDays)), scoring_model: scoringModel })
      refreshActiveModel()  // the Variants tab and variant cards score with the model chosen here
      setSecretDrafts({})
      window.dispatchEvent(new Event('skills-changed'))  // a new key can make Toolbox tools available
      await load()
      setStatus('Saved')
    } catch (e) {
      setStatus(`Not saved: ${(e as Error).message}`)
    }
  }

  const secretInput = (name: string) => (
    <div key={name} className="mt-1">
      <label className={label} htmlFor={`secret-${name}`}>
        {name} {settings?.secrets[name] ? '(set)' : '(not set)'}
      </label>
      <input
        id={`secret-${name}`}
        type="password"
        autoComplete="off"
        className={field}
        placeholder={settings?.secrets[name] ? '••••••• (leave empty to keep)' : 'paste key'}
        value={secretDrafts[name] ?? ''}
        onChange={(e) => setSecretDrafts((d) => ({ ...d, [name]: e.target.value }))}
      />
    </div>
  )

  const optional = skills.filter((s) => s.optional)
  const skillSecrets = [...new Set(skills.flatMap((s) => [...s.required_secrets, ...s.optional_secrets]))]

  return (
    <Dialog open={open} onOpenChange={setOpen}>
      <DialogTrigger asChild>
        <Button variant="ghost" size="sm" className="w-full justify-start gap-2" aria-label="Settings">
          <Cog className="h-4 w-4" /> Settings
        </Button>
      </DialogTrigger>
      <DialogContent>
        <div className="border-b px-5 py-4 pr-12">
          <DialogTitle>Settings</DialogTitle>
          <DialogDescription>Optional skills, their API keys and how public services are called. Keys are stored encrypted.</DialogDescription>
        </div>
        <div className="flex-1 overflow-y-auto px-5 py-4 space-y-5 text-sm">
          <section className="space-y-1">
            <h3 className="font-medium">Input</h3>
            <label className={label} htmlFor="build">Default genome build of typed variants and uploaded VCFs (kept in this browser, applies at once)</label>
            <select id="build" className={field} value={build} onChange={(e) => setBuild(e.target.value)}>
              <option value="">Auto (GRCh38 unless stated)</option>
              <option value="GRCh38">GRCh38</option>
              <option value="GRCh37">GRCh37 (lifted to GRCh38)</option>
            </select>
          </section>

          {settings && (
            <section className="space-y-2">
              <h3 className="font-medium">
                Optional skills
                <InfoTip label="About optional skills"
                  text="Skills that work only after extra setup: an API key, an extra Python package or a local data file. All other skills are always on." />
              </h3>
              <ul className="divide-y rounded-lg border">
                {optional.map((s) => {
                  const active = s.available && s.missing_files.length === 0
                  return (
                    <li key={s.name} className="px-3 py-2" title={s.description}>
                      <div className="flex items-center gap-2">
                        <span className={`h-2 w-2 shrink-0 rounded-[1px] ${active ? 'bg-emerald-500' : 'bg-zinc-400'}`} aria-hidden />
                        <span className="font-mono text-xs">{s.name}</span>
                        <span className={`ml-auto text-xs ${active ? 'text-emerald-600 dark:text-emerald-400' : 'text-muted-foreground'}`}>
                          {active ? 'Active' : 'Not active'}
                        </span>
                      </div>
                      {!active && (
                        <div className="mt-1 space-y-0.5 pl-4 text-xs text-muted-foreground">
                          {s.missing_secrets.length > 0 && <p>Needs {s.missing_secrets.join(', ')} (Skill keys below)</p>}
                          {s.missing_packages.length > 0 && (
                            <p>Needs <code className="font-mono">pip install -U {s.missing_packages.map((r) => `"${r}"`).join(' ')}</code></p>
                          )}
                          {s.missing_files.map((f) => <p key={f}>Needs {f}</p>)}
                        </div>
                      )}
                    </li>
                  )
                })}
              </ul>
            </section>
          )}

          {skillSecrets.length > 0 && (
            <section className="space-y-1">
              <h3 className="font-medium">Skill keys</h3>
              {skillSecrets.map(secretInput)}
            </section>
          )}

          <section className="space-y-1">
            <h3 className="font-medium">Public services</h3>
            <label className={label} htmlFor="contact-email">
              Contact e-mail, sent in the User-Agent so services such as LOVD, NCBI and Ensembl can reach you instead of blocking
            </label>
            <input id="contact-email" type="email" className={field} value={contact} placeholder="name@institute.org"
              onChange={(e) => setContact(e.target.value)} />
            <label className={label} htmlFor="cache-hours">Hours an answer is reused before asking the service again (0 turns it off)</label>
            <input id="cache-hours" type="number" min={0} step={1} className={field} value={cacheHours}
              onChange={(e) => setCacheHours(Number(e.target.value))} />
            <label className={label} htmlFor="down-minutes">
              Minutes a service that did not answer (no connection or a timeout) is skipped, so not every variant waits for it (0 turns it off)
            </label>
            <input id="down-minutes" type="number" min={0} step={5} className={field} value={downMinutes}
              onChange={(e) => setDownMinutes(Number(e.target.value))} />
            {unreachable.length > 0 && (
              <div className="space-y-1 pt-1">
                <div className={label}>Skipped now</div>
                {unreachable.map((d) => (
                  <div key={d.host} className="flex items-center gap-2 text-xs">
                    <span className="flex-1">
                      <span className="font-medium">{d.host}</span> did not answer at {clock(d.since)} ({d.reason}); retried after {clock(d.retry_after)}
                    </span>
                    <Button variant="outline" size="sm" onClick={async () => setUnreachable(await api.retryUnreachable(d.host))}>
                      Retry now
                    </Button>
                  </div>
                ))}
              </div>
            )}
          </section>

          <section className="space-y-1">
            <h3 className="font-medium">Variant database</h3>
            <label className={label} htmlFor="stale-after">
              Days after which a stored variant's annotations are marked out of date with an exclamation mark (0 turns it off)
            </label>
            <input id="stale-after" type="number" min={0} step={1} className={field} value={staleDays}
              onChange={(e) => setStaleDays(Number(e.target.value))} />
          </section>

          <section className="space-y-1">
            <h3 className="font-medium">
              Metaclassifier
              <InfoTip label="About the scoring model" text="The trained model that scores variants: the Model column of the Variants tab and of a VCF's list, and the Metaclassifier panel on each variant's card. Train and compare models in Variants › Metaclassifier. A model that is not saved yet is saved when chosen here, so it keeps scoring after a restart." />
            </h3>
            <label className={label} htmlFor="scoring-model">Model that scores variants</label>
            <select id="scoring-model" className={field} value={scoringModel} onChange={(e) => setScoringModel(e.target.value)}>
              <option value="">None: no scores</option>
              {models.map((m) => (
                <option key={m.id} value={m.id}>
                  {m.name} · ROC AUC {m.metrics.roc_auc != null ? m.metrics.roc_auc.toFixed(2) : '–'} · {m.variant_types?.join(', ') ?? 'all types'}{m.saved ? '' : ' · not saved yet'}
                </option>
              ))}
              {scoringModel && !models.some((m) => m.id === scoringModel) && <option value={scoringModel}>{settings?.scoring_model?.name ?? scoringModel}</option>}
            </select>
            {!models.length && <p className="text-xs text-muted-foreground">No model yet: train one in Variants › Metaclassifier.</p>}
          </section>

          <section className="space-y-1">
            <h3 className="font-medium">Request log</h3>
            <label className={label} htmlFor="log-level">
              Calls to outside services, written to the backend terminal and backend/logs/requests.log
            </label>
            <select id="log-level" className={field} value={logLevel} disabled={!!settings?.log_level_env}
              onChange={(e) => setLogLevel(e.target.value as LogLevel)}>
              <option value="DEBUG">Debug: every call and every retry attempt</option>
              <option value="INFO">Info: every call</option>
              <option value="WARNING">Warnings: failed or retried calls only</option>
              <option value="OFF">Off</option>
            </select>
            {settings?.log_level_env && (
              <p className="text-xs text-muted-foreground">Set to {settings.log_level_env} by VARIANT_INTERPRETER_LOG_LEVEL in the backend environment.</p>
            )}
          </section>


        </div>
        <div className="flex items-center gap-2 border-t px-5 py-3">
          <Button variant="outline" size="sm" onClick={save} disabled={!settings}>Save settings</Button>
          <span className="text-xs text-muted-foreground" role="status">{status}</span>
        </div>
      </DialogContent>
    </Dialog>
  )
}
