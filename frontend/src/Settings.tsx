import { useEffect, useState } from 'react'
import { Settings as Cog } from 'lucide-react'
import { Button } from './ui/button'
import { Dialog, DialogContent, DialogDescription, DialogTitle, DialogTrigger } from './ui/dialog'
import { api, RULE_SETS, type LlmProfile, type LogLevel, type RuleSet, type Settings, type Skill } from './api'
import { InfoTip } from './Explain'

const field = 'w-full rounded-md border bg-background px-2 py-1.5 text-sm outline-none focus-visible:ring-1 focus-visible:ring-ring'
const label = 'block text-xs font-medium text-muted-foreground mb-1'

// Quick presets for the default profile; every field stays editable.
const PRESETS: Record<string, Partial<LlmProfile>> = {
  Anthropic: { provider: 'anthropic', model: 'claude-opus-5-5', base_url: null, api_key_secret: 'ANTHROPIC_API_KEY' },
  OpenAI: { provider: 'openai', model: 'gpt-5', base_url: null, api_key_secret: 'OPENAI_API_KEY' },
  'Local (Ollama)': { provider: 'openai', model: 'gemma4:e4b', base_url: 'http://localhost:11434/v1', api_key_secret: null, json_mode: true },
}

// Per-run inputs, kept in the sidebar.
type CaseProps = { build: string; setBuild: (v: string) => void; ruleSet: RuleSet; setRuleSet: (v: RuleSet) => void }

export function CasePanel({ build, setBuild, ruleSet, setRuleSet }: CaseProps) {
  return (
    <section className="space-y-3 px-3 text-sm">
      <div>
        <label className={label} htmlFor="build">Input genome build</label>
        <select id="build" className={field} value={build} onChange={(e) => setBuild(e.target.value)}>
          <option value="">Auto (GRCh38 unless stated)</option>
          <option value="GRCh38">GRCh38</option>
          <option value="GRCh37">GRCh37 (lifted to GRCh38)</option>
        </select>
      </div>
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

// Model, skills and API keys, behind the cogwheel at the bottom of the sidebar.
export function SettingsDialog() {
  const [open, setOpen] = useState(false)
  const [settings, setSettings] = useState<Settings | null>(null)
  const [skills, setSkills] = useState<Skill[]>([])
  const [profile, setProfile] = useState<LlmProfile | null>(null)
  const [secretDrafts, setSecretDrafts] = useState<Record<string, string>>({})
  const [logLevel, setLogLevel] = useState<LogLevel>('INFO')
  const [contact, setContact] = useState('')
  const [cacheHours, setCacheHours] = useState(4)
  const [status, setStatus] = useState<string>('')

  const load = async () => {
    try {
      const [s, sk] = await Promise.all([api.settings(), api.skills()])
      setSettings(s)
      setSkills(sk)
      setProfile(s.llm_profiles.default)
      setLogLevel(s.log_level)
      setContact(s.contact_email ?? '')
      setCacheHours(s.http_cache_hours ?? 4)
      setStatus('')
    } catch (e) {
      setStatus(`Backend not reachable: ${(e as Error).message}`)
    }
  }

  useEffect(() => {
    if (open) load()
  }, [open])

  const save = async () => {
    if (!profile) return
    setStatus('Saving…')
    try {
      const secrets = Object.fromEntries(Object.entries(secretDrafts).filter(([, v]) => v.trim()))
      await api.saveSettings({ llm_profiles: { default: profile }, secrets, log_level: logLevel,
        contact_email: contact, http_cache_hours: Math.max(0, cacheHours) })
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
  const llmProblem = settings?.llm_status?.default ?? null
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
          <DialogDescription>Which model the agents use, and keys for skills. Keys are stored encrypted.</DialogDescription>
        </div>
        <div className="flex-1 overflow-y-auto px-5 py-4 space-y-5 text-sm">
          {profile && (
            <section className="space-y-2">
              <h3 className="font-medium">Model</h3>
              <div className="flex flex-wrap gap-1">
                {Object.entries(PRESETS).map(([name, preset]) => (
                  <button
                    key={name}
                    type="button"
                    className="rounded border px-2 py-0.5 text-xs hover:bg-accent"
                    onClick={() => setProfile((p) => (p ? { ...p, ...preset } : p))}
                  >
                    {name}
                  </button>
                ))}
              </div>
              <div>
                <label className={label} htmlFor="provider">API style</label>
                <select
                  id="provider"
                  className={field}
                  value={profile.provider}
                  onChange={(e) => setProfile({ ...profile, provider: e.target.value as LlmProfile['provider'] })}
                >
                  <option value="anthropic">Anthropic Messages</option>
                  <option value="openai">OpenAI-compatible (OpenAI, Ollama, vLLM…)</option>
                </select>
              </div>
              <div>
                <label className={label} htmlFor="model">Model</label>
                <input id="model" className={field} value={profile.model}
                  onChange={(e) => setProfile({ ...profile, model: e.target.value })} />
              </div>
              <div>
                <label className={label} htmlFor="base-url">Base URL (local servers)</label>
                <input id="base-url" className={field} placeholder="provider default" value={profile.base_url ?? ''}
                  onChange={(e) => setProfile({ ...profile, base_url: e.target.value || null })} />
              </div>
              {profile.api_key_secret && secretInput(profile.api_key_secret)}
            </section>
          )}

          {settings && (
            <section className="space-y-2">
              <h3 className="font-medium">
                Optional skills
                <InfoTip label="About optional skills"
                  text="Skills that work only after extra setup: a model, an API key, an extra Python package or a local data file. All other skills are always on." />
              </h3>
              <ul className="divide-y rounded-md border">
                <li className="px-3 py-2" title="An LLM summarises the papers LitVar2 links to the variant, using the model set above.">
                  <div className="flex items-center gap-2">
                    <span className={`h-2 w-2 shrink-0 rounded-full ${llmProblem ? 'bg-zinc-400' : 'bg-emerald-500'}`} aria-hidden />
                    <span className="text-xs">Literature summary (LLM)</span>
                    <span className={`ml-auto text-xs ${llmProblem ? 'text-muted-foreground' : 'text-emerald-600 dark:text-emerald-400'}`}>
                      {llmProblem ? 'Not active' : 'Active'}
                    </span>
                  </div>
                  {llmProblem && <p className="mt-1 pl-4 text-xs text-muted-foreground">Needs a working model above: {llmProblem}</p>}
                </li>
                {optional.map((s) => {
                  const active = s.available && s.missing_files.length === 0
                  return (
                    <li key={s.name} className="px-3 py-2" title={s.description}>
                      <div className="flex items-center gap-2">
                        <span className={`h-2 w-2 shrink-0 rounded-full ${active ? 'bg-emerald-500' : 'bg-zinc-400'}`} aria-hidden />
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
          <Button variant="outline" size="sm" onClick={save} disabled={!profile}>Save settings</Button>
          <span className="text-xs text-muted-foreground" role="status">{status}</span>
        </div>
      </DialogContent>
    </Dialog>
  )
}
