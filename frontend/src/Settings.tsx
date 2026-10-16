import { useEffect, useState } from 'react'
import { Settings as Cog } from 'lucide-react'
import { Button } from './ui/button'
import { Dialog, DialogContent, DialogDescription, DialogTitle, DialogTrigger } from './ui/dialog'
import { api, RULE_SETS, type LlmProfile, type LlmProvider, type LlmTest, type LogLevel, type RuleSet, type Settings, type Skill } from './api'
import { InfoTip } from './Explain'

const field = 'w-full rounded-xs bg-background border px-2 py-1.5 text-sm outline-none focus-visible:ring-1 focus-visible:ring-ring'
const label = 'block text-xs font-medium text-muted-foreground mb-1'

// Local OpenAI-compatible servers and their usual address; the base URL stays editable.
const LOCAL_SERVERS: [string, string][] = [
  ['Ollama', 'http://localhost:11434/v1'],
  ['LM Studio', 'http://localhost:1234/v1'],
  ['vLLM', 'http://localhost:8000/v1'],
  ['llama.cpp', 'http://localhost:8080/v1'],
]
const PROVIDERS: [LlmProvider, string][] = [['openai', 'OpenAI API'], ['local', 'Local LLM']]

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
  const [provider, setProvider] = useState<LlmProvider>('openai')
  const [profiles, setProfiles] = useState<Record<LlmProvider, LlmProfile> | null>(null)
  const [llmTest, setLlmTest] = useState<LlmTest | 'running' | null>(null)
  const [secretDrafts, setSecretDrafts] = useState<Record<string, string>>({})
  const [logLevel, setLogLevel] = useState<LogLevel>('INFO')
  const [contact, setContact] = useState('')
  const [cacheHours, setCacheHours] = useState(4)
  const [staleDays, setStaleDays] = useState(90)
  const [status, setStatus] = useState<string>('')

  const load = async () => {
    try {
      const [s, sk] = await Promise.all([api.settings(), api.skills()])
      setSettings(s)
      setSkills(sk)
      setProvider(s.llm_provider)
      setProfiles(s.llm_profiles)
      setLogLevel(s.log_level)
      setContact(s.contact_email ?? '')
      setCacheHours(s.http_cache_hours ?? 4)
      setStaleDays(s.stale_after_days ?? 90)
      setStatus('')
    } catch (e) {
      setStatus(`Backend not reachable: ${(e as Error).message}`)
    }
  }

  useEffect(() => {
    if (open) load()
  }, [open])

  const profile = profiles?.[provider] ?? null
  const editProfile = (change: Partial<LlmProfile>) => {
    setProfiles((p) => (p ? { ...p, [provider]: { ...p[provider], ...change } } : p))
    setLlmTest(null)
  }
  const pickProvider = (value: LlmProvider) => {
    setProvider(value)
    setLlmTest(null)
  }

  const testLlm = async () => {
    if (!profile) return
    setLlmTest('running')
    const key = profile.api_key_secret ? secretDrafts[profile.api_key_secret]?.trim() : ''
    try {
      setLlmTest(await api.testLlm({ provider, model: profile.model, base_url: profile.base_url, api_key: key || undefined }))
    } catch (e) {
      setLlmTest({ ok: false, error: (e as Error).message, models: [], reply: '' })
    }
  }

  const save = async () => {
    if (!profiles) return
    setStatus('Saving…')
    try {
      const secrets = Object.fromEntries(Object.entries(secretDrafts).filter(([, v]) => v.trim()))
      const llm_profiles = {
        openai: { model: profiles.openai.model },
        local: { model: profiles.local.model, base_url: profiles.local.base_url },
      }
      await api.saveSettings({ llm_provider: provider, llm_profiles, secrets, log_level: logLevel,
        contact_email: contact, http_cache_hours: Math.max(0, cacheHours),
        stale_after_days: Math.max(0, Math.round(staleDays)) })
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
              <h3 className="font-medium">
                Model
                <InfoTip label="About the model"
                  text="The model only writes the literature summary. The OpenAI API needs an API key; a local LLM runs on an OpenAI-compatible server on your computer (Ollama, LM Studio, vLLM, llama.cpp), so the abstracts stay there." />
              </h3>
              <div role="radiogroup" aria-label="LLM provider" className="grid grid-cols-2 gap-1">
                {PROVIDERS.map(([value, name]) => (
                  <button
                    key={value}
                    type="button"
                    role="radio"
                    aria-checked={provider === value}
                    disabled={!!settings?.llm_provider_env}
                    className={`rounded-xs border px-2 py-1.5 text-sm disabled:opacity-60 ${provider === value ? 'border-primary bg-accent font-medium' : 'hover:bg-accent'}`}
                    onClick={() => pickProvider(value)}
                  >
                    {name}
                  </button>
                ))}
              </div>
              {settings?.llm_provider_env && (
                <p className="text-xs text-muted-foreground">Set to {settings.llm_provider_env} by LLM_PROVIDER in the backend environment.</p>
              )}
              {provider === 'local' && (
                <div>
                  <label className={label} htmlFor="base-url">Server address (OpenAI-compatible, ends in /v1)</label>
                  <div className="mb-1 flex flex-wrap gap-1">
                    {LOCAL_SERVERS.map(([name, url]) => (
                      <button key={name} type="button"
                        className={`rounded-xs border px-2 py-0.5 text-xs hover:bg-accent ${profile.base_url === url ? 'bg-accent' : ''}`}
                        onClick={() => editProfile({ base_url: url })}>
                        {name}
                      </button>
                    ))}
                  </div>
                  <input id="base-url" className={field} placeholder="http://localhost:11434/v1" value={profile.base_url ?? ''}
                    onChange={(e) => editProfile({ base_url: e.target.value || null })} />
                </div>
              )}
              <div>
                <label className={label} htmlFor="model">
                  Model {provider === 'local' ? '(the name your server uses, e.g. gemma4:e4b)' : '(e.g. gpt-5, gpt-5-mini)'}
                </label>
                <input id="model" className={field} list="llm-models" value={profile.model}
                  onChange={(e) => editProfile({ model: e.target.value })} />
                <datalist id="llm-models">
                  {(llmTest && llmTest !== 'running' ? llmTest.models : []).map((m) => <option key={m} value={m} />)}
                </datalist>
              </div>
              {profile.api_key_secret && (provider === 'openai' ? secretInput(profile.api_key_secret) : (
                <details className="text-xs">
                  <summary className="cursor-pointer text-muted-foreground">API key (only if your server asks for one)</summary>
                  {secretInput(profile.api_key_secret)}
                </details>
              ))}
              <div className="flex flex-wrap items-center gap-2 pt-1">
                <Button variant="outline" size="sm" onClick={testLlm} disabled={llmTest === 'running'}>
                  {llmTest === 'running' ? 'Testing…' : 'Test connection'}
                </Button>
                {llmTest && llmTest !== 'running' && (
                  <span className={`text-xs ${llmTest.ok ? 'text-emerald-600 dark:text-emerald-400' : 'text-destructive'}`} role="status">
                    {llmTest.ok ? `Works: the model answered "${llmTest.reply || '(empty)'}"` : `Failed: ${llmTest.error}`}
                  </span>
                )}
              </div>
              {llmTest && llmTest !== 'running' && llmTest.models.length > 0 && (
                <p className="text-xs text-muted-foreground">
                  {llmTest.models.length} models on this server; pick one in the Model field.
                </p>
              )}
              {!llmTest && settings?.llm_provider === provider && settings.llm_status?.[provider] && (
                <p className="text-xs text-muted-foreground">Not ready yet: {settings.llm_status[provider]}</p>
              )}
            </section>
          )}

          {settings && (
            <section className="space-y-2">
              <h3 className="font-medium">
                Optional skills
                <InfoTip label="About optional skills"
                  text="Skills that work only after extra setup: a model, an API key, an extra Python package or a local data file. All other skills are always on." />
              </h3>
              <ul className="divide-y rounded-lg border">
                <li className="px-3 py-2" title="An LLM summarises the papers LitVar2 links to the variant, using the model set above.">
                  <div className="flex items-center gap-2">
                    <span className={`h-2 w-2 shrink-0 rounded-[1px] ${llmProblem ? 'bg-zinc-400' : 'bg-emerald-500'}`} aria-hidden />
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
          <Button variant="outline" size="sm" onClick={save} disabled={!profiles}>Save settings</Button>
          <span className="text-xs text-muted-foreground" role="status">{status}</span>
        </div>
      </DialogContent>
    </Dialog>
  )
}
