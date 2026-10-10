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
  const [status, setStatus] = useState<string>('')

  const load = async () => {
    try {
      const [s, sk] = await Promise.all([api.settings(), api.skills()])
      setSettings(s)
      setSkills(sk)
      setProfile(s.llm_profiles.default)
      setLogLevel(s.log_level)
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
      await api.saveSettings({ llm_profiles: { default: profile }, secrets, log_level: logLevel })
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

          <section className="space-y-2">
            <h3 className="font-medium">Skills</h3>
            <div className="grid gap-2 sm:grid-cols-2">
            {skills.map((s) => (
              <div key={s.name} className="rounded-md border p-2">
                <div className="flex items-center gap-2" title={s.description}>
                  <span
                    className={`h-2 w-2 shrink-0 rounded-full ${s.available ? 'bg-emerald-500' : 'bg-zinc-400'}`}
                    aria-label={s.available ? 'available' : 'not configured'}
                  />
                  <span className="font-mono text-xs">{s.name}</span>
                  {s.prefetchable && <span className="ml-auto text-[10px] text-muted-foreground">prefetch</span>}
                </div>
                <p className="mt-1 text-xs text-muted-foreground line-clamp-2">{s.description}</p>
                {s.missing_secrets.length > 0 && (
                  <p className="mt-1 text-xs">Needs {s.missing_secrets.join(', ')}</p>
                )}
                {s.missing_packages.length > 0 && (
                  <p className="mt-1 text-xs">
                    Needs <code className="font-mono">pip install -U {s.missing_packages.map((r) => `"${r}"`).join(' ')}</code>
                  </p>
                )}
              </div>
            ))}
            </div>
          </section>

          {skillSecrets.length > 0 && (
            <section className="space-y-1">
              <h3 className="font-medium">Skill keys</h3>
              {skillSecrets.map(secretInput)}
            </section>
          )}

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
              <p className="text-xs text-muted-foreground">Set to {settings.log_level_env} by AVI_LOG_LEVEL in the backend environment.</p>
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
