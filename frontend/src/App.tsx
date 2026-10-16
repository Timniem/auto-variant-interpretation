import { useState, useRef, useEffect, useCallback } from "react";
import { Button } from "./ui/button";
import { ThemeToggle } from "./ThemeToggle";
import { AboutDialog } from "./About";
import { useTheme } from '@/theme';
import { Tabs, TabsList, TabsTrigger } from "./ui/tabs";
import { ArrowUp, FileUp, PanelLeftClose, PanelLeftOpen, Plus } from "lucide-react";
import { CasePanel, SettingsDialog } from "./Settings";
import { HistoryPanel, title as entryTitle } from "./History";
import { Dots } from "./Dots";
import { Dismissible } from "./Dismissible";
import { LongText, ScoreView, statusLine } from "./Results";
import { ToolboxView } from "./Toolbox";
import { VariantsView } from "./Variants";
import { api, MAX_VCF_VARIANTS, RULE_SETS, type HistoryEntry, type JobEvent, type NormalizedVariant, type RuleSet, type VariantResult } from "./api";

const RULE_SET_KEY = "interpreter-rule-set";

function storedRuleSet(): RuleSet {
  try {
    const v = localStorage.getItem(RULE_SET_KEY);
    if (RULE_SETS.some(([k]) => k === v)) return v as RuleSet;
  } catch { /* storage unavailable */ }
  return "clingen";
}

type Mode = 'scores' | 'toolbox' | 'variants';

const SIDEBAR_DEFAULT = 256;
const SIDEBAR_MIN = 200;
const SIDEBAR_MAX = 480;
// Dragging the edge further left than this collapses the sidebar
const COLLAPSE_THRESHOLD = 120;

const clamp = (n: number) => Math.min(SIDEBAR_MAX, Math.max(SIDEBAR_MIN, n));

export default function App() {
  const [variant, setVariant] = useState("");
  const { theme, setTheme } = useTheme();
  const [mode, setMode] = useState<Mode>('scores');
  const [isSidebarCollapsed, setIsSidebarCollapsed] = useState(false);
  const [sidebarWidth, setSidebarWidth] = useState(SIDEBAR_DEFAULT);
  const [isResizing, setIsResizing] = useState(false);
  const [build, setBuild] = useState("");
  const [ruleSet, setRuleSetState] = useState<RuleSet>(storedRuleSet);
  const setRuleSet = (v: RuleSet) => {
    setRuleSetState(v);
    try { localStorage.setItem(RULE_SET_KEY, v); } catch { /* storage unavailable */ }
  };
  const [history, setHistory] = useState<HistoryEntry[]>([]);
  const [events, setEvents] = useState<JobEvent[]>([]);
  const [results, setResults] = useState<VariantResult[]>([]);
  const [pending, setPending] = useState<NormalizedVariant[]>([]);
  const [running, setRunning] = useState(false);
  const [jobId, setJobId] = useState<string | null>(null);
  const [jobInput, setJobInput] = useState("");  // what the open job was started with
  const [starting, setStarting] = useState(false);
  const [selected, setSelected] = useState<string | null>(null);  // the VCF variant opened from the list
  const [error, setError] = useState("");
  const [dbVersion, setDbVersion] = useState(0);  // reloads the Variants tab when a job finishes or notes change
  const sidebarRef = useRef<HTMLElement>(null);
  const closeStreamRef = useRef<(() => void) | null>(null);
  const fileRef = useRef<HTMLInputElement>(null);

  useEffect(() => () => closeStreamRef.current?.(), []);

  const loadHistory = useCallback(() => {
    api.history().then(setHistory).catch(() => {});
  }, []);
  useEffect(loadHistory, [loadHistory]);
  // Jobs keep running on the server when another one is opened; refresh the history until they finish.
  const anyRunning = history.some((e) => e.status === 'running');
  useEffect(() => {
    if (!anyRunning) return;
    const t = window.setInterval(loadHistory, 2500);
    return () => window.clearInterval(t);
  }, [anyRunning, loadHistory]);

  // Handle window resize to collapse sidebar on small screens
  useEffect(() => {
    const handleResize = () => {
      if (window.innerWidth < 400) {
        setIsSidebarCollapsed(true);
      }
    };

    handleResize();
    window.addEventListener('resize', handleResize);
    return () => window.removeEventListener('resize', handleResize);
  }, []);

  // Drag-to-resize: listen on the document while a drag is in progress
  useEffect(() => {
    if (!isResizing) return;

    const handleMove = (e: PointerEvent) => {
      const left = sidebarRef.current?.getBoundingClientRect().left ?? 0;
      const next = e.clientX - left;
      if (next < COLLAPSE_THRESHOLD) {
        setIsSidebarCollapsed(true);
        setIsResizing(false);
        return;
      }
      setSidebarWidth(clamp(next));
    };
    const stop = () => setIsResizing(false);

    // Keep the resize cursor and stop text selection during the drag
    document.body.style.cursor = 'col-resize';
    document.body.style.userSelect = 'none';
    document.addEventListener('pointermove', handleMove);
    document.addEventListener('pointerup', stop);
    document.addEventListener('pointercancel', stop);
    return () => {
      document.body.style.cursor = '';
      document.body.style.userSelect = '';
      document.removeEventListener('pointermove', handleMove);
      document.removeEventListener('pointerup', stop);
      document.removeEventListener('pointercancel', stop);
    };
  }, [isResizing]);

  const toggleSidebar = useCallback(() => {
    setIsSidebarCollapsed((c) => !c);
  }, []);

  // Arrow keys resize when the handle is focused
  const handleResizeKey = (e: React.KeyboardEvent) => {
    const step = e.shiftKey ? 48 : 16;
    if (e.key === 'ArrowLeft') {
      e.preventDefault();
      setSidebarWidth((w) => clamp(w - step));
    } else if (e.key === 'ArrowRight') {
      e.preventDefault();
      setSidebarWidth((w) => clamp(w + step));
    } else if (e.key === 'Home') {
      e.preventDefault();
      setSidebarWidth(SIDEBAR_DEFAULT);
    }
  };

  const reset = () => {
    closeStreamRef.current?.();
    setEvents([]);
    setResults([]);
    setJobId(null);
    setSelected(null);
    setPending([]);
    setError("");
  };

  // A rerun replaces the variant's result; a first result is added.
  const upsertResult = (r: VariantResult) =>
    setResults((prev) => {
      const i = prev.findIndex((x) => x.variant.variant_id === r.variant.variant_id);
      return i < 0 ? [...prev, r] : prev.map((x, j) => (j === i ? r : x));
    });
  const rerunFailed = async (variantId: string, skills?: string[]) => {
    if (!jobId) return;
    const out = await api.rerunFailed(jobId, variantId, skills);
    upsertResult(out.result);
  };

  // Follow a job's event stream. A finished or saved job replays all its events
  // from the start, so reopening one from the history shows it exactly as it ran.
  const follow = (job_id: string) => {
    setJobId(job_id);
    setRunning(true);
    closeStreamRef.current = api.watchJob(
      job_id,
      (event) => {
        setEvents((prev) => [...prev, event]);
        if (event.type === "normalized") {
          setPending((prev) => [...prev, ...(event.variants as NormalizedVariant[])]);
        } else if (event.type === "variant_result" || event.type === "variant_rescored") {
          upsertResult(event.result as VariantResult);
        }
      },
      () => {
        setRunning(false);
        loadHistory();
        setDbVersion((n) => n + 1);
      },
    );
  };

  // Starting a job only stops following the open one; that one keeps running on the server.
  const startJob = async (input: string, create: () => Promise<{ job_id: string }>) => {
    reset();
    setJobInput(input);
    setRunning(true);
    setStarting(true);
    try {
      const { job_id } = await create();
      follow(job_id);
      loadHistory();
    } catch (e) {
      setError((e as Error).message);
      setRunning(false);
    } finally {
      setStarting(false);
    }
  };

  const cancelJob = async (id: string) => {
    setHistory((prev) => prev.map((e) => (e.id === id ? { ...e, status: 'cancelled' } : e)));
    try {
      await api.cancelJob(id);
    } catch (e) {
      setError((e as Error).message);
    }
    loadHistory();
  };

  const openSaved = (entry: HistoryEntry) => {
    if (entry.id === jobId) return;
    reset();
    setVariant(entry.input ?? "");
    setJobInput(entry.input ?? "");
    follow(entry.id);
    if (window.innerWidth < 640) setIsSidebarCollapsed(true);
  };

  // Variant database: open a stored variant (no service called), rerun stored variants, and a curator's edits.
  const openStored = async (variantId: string) => {
    setMode('scores');
    await startJob(variantId, () => api.openVariant(variantId));
  };
  const rerunStored = async (variantIds: string[]) => {
    setMode('scores');
    setVariant("");
    await startJob(variantIds.length === 1 ? variantIds[0] : `Rerun of ${variantIds.length} variants`, () => api.rerunVariants(variantIds));
  };
  const curated = (r: VariantResult) => {
    upsertResult(r);
    loadHistory();
    setDbVersion((n) => n + 1);
  };

  const deleteSaved = async (entry: HistoryEntry) => {
    if (entry.status === 'running') return cancelJob(entry.id);
    setHistory((prev) => prev.filter((e) => e.id !== entry.id));
    try {
      await api.deleteHistory(entry.id);
    } catch {
      loadHistory();
    }
  };

  // The open job's own input cannot be started again while it runs; anything else can,
  // and the open job carries on in the background.
  const sameAsRunning = running && variant.trim() === jobInput.trim();
  const canRun = !!variant.trim() && !starting && !sameAsRunning;
  const handleRun = () => {
    if (!canRun) return;
    startJob(variant.trim(), () => api.createJob(variant.trim(), build));
  };
  const handleVcf = (file: File | undefined) => {
    if (!file || starting) return;
    setVariant("");
    startJob(file.name, () => api.createVcfJob(file, build));
  };
  // Back to an empty input for a new variant or VCF; a job that is still running carries on in the background.
  const newQuery = () => {
    setMode('scores');  // also from the Variants tab, where the input is not shown
    reset();
    setRunning(false);
    setVariant("");
    setJobInput("");
  };
  const background = history.filter((e) => e.status === 'running' && e.id !== jobId);

  // While a job is open the input is hidden; "New" brings it back.
  const jobOpen = !!jobId || starting;
  const hasOutput = events.length > 0 || !!error;

  return (
    <div className="flex h-screen w-full">
      {/* Sidebar: the outer wrapper animates its width and clips;
          the inner panel matches the chosen width so nothing reflows or slides.
          The width transition is switched off while dragging so it tracks the pointer. */}
      <aside
        ref={sidebarRef}
        aria-hidden={isSidebarCollapsed}
        inert={isSidebarCollapsed ? true : undefined}
        style={{ width: isSidebarCollapsed ? 0 : sidebarWidth }}
        className={`relative bg-muted shrink-0 overflow-hidden ${
          isResizing ? '' : 'transition-[width] duration-300 ease-in-out'
        }`}
      >
        <div className="h-full flex flex-col" style={{ width: sidebarWidth }}>
          {/* Sidebar header: title + collapse button, aligned with the top bar */}
          <div className="flex items-center justify-between p-2 pl-4">
            <span className="font-medium">auto-variant-interpreter</span>
            <Button
              onClick={toggleSidebar}
              variant="ghost"
              size="icon"
              className="h-8 w-8"
              aria-label="Collapse sidebar"
              title="Collapse sidebar"
            >
              <PanelLeftClose className="h-4 w-4" />
            </Button>
          </div>

          <div className="px-2 pt-2">
            <Tabs value={mode} onValueChange={(v) => setMode(v as Mode)}>
              <TabsList id="mode" className="grid w-full grid-cols-3">
                <TabsTrigger value="scores">Score</TabsTrigger>
                <TabsTrigger value="toolbox">Toolbox</TabsTrigger>
                <TabsTrigger value="variants" title="Every stored variant, with filters, notes and reruns">Variants</TabsTrigger>
              </TabsList>
            </Tabs>
          </div>

          <div className="pt-4 flex-1 min-h-0 overflow-y-auto">
            <CasePanel build={build} setBuild={setBuild} ruleSet={ruleSet} setRuleSet={setRuleSet} />
            <div className="px-3 pt-5">
              <Button onClick={newQuery} size="sm" className="w-full gap-1 border bg-background text-foreground shadow-none hover:bg-secondary dark:bg-background dark:text-foreground dark:hover:bg-secondary"
                title="Interpret another variant or VCF (an open job is kept in the history)">
                <Plus className="h-4 w-4" /> New variant or VCF
              </Button>
            </div>
            <HistoryPanel entries={history} activeId={jobId} onOpen={openSaved} onDelete={deleteSaved} ruleSet={ruleSet} />
          </div>

          {/* Settings live in a popup so the sidebar stays about the case */}
          <div className="border-t border-accent p-3">
            <SettingsDialog />
          </div>
        </div>

        {/* Resize handle on the right edge */}
        <div
          role="separator"
          aria-orientation="vertical"
          aria-label="Resize sidebar"
          aria-valuemin={SIDEBAR_MIN}
          aria-valuemax={SIDEBAR_MAX}
          aria-valuenow={sidebarWidth}
          tabIndex={0}
          title="Drag to resize · double-click to reset"
          onPointerDown={(e) => {
            e.preventDefault();
            setIsResizing(true);
          }}
          onDoubleClick={() => setSidebarWidth(SIDEBAR_DEFAULT)}
          onKeyDown={handleResizeKey}
          className={`absolute top-0 right-0 h-full w-0.5 cursor-col-resize touch-none
            transition-colors hover:bg-border focus-visible:bg-accent focus-visible:outline-none ${
              isResizing ? 'bg-accent' : ''
            }`}
        />
      </aside>

      {/* Main content area */}
      <div className="flex-1 flex flex-col overflow-hidden">
        {/* Top bar: expand button always occupies its slot, it just fades in/out */}
        <div className="flex w-full justify-between items-center p-2">
          <Button
            onClick={toggleSidebar}
            variant="ghost"
            size="icon"
            className={`h-8 w-8 transition-opacity duration-200 ${
              isSidebarCollapsed
                ? 'opacity-100 delay-150'
                : 'opacity-0 pointer-events-none'
            }`}
            tabIndex={isSidebarCollapsed ? 0 : -1}
            aria-label="Expand sidebar"
            title="Expand sidebar"
          >
            <PanelLeftOpen className="h-4 w-4" />
          </Button>
          <div className="flex items-center gap-1">
            <AboutDialog />
            <ThemeToggle theme={theme} setTheme={setTheme} />
          </div>
        </div>

        {/* Content */}
        {mode === 'variants' && (
          <div className="flex-1 overflow-auto p-6">
            <div className="mx-auto w-full max-w-6xl">
              <VariantsView ruleSet={ruleSet} refreshKey={dbVersion} onOpen={openStored} onRerun={rerunStored} />
            </div>
          </div>
        )}
        <div className={`flex-1 p-6 overflow-auto flex-col ${mode === 'variants' ? 'hidden' : 'flex'} ${jobOpen ? '' : 'justify-center'}`}>
          {!jobOpen && <h2 className="text-xl font-semibold mb-4 text-center">Input Variant</h2>}

          {/* Centered input with buttons inside */}
          {!jobOpen && <div className="flex justify-center items-center">
            <div className="relative max-w-2xl w-full">
              <input
                value={variant}
                onChange={(e) => setVariant(e.target.value)}
                onKeyDown={(e) => {
                  if (e.key === "Enter") handleRun();
                }}
                aria-label="Variant"
                placeholder="17-43045712-G-A, NM_007294.4:c.68_69del, rs80357906 or a CNV: chr22:18912231-21465672 del"
                className="w-full rounded-lg bg-background border shadow-sm outline-none px-4 py-3 pr-20 transition-shadow focus-visible:ring-1 focus-visible:ring-ring"
              />
              {/* VCF upload: a ranked list of up to MAX_VCF_VARIANTS variants */}
              <input
                ref={fileRef}
                type="file"
                accept=".vcf,.vcf.gz,.gz,text/vcf"
                className="hidden"
                onChange={(e) => { handleVcf(e.target.files?.[0]); e.target.value = ""; }}
              />
              <Button
                onClick={() => fileRef.current?.click()}
                disabled={starting}
                className="absolute right-10 top-1/2 -translate-y-1/2 h-8 w-8 p-0"
                variant="ghost"
                size="icon"
                aria-label="Upload a VCF"
                title={`Upload a VCF (up to ${MAX_VCF_VARIANTS} variants)`}
              >
                <FileUp className="h-4 w-4" />
              </Button>
              {/* Run button (up arrow icon) */}
              <Button
                onClick={handleRun}
                disabled={!canRun}
                title={sameAsRunning ? 'This variant is being scored' : undefined}
                className="absolute right-2 top-1/2 -translate-y-1/2 h-8 w-8 p-0"
                variant="ghost"
                size="icon"
                aria-label="Run"
              >
                <ArrowUp className="h-4 w-4" />
              </Button>
            </div>
          </div>}

          {background.length > 0 && (
            <div className="mx-auto mt-3 w-full max-w-2xl space-y-1 rounded-lg border bg-muted/50 px-3 py-2 text-sm" role="status">
              {background.map((e) => (
                <div key={e.id} className="flex flex-wrap items-center gap-x-2">
                  <span className="min-w-0 truncate">
                    <span className="font-medium">{entryTitle(e)}</span>
                    <span className="text-muted-foreground"> is still scoring in the background<Dots /></span>
                  </span>
                  <span className="ml-auto flex gap-1">
                    <Button variant="ghost" size="sm" className="h-7 px-2" onClick={() => openSaved(e)}>Open</Button>
                    <Button variant="ghost" size="sm" className="h-7 px-2" onClick={() => cancelJob(e.id)}>Cancel</Button>
                  </span>
                </div>
              ))}
            </div>
          )}

          {hasOutput && (
            <div className={`mx-auto w-full max-w-3xl space-y-4 ${jobOpen ? '' : 'mt-4'}`}>
              {(error || statusLine(events, running)) && (
                <p className="flex flex-wrap items-center gap-x-2 text-sm text-muted-foreground" role="status">
                  {error ? <Dismissible key={error} className="text-destructive"><LongText text={error} /></Dismissible> : <span><LongText text={statusLine(events, running)} max={160} />{running && <Dots />}</span>}
                  {running && jobId && !error && (
                    <Button variant="ghost" size="sm" className="h-7 px-2"
                      onClick={() => cancelJob(jobId)}>
                      Cancel
                    </Button>
                  )}
                </p>
              )}
              {/* Both stay mounted so toolbox results survive switching tabs */}
              <div hidden={mode !== 'scores'}><ScoreView results={results} pending={pending} events={events} ruleSet={ruleSet} selected={selected} onSelect={setSelected} onRerun={rerunFailed} jobId={jobId}
                onRefresh={(id) => rerunStored([id])} onCurated={curated} /></div>
              <div hidden={mode !== 'toolbox'}><ToolboxView jobId={jobId} results={results} pending={pending} variantId={selected} onVariant={setSelected} /></div>
            </div>
          )}

        </div>
        <p className="w-full h-10 p-2 pb-1 text-xs text-center text-muted-foreground" title="Many of the services this app uses allow academic, non-commercial use only; see the info button">
              For academic, non-commercial use only.
        </p>
      </div>
    </div>
  );
}