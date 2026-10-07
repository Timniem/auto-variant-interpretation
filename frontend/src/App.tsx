import { useState, useRef, useEffect, useCallback } from "react";
import { Button } from "./ui/button";
import { ThemeToggle } from "./ThemeToggle";
import { useTheme } from '@/theme';
import { Tabs, TabsList, TabsTrigger } from "./ui/tabs";
import { ArrowUp, Plus, PanelLeftClose, PanelLeftOpen } from "lucide-react";

type Mode = 'scores' | 'tracks';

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
  const fileInputRef = useRef<HTMLInputElement>(null);
  const sidebarRef = useRef<HTMLElement>(null);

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

  const handleRun = () => {
    console.log("Running interpretation for:", variant);
  };

  const handleFileUpload = (e: React.ChangeEvent<HTMLInputElement>) => {
    const file = e.target.files?.[0];
    if (file) {
      console.log("Uploaded file:", file.name);
    }
  };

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
            <span className="font-medium">Settings</span>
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
              <TabsList id="mode" className="grid w-full grid-cols-2">
                <TabsTrigger value="scores">Score</TabsTrigger>
                <TabsTrigger value="tracks">Explain</TabsTrigger>
              </TabsList>
            </Tabs>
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
          <ThemeToggle theme={theme} setTheme={setTheme} />
        </div>

        {/* Content */}
        <div className="flex-1 p-6 overflow-auto flex flex-col justify-center">
          <h2 className="text-xl font-semibold mb-4 text-center">Input Variant</h2>

          {/* Centered input with buttons inside */}
          <div className="flex justify-center items-center">
            <div className="relative max-w-2xl w-full">
              <input
                value={variant}
                onChange={(e) => setVariant(e.target.value)}
                placeholder="Enter a variant or upload a VCF..."
                className="w-full rounded-lg bg-background border outline-none px-4 py-3 pr-20"
              />
              {/* File upload button (plus icon) */}
              <Button
                onClick={() => fileInputRef.current?.click()}
                className="absolute right-12 top-1/2 -translate-y-1/2 h-8 w-8 p-0"
                variant="ghost"
                size="icon"
                aria-label="Upload VCF"
              >
                <Plus className="h-4 w-4" />
              </Button>
              {/* Run button (up arrow icon) */}
              <Button
                onClick={handleRun}
                disabled={!variant.trim()}
                className="absolute right-2 top-1/2 -translate-y-1/2 h-8 w-8 p-0"
                variant="ghost"
                size="icon"
                aria-label="Run"
              >
                <ArrowUp className="h-4 w-4" />
              </Button>
            </div>
          </div>

          {/* Hidden file input */}
          <input
            type="file"
            ref={fileInputRef}
            onChange={handleFileUpload}
            accept=".vcf"
            className="hidden"
          />
        </div>
      </div>
    </div>
  );
}