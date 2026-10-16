// Looping dots for work in progress: . .. ... .. . (a static ellipsis with reduced motion).
import { useEffect, useState } from 'react'

const FRAMES = [' .', ' ..', ' ...', ' ..']

export function Dots() {
  const [i, setI] = useState(0)
  useEffect(() => {
    if (window.matchMedia?.('(prefers-reduced-motion: reduce)').matches) return
    const t = window.setInterval(() => setI((n) => (n + 1) % FRAMES.length), 350)
    return () => window.clearInterval(t)
  }, [])
  return <span aria-hidden className="inline-block w-[1.5em] text-left">{FRAMES[i]}</span>
}
