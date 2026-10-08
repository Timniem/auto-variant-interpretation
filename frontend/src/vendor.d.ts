// Type shims for the Plotly packages, which ship no TypeScript definitions.

declare module 'react-plotly.js/factory' {
  import type { ComponentType, CSSProperties } from 'react'

  export interface PlotParams {
    data?: unknown[]
    layout?: Record<string, unknown>
    config?: Record<string, unknown>
    style?: CSSProperties
    className?: string
    useResizeHandler?: boolean
  }

  const createPlotlyComponent: (plotly: unknown) => ComponentType<PlotParams>
  export default createPlotlyComponent
}

declare module 'plotly.js-dist-min' {
  const Plotly: unknown
  export default Plotly
}
