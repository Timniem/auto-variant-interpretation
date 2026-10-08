import { clsx, type ClassValue } from 'clsx'
import { twMerge } from 'tailwind-merge'

export function cn(...inputs: ClassValue[]) {
  return twMerge(clsx(inputs))
}

// Long alleles (e.g. a 1.5 kb deletion) shortened in the middle for display:
// GRCh38-17-43044293-GGTGG…CCAATT-G -> GRCh38-17-43044293-GGT...ATT-G. Only for display; the API keeps the full allele.
const LONG_SEQ = /[ACGTN]{11,}/gi
export function shortSeq(text: string, keep = 3): string {
  return text.replace(LONG_SEQ, (s) => `${s.slice(0, keep)}...${s.slice(-keep)}`)
}
