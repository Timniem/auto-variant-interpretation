import { clsx, type ClassValue } from 'clsx'
import { twMerge } from 'tailwind-merge'

export function cn(...inputs: ClassValue[]) {
  return twMerge(clsx(inputs))
}

// Long alleles (e.g. a 1.5 kb deletion) shortened in the middle for display:
// GRCh38-17-43044293-GGTGG…CCAATT-G -> GRCh38-17-43044293-GGT...ATT-G. Only for display; the API keeps the full allele.
// Protein HGVS the same way: runs of more than 4 three-letter amino acids keep the first and last two,
// p.Gly12_Ala13insProGlnArgSerLeuValTrp -> p.Gly12_Ala13insProGln...ValTrp.
const LONG_SEQ = /[ACGTN]{11,}/gi
const LONG_PROTEIN = /(?:(?:Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val|Sec|Pyl|Ter|Xaa)){5,}/g
export function shortSeq(text: string, keep = 3): string {
  return text
    .replace(LONG_SEQ, (s) => `${s.slice(0, keep)}...${s.slice(-keep)}`)
    .replace(LONG_PROTEIN, (s) => `${s.slice(0, 6)}...${s.slice(-6)}`)
}

// Dates and times are always written in English (e.g. "14 Oct 2026, 09:26"), whatever the browser's or system's language.
export const DATE_LOCALE = 'en-GB'
