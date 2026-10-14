import { Info } from 'lucide-react'
import { Button } from './ui/button'
import { Dialog, DialogContent, DialogDescription, DialogTitle, DialogTrigger } from './ui/dialog'

// Every outside service the backend calls: what it is asked, what it is used for. Keep in line with backend/skills.
type Service = { name: string; url: string; sent: string; used: string; note?: string }

const SERVICES: { group: string; items: Service[] }[] = [
  {
    group: 'Variant annotation and frequencies',
    items: [
      { name: 'Ensembl REST API (VEP, sequence, Compara)', url: 'https://rest.ensembl.org', sent: 'Genomic position and alleles; gene and protein IDs',
        used: 'Gene, transcript, HGVS, consequence and predictor scores (CADD, REVEL, SpliceAI, AlphaMissense); reference sequence; orthologues for conservation' },
      { name: 'gnomAD API', url: 'https://gnomad.broadinstitute.org', sent: 'Variant ID (position and alleles), gene or region',
        used: 'Population frequencies (PM2, BA1, BS1), gene constraint, structural variants and repeat loci' },
      { name: 'UCSC Genome Browser API', url: 'https://api.genome.ucsc.edu', sent: 'Genomic region', used: 'Reference sequence (fallback) and phyloP/phastCons conservation' },
      { name: 'AlphaGenome Atlas (Google DeepMind)', url: 'https://alphagenome.google', sent: 'Position and alleles (GRCh38 SNVs)', used: 'AlphaGenome AVI score and plots (needs your key)' },
    ],
  },
  {
    group: 'Classifications and literature',
    items: [
      { name: 'NCBI E-utilities (ClinVar, PubMed) and LitVar2', url: 'https://www.ncbi.nlm.nih.gov', sent: 'Position window, HGVS, rsIDs, gene symbol',
        used: 'ClinVar classifications (PS1/PM5 and the ClinVar call), the missense landscape, and papers about the variant' },
      { name: 'LOVD (Global Variome shared)', url: 'https://databases.lovd.nl/shared', sent: 'Gene symbol with the GRCh37 position or the c. description',
        used: 'Submitted entries and their variant effect (shown, not counted)' },
      { name: 'ClinGen', url: 'https://clinicalgenome.org', sent: 'Gene symbol; HGVS to the Allele Registry', used: 'Gene-disease validity, dosage sensitivity, allele IDs for MaveDB' },
      { name: 'Monarch Initiative', url: 'https://monarchinitiative.org', sent: 'HGNC gene ID', used: 'Gene-disease links (and OMIM links without the local OMIM files)' },
      { name: 'Gene2Phenotype (EMBL-EBI)', url: 'https://www.ebi.ac.uk/gene2phenotype', sent: 'Nothing about the variant (whole panel download)', used: 'Gene-disease mechanism' },
      { name: 'MaveDB', url: 'https://mavedb.org', sent: 'ClinGen allele ID', used: 'Functional assay scores (shown, not counted)' },
    ],
  },
  {
    group: 'Protein and structure',
    items: [
      { name: 'UniProt', url: 'https://www.uniprot.org', sent: 'UniProt accession', used: 'Domains and features, protein sequence (fallback)' },
      { name: 'AlphaFold DB (EMBL-EBI)', url: 'https://alphafold.ebi.ac.uk', sent: 'UniProt accession', used: 'Predicted structure and pLDDT at the residue' },
      { name: 'ESM Atlas (ESMFold)', url: 'https://esmatlas.com', sent: 'Protein sequence with the change', used: 'Folding the mutant protein (Toolbox)' },
      { name: 'Biohub ESM', url: 'https://biohub.ai', sent: 'Protein sequence with the change', used: 'ESM variant scores and features (needs your key)' },
    ],
  },
  {
    group: 'Tandem repeats',
    items: [
      { name: 'TRExplorer (Broad Institute)', url: 'https://trexplorer.broadinstitute.org', sent: 'Repeat region', used: 'Repeat catalogue and population lengths' },
      { name: 'STRchive (GitHub)', url: 'https://strchive.org', sent: 'Nothing about the variant (catalogue download)', used: 'Disease repeat loci and thresholds' },
    ],
  },
  {
    group: 'Literature summary',
    items: [
      { name: 'The language model set in Settings (Anthropic, OpenAI, or a local server)', url: '', sent: 'Gene, variant notation and paper abstracts',
        used: 'Reading the abstracts for case and segregation facts', note: 'A local model keeps this on your computer.' },
    ],
  },
]

export function AboutDialog() {
  return (
    <Dialog>
      <DialogTrigger asChild>
        <Button variant="ghost" size="icon" aria-label="About the data sources" title="About the data sources">
          <Info className="size-4" />
        </Button>
      </DialogTrigger>
      <DialogContent>
        <div className="border-b px-5 py-4 pr-12">
          <DialogTitle>Data sources and disclaimer</DialogTitle>
          <DialogDescription>Which outside services this app asks about your variants, and what for.</DialogDescription>
        </div>
        <div className="space-y-5 overflow-y-auto px-5 py-4 text-sm">
          <section role="note" className="rounded-md border border-amber-300 bg-amber-50 px-3 py-2 text-amber-950 dark:border-amber-800 dark:bg-amber-950/40 dark:text-amber-100">
            <p className="font-medium">Your variants are sent to these services</p>
            <p className="mt-1">
              To interpret a variant, the backend sends its position, alleles, HGVS description, gene, and for some tools the
              protein sequence to the public services below. Each service handles that data under its own terms and privacy
              policy. The authors of this app are not responsible for how these services store, use or share the data, nor for
              their availability or the correctness of what they return. Do not enter data you are not allowed to share with
              them, such as variants that could identify a patient, unless your institution permits it.
            </p>
            <p className="mt-1">
              <span className="font-medium">For academic, non-commercial use only.</span> Many of these services and data sets
              may be used free of charge for academic research only; commercial use needs a licence from each of them. Using this
              app does not give you any of those rights.
            </p>
            <p className="mt-1">
              This is a research prototype, not a medical device: results must be checked by a qualified person before any
              clinical use.
            </p>
          </section>
          <p className="text-muted-foreground">
            The app keeps to each service's terms of use: it names itself (with your contact e-mail from Settings) in every request,
            stays under each service's request rate, and reuses answers for a few hours instead of asking again. Population files
            (DECIPHER, DGV, CoLoRSdb, OMIM gene lists) are downloaded once and read locally; nothing is sent for those.
          </p>
          {SERVICES.map((g) => (
            <section key={g.group} className="space-y-2">
              <h3 className="font-medium">{g.group}</h3>
              <ul className="space-y-2">
                {g.items.map((s) => (
                  <li key={s.name} className="rounded-md border px-3 py-2">
                    <div className="font-medium">
                      {s.url ? <a href={s.url} target="_blank" rel="noreferrer" className="underline-offset-2 hover:underline">{s.name} ↗</a> : s.name}
                    </div>
                    <div className="mt-0.5 text-xs text-muted-foreground"><span className="font-medium text-foreground">Sent:</span> {s.sent}</div>
                    <div className="text-xs text-muted-foreground"><span className="font-medium text-foreground">Used for:</span> {s.used}</div>
                    {s.note && <div className="text-xs text-muted-foreground">{s.note}</div>}
                  </li>
                ))}
              </ul>
            </section>
          ))}
        </div>
      </DialogContent>
    </Dialog>
  )
}
