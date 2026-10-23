// Plain-language explanations behind the tooltips: what each tool does and how
// to read its numbers. `explain()` finds the entry for a label such as a score
// name, table header, chart axis or ACMG code.

// Toolbox tools, by skill name: what it shows and how to read it.
export const TOOL_HELP: Record<string, string> = {
  protein_change:
    'Compares the wildtype and mutant amino acid: Grantham distance and BLOSUM62 say how different they are, then size, ' +
    'charge, hydropathy and polarity. The second table shows how the 31 residues around it change as a whole (Biopython ' +
    'ProtParam). A big physicochemical jump hints at a disruptive change, but many such changes are harmless.',
  protein_structure:
    'Where the residue sits in the AlphaFold model, coloured by confidence (pLDDT). Then ESMFold folds about 100 residues ' +
    'around it twice, wildtype and mutant, and overlays them: a large RMSD or a drop in pLDDT suggests the change ' +
    'disturbs the local fold. Predicted structures are context, not ACMG evidence.',
  alphagenome_plots:
    'AlphaGenome predicts RNA-seq coverage and splice-site usage for the reference (REF) and alternative (ALT) sequence in ' +
    'the chosen tissue. Where the red ALT track departs from the grey REF track, the model expects the variant to change ' +
    'expression or splicing there.',
  esm_variant_score:
    'ESM C is a protein language model trained on millions of natural proteins. With the residue hidden, it gives the ' +
    'probability of each amino acid there. The LLR compares the mutant with the wildtype: around 0 means equally ' +
    'plausible, strongly negative means the mutant looks unnatural in this context. The bars show all 19 possible ' +
    'substitutions, so you can see whether this position tolerates change at all.',
  esm_sae_features:
    'A sparse autoencoder splits ESM C’s internal representation of each residue into thousands of features that tend ' +
    'to mean one thing (a motif, binding site, helix, protein family). This lists the features active at the residue and ' +
    'which the mutation removes, adds or weakens. Descriptions are generated automatically, so treat them as hypotheses.',
  esm_inverse_folding:
    'Inverse folding asks which sequence fits a given 3D backbone. ESM3 scores the residue knowing the AlphaFold ' +
    'structure around it, and compares that with sequence alone: if the structure makes the mutant much less likely, the ' +
    'fold constrains this position. It also designs new sequences for the backbone; if they keep the wildtype residue, ' +
    'the structure "wants" it. Unreliable where AlphaFold confidence is low.',
  missense_landscape:
    'Every missense variant of the gene in ClinVar (above the axis, height = review stars) and gnomAD (below, height = ' +
    'allele frequency) along the protein, with domains on the axis. Clusters of pathogenic variants near this residue ' +
    'and an absence of common gnomAD variants suggest a functionally important region.',
  conservation:
    'How the residue has changed across evolution. The alignment shows the same stretch in other species (bold = ' +
    'differs from human). A residue unchanged from human to fish or yeast is probably important; if the mutant residue occurs ' +
    'naturally in another species, that argues for a benign change. phyloP and phastCons measure DNA conservation.',
  gene_context:
    'The gene behind the variant. gnomAD constraint says how much the gene tolerates damaging variants in healthy ' +
    'people (LOEUF, pLI, missense Z). ClinGen says whether one broken copy causes disease (haploinsufficiency) and how ' +
    'well each gene-disease link is proven; Monarch adds diseases from other sources. Together they tell whether loss ' +
    'of function is the disease mechanism and which inheritance to expect.',
  mavedb_functional:
    'Lab measurements from multiplexed assays (deep mutational scans, saturation genome editing) in MaveDB. Each assay ' +
    'scores thousands of variants; where it has been calibrated against known pathogenic and benign variants, the score ' +
    'falls in a functionally normal or abnormal range that supports BS3 or PS3 at the stated strength. A match on the ' +
    'same amino-acid change by another nucleotide change is shown for context only.',
  pvs1_helper:
    'Walks the ClinGen PVS1 decision tree for null variants (nonsense, frameshift, canonical splice, start loss): is loss ' +
    'of function the disease mechanism, is nonsense-mediated decay (NMD) expected, how much of the protein is lost, ' +
    'and whether an exon skip keeps the frame. It suggests a strength; check it against known variants and the gene ' +
    'specific rules from a ClinGen expert panel.',
  uniprot_features:
    'Curated UniProt annotations at and around the residue: domains, active and binding sites, modifications (PTMs) and ' +
    'known variants, drawn on a domain map and on the AlphaFold structure. A change inside a key domain or at a ' +
    'functional site supports the PM1 hot-spot criterion.',
}

// Terms, matched case-insensitively as whole words; the longest match wins.
const TERMS: Record<string, string> = {
  'LOEUF': 'gnomAD loss-of-function observed/expected upper bound. Below about 0.6 the gene has far fewer loss-of-function variants in healthy people than expected: it is intolerant, so loss of function likely causes disease.',
  'pLI': 'gnomAD probability of loss-of-function intolerance. 0.9 or higher means the gene does not tolerate losing one copy. LOEUF is the newer, preferred measure.',
  'missense Z': 'gnomAD missense constraint: how many fewer missense variants healthy people carry than expected. 3.09 or higher suggests missense changes are poorly tolerated (relevant for PP2).',
  'haploinsufficiency': 'ClinGen dosage score: 3 = sufficient evidence that losing one copy causes disease, 2 = some, 1 = little, 0 = none, 30 = autosomal recessive, 40 = dosage sensitivity unlikely.',
  'gene-disease validity': 'ClinGen strength of evidence that the gene causes the disease: Definitive, Strong, Moderate, Limited, Disputed or Refuted. PVS1 and other criteria assume a Definitive-to-Moderate link.',
  'ClinGen validity': 'ClinGen strength of evidence that the gene causes the disease: Definitive, Strong, Moderate, Limited, Disputed or Refuted.',
  'MaveDB': 'Database of multiplexed assays of variant effect: lab experiments that measure thousands of variants of one gene at once.',
  'OddsPath': 'Odds of pathogenicity: how strongly an assay result separates known pathogenic from benign variants. Above 18.7 supports PS3 strong, above 4.3 moderate, above 2.1 supporting; below 0.05 BS3 strong, below 0.48 supporting.',
  'NMD': 'Nonsense-mediated decay: the cell destroys mRNA with a premature stop more than about 50 nucleotides before the last exon junction, so no truncated protein is made.',
  'suggested strength': 'The PVS1 strength the decision tree reaches: Very strong, Strong, Moderate or Supporting. It is a suggestion; expert-panel rules for the gene take precedence.',
  'PVS1 helper': 'Walks the ClinGen PVS1 decision tree for nonsense, frameshift, splice and start-loss variants.',
  'gnomAD constraint': 'How strongly a gene is depleted of damaging variants in gnomAD, compared with what mutation rates predict.',
  'ClinGen dosage': 'ClinGen curation of whether losing (haploinsufficiency) or gaining (triplosensitivity) a copy of the gene causes disease.',
  // Scores and predictors
  'REVEL': 'Ensemble predictor for missense variants, 0 to 1. ClinGen calibration: >= 0.644 supports pathogenic (PP3), <= 0.290 supports benign (BP4); stronger levels at higher or lower values.',
  'CADD': 'Combined Annotation Dependent Depletion: how deleterious a variant looks compared with all possible SNVs. PHRED 20 = top 1%, 30 = top 0.1%.',
  'PHRED': 'Rank on a log scale among all possible variants: 10 = top 10%, 20 = top 1%, 30 = top 0.1%.',
  'Phred': 'Rank on a log scale among all possible variants: 10 = top 10%, 20 = top 1%, 30 = top 0.1%.',
  'AlphaMissense': 'Google DeepMind’s missense predictor, 0 to 1. DeepMind calls > 0.564 likely pathogenic, but ClinGen’s calibration (Bergquist 2025) needs ≥ 0.792 for PP3 and ≤ 0.169 for BP4. A second opinion: REVEL decides, and when AlphaMissense reaches the opposite level neither PP3 nor BP4 is applied.',
  'SIFT': 'Predicts whether a substitution affects protein function from conservation in related sequences: deleterious (score <= 0.05) or tolerated.',
  'PolyPhen-2': 'Predicts the impact of an amino-acid substitution from sequence and structure: probably damaging, possibly damaging or benign.',
  'SpliceAI': 'Deep-learning splice predictor. Delta score 0 to 1 for gained or lost splice sites: >= 0.2 possible, >= 0.5 likely, >= 0.8 high confidence.',
  'AlphaGenome AVI': 'AlphaGenome Variant Impact: one score summarising AlphaGenome’s predicted effects of a variant on expression, splicing and chromatin, ranked against all SNVs as a Phred score.',
  'AlphaGenome': 'Google DeepMind model predicting genome tracks (RNA-seq, splicing, chromatin) from DNA sequence, used to compare reference and variant.',
  'top modality': 'The kind of prediction (e.g. splicing, RNA-seq, chromatin) that contributes most to the AlphaGenome impact score.',
  'raw score': 'The tool’s own unscaled output, before ranking.',
  'gnomAD': 'Genome Aggregation Database: allele frequencies from over 800,000 people without severe paediatric disease. Too common for the disorder argues benign (BA1, BS1); absent supports PM2.',
  'allele frequency': 'Share of chromosomes in gnomAD carrying the variant. BA1 if > 5%; for rare dominant disorders even 1 in 10,000 can be too common.',
  'allele count': 'Number of chromosomes in gnomAD carrying the variant.',
  'homozygotes': 'Number of gnomAD individuals with two copies of the variant; healthy homozygotes argue against a severe recessive disorder (BS2).',
  'gnomAD AF': 'Allele frequency in gnomAD v4, on a log scale.',
  'ClinVar': 'NCBI database of submitted variant interpretations. Review stars (0 to 4) show how well supported the classification is.',
  'PubMed': 'Papers that mention the variant (LitVar2, PubMed abstracts), listed for you to read; they are not counted as evidence automatically.',
  'Grantham distance': 'Physicochemical distance between two amino acids (composition, polarity, volume), 0 to 215: < 50 conservative, 50-100 moderate, > 100 radical.',
  'Grantham': 'Physicochemical distance between two amino acids (composition, polarity, volume), 0 to 215: < 50 conservative, 50-100 moderate, > 100 radical.',
  'BLOSUM62': 'How often this substitution happens between related proteins: positive = common and usually tolerated, negative = rare.',
  'pLDDT': 'AlphaFold/ESMFold confidence per residue, 0 to 100: > 90 very high, 70-90 confident, 50-70 low, < 50 often disordered.',
  'RMSD': 'Root-mean-square distance between matching CA atoms after superposing two structures, in Å. < 1 Å is essentially the same fold.',
  'CA RMSD': 'Root-mean-square distance between matching CA (alpha-carbon) atoms after superposing two structures, in Å. < 1 Å is essentially the same fold.',
  'ESMFold': 'Predicts a protein structure from sequence alone with the ESM language model; fast, less accurate than AlphaFold.',
  'ESMFold2': 'Biohub’s newer ESM structure predictor, used when a Biohub key is set.',
  'AlphaFold DB': 'Precomputed AlphaFold structure models of UniProt proteins (EMBL-EBI).',
  'LLR': 'Log-likelihood ratio: log p(mutant) - log p(wildtype) from a protein language model, with the residue hidden. 0 = equally likely; strongly negative = the mutant looks unnatural here. About -7.5 is the ESM1b cut-off for likely damaging.',
  'LLR mutant vs wildtype': 'log p(mutant) - log p(wildtype) with the residue hidden. 0 = equally likely; strongly negative = the mutant looks unnatural here. About -7.5 is the ESM1b cut-off for likely damaging.',
  'ESM C': 'Biohub’s ESM Cambrian protein language model, trained on millions of natural protein sequences.',
  'ESM-2': 'Meta’s ESM-2 protein language model.',
  'ESM3': 'Biohub’s generative protein model that reasons over sequence, structure and function together.',
  'structure-conditioned LLR': 'The LLR when ESM3 also sees the 3D backbone around the residue. Much more negative than from sequence alone = the fold itself disfavours the mutant.',
  'ESM3 inverse folding': 'ESM3 designs sequences for the AlphaFold backbone; how often the designs keep the wildtype residue shows how strongly the structure dictates it.',
  'inverse folding': 'Designing a sequence that fits a given 3D backbone, the reverse of structure prediction.',
  'SAE': 'Sparse autoencoder: splits a model’s internal representation into many features that each tend to mean one thing.',
  'activation': 'How strongly a sparse-autoencoder feature fires at each residue (0 = off).',
  'feature change': 'Sum of the differences between mutant and wildtype across all sparse-autoencoder features at each residue: where the model’s view of the protein changes.',
  'Effect': 'lost: active in wildtype only; gained: mutant only; weaker/stronger: activation changes by half or more; kept: about the same.',
  'phyloP': 'Per-base conservation across 100 vertebrates (-log10 p-value). > 0 conserved, < 0 fast-evolving; > 2 conserved, > 4 strongly.',
  'phastCons': 'Probability (0 to 1) that the base lies in a conserved element across 100 vertebrates.',
  'Conservation': 'Share of orthologues (other species’ versions of the protein) with the same residue as human.',
  'conserved share': 'Share of the orthologues that have the human residue at each position, smoothed over 7 residues. 1 = invariant.',
  'species with wildtype residue': 'How many species in the panel (chimpanzee to yeast) have the human residue. If the mutant residue occurs naturally in one, that argues benign.',
  'hydropathy': 'Kyte-Doolittle hydropathy: positive = hydrophobic (often buried), negative = hydrophilic (often on the surface).',
  'Hydropathy (Kyte-Doolittle)': 'Positive = hydrophobic (often buried), negative = hydrophilic (often on the surface). Scale -4.5 (Arg) to 4.5 (Ile).',
  'Volume (Å³, Grantham)': 'Side-chain volume. Large changes can disturb packing in the protein core.',
  'Charge at pH 7.4': 'Side-chain charge at body pH: Asp and Glu negative, Lys and Arg positive (His mostly neutral).',
  'Polarity (Grantham)': 'Grantham’s polarity value: higher = more polar.',
  'Class': 'Chemical class of the side chain: hydrophobic, polar, acidic, basic and so on.',
  'isoelectric point': 'pH at which the stretch carries no net charge (pI).',
  'net charge at pH 7.4': 'Net charge of the surrounding stretch at body pH.',
  'GRAVY (hydropathy)': 'Grand average of hydropathy over the stretch: positive = hydrophobic overall.',
  'instability index': 'Guruprasad instability index; > 40 predicts an unstable protein in vitro. Only a rough guide for a short window.',
  'aromaticity': 'Share of aromatic residues (Phe, Trp, Tyr).',
  'helix propensity': 'Share of residues that favour alpha helices (Biopython ProtParam).',
  'turn propensity': 'Share of residues that favour turns (Biopython ProtParam).',
  'sheet propensity': 'Share of residues that favour beta sheets (Biopython ProtParam).',
  'Max |ALT-REF|': 'Largest difference between the predicted ALT and REF signal anywhere in the window.',
  'log2 fold change': 'log2(ALT / REF) of the predicted signal: +1 doubles, -1 halves.',
  'Strand': 'DNA strand of the predicted track: + forward, - reverse, . unstranded.',
  'Track': 'One predicted assay in one tissue or cell type.',
  'UniProt': 'Curated protein knowledge base; its features mark domains, functional sites and known variants.',
  'domain at residue': 'The UniProt domain or region containing the residue, if any.',
  'Missense landscape': 'ClinVar and gnomAD missense variants along the whole protein.',
  'P/LP': 'Pathogenic or likely pathogenic in ClinVar.',
  'B/LB': 'Benign or likely benign in ClinVar.',
  'VUS': 'Variant of uncertain significance.',
  'Protein change': 'Physicochemical comparison of the wildtype and mutant amino acid (Biopython).',
  'designs with wildtype': 'How many of the ESM3 inverse-folding designs put the wildtype residue at this position. Most or all = the backbone strongly favours it.',
  'classification': 'The ClinVar classification and its review status (stars). Multiple concordant submitters or an expert panel are stronger than a single submitter.',
  'papers found': 'Number of PubMed papers found for the gene and variant.',
  // Score table columns
  'Points to': 'The tool’s own reading against its published threshold: pathogenic, benign or neutral. Evidence, not a classification.',
  'Criterion': 'The ACMG/AMP criterion this score bears on, when it directly maps to one.',
  'Measure and threshold': 'What the tool measured and the published cut-off used to read it.',
  // Directions
  'pathogenic': 'Points towards disease-causing.',
  'benign': 'Points towards harmless.',
  'neutral': 'Within the normal range; argues neither way.',
  // Classes
  'Pathogenic': 'ACMG class: disease-causing, > 99% certainty.',
  'Likely pathogenic': 'ACMG class: > 90% certainty the variant is disease-causing.',
  'Uncertain significance': 'ACMG class (VUS): not enough evidence either way. Should not be used for clinical decisions.',
  'Likely benign': 'ACMG class: > 90% certainty the variant is not disease-causing.',
  'Benign': 'ACMG class: not disease-causing.',
  // ACMG/AMP criteria (Richards et al. 2015)
  'PVS1': 'Very strong pathogenic: null variant (nonsense, frameshift, canonical splice, start loss) in a gene where loss of function causes disease.',
  'PS1': 'Strong pathogenic: same amino-acid change as an established pathogenic variant, via a different nucleotide change.',
  'PS2': 'Strong pathogenic (ACMG 2015): confirmed de novo in a patient with the disease and no family history. ClinGen SVI scales it by the number of de novo patients.',
  'PS3': 'Strong pathogenic: well-established functional studies show a damaging effect. ClinGen (Brnich 2019) sets the strength from how well the assay is validated.',
  'PS4': 'Strong pathogenic: significantly more frequent in affected people than in controls. For rare variants, several unrelated affected patients count as moderate (ACMG 2015).',
  'PM1': 'Moderate pathogenic: in a mutational hot spot or a critical, well-established functional domain without benign variation.',
  'PM2': 'Pathogenic, supporting under ClinGen SVI (2020), moderate in ACMG 2015: absent or extremely rare in population databases such as gnomAD.',
  'PM3': 'Moderate pathogenic: for recessive disorders, found in trans with a pathogenic variant.',
  'PM4': 'Moderate pathogenic: protein length change from an in-frame indel or stop loss.',
  'PM5': 'Moderate pathogenic: a different missense change at the same residue is established pathogenic.',
  'PM6': 'Moderate pathogenic: assumed de novo, without confirmed parentage.',
  'PP1': 'Supporting pathogenic: co-segregates with disease in affected family members.',
  'PP2': 'Supporting pathogenic: missense in a gene with little benign missense variation where missense is a common disease mechanism.',
  'PP3': 'Supporting pathogenic: multiple computational predictors agree on a damaging effect.',
  'PP4': 'Supporting pathogenic: the patient’s phenotype or family history is highly specific for the gene.',
  'PP5': 'Supporting pathogenic: a reputable source reports it pathogenic (retired by ClinGen).',
  'BA1': 'Stand-alone benign: allele frequency above 5% in a population database.',
  'BS1': 'Strong benign: allele frequency higher than expected for the disorder.',
  'BS2': 'Strong benign: seen in healthy adults where full penetrance is expected (homozygous for recessive, heterozygous for dominant).',
  'BS3': 'Strong benign: well-established functional studies show no damaging effect.',
  'BS4': 'Strong benign: does not segregate with disease in affected family members.',
  'BP1': 'Supporting benign: missense in a gene where only truncating variants cause disease.',
  'BP2': 'Supporting benign: in trans with a pathogenic variant for a dominant disorder, or in cis with a pathogenic variant.',
  'BP3': 'Supporting benign: in-frame indel in a repetitive region without known function.',
  'BP4': 'Supporting benign: multiple computational predictors agree on no impact.',
  'BP5': 'Supporting benign: found in a case with another explanation for the disease.',
  'BP6': 'Supporting benign: a reputable source reports it benign (retired by ClinGen).',
  'BP7': 'Supporting benign: synonymous change with no predicted splicing impact, at a non-conserved position.',
}

// Generic words explained only when they are the whole label.
const EXACT_ONLY = new Set(['pathogenic', 'benign', 'neutral', 'Class', 'Effect', 'Track', 'Strand', 'activation', 'Conservation',
  'Benign', 'Pathogenic', 'Likely benign', 'Likely pathogenic', 'raw score'])
const KEYS = Object.keys(TERMS).sort((a, b) => b.length - a.length)
const escape = (s: string) => s.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')
const PATTERNS = KEYS.filter((k) => !EXACT_ONLY.has(k)).map((k) =>
  [k, new RegExp(`(^|[^\\w])${escape(k)}($|[^\\w])`, /^[A-Z0-9/-]{2,6}$/.test(k) ? '' : 'i')] as const)

/** The explanation for a label: an exact (case-insensitive) match first, then the longest term it contains. */
export function explain(label: unknown): string | undefined {
  if (typeof label !== 'string' || !label.trim()) return undefined
  if (TERMS[label.trim()]) return TERMS[label.trim()]
  const codes = label.match(/\b[PB](?:VS|S|M|P|A)\d\b/g)
  if (codes) return codes.map((c) => `${c}: ${TERMS[c] ?? ''}`).join(' ')
  const lower = label.trim().toLowerCase()
  const exact = KEYS.find((k) => k.toLowerCase() === lower)
  if (exact) return TERMS[exact]
  const hit = PATTERNS.find(([, re]) => re.test(label))
  return hit ? TERMS[hit[0]] : undefined
}
