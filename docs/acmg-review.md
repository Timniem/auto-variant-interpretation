# ACMG application review (2026-10-08)

Compared `backend/services/acmg_rules.py` and `acmg_scorer.py` with ACMG/AMP 2015
(Richards), the ClinGen SVI recommendations, and GeneBe (Stawiński & Płoski,
Clin Genet 2024; 17 automated criteria: PVS1, PS1, PM1, PM2, PM4, PM5, PP2, PP3,
PP5, BA1, BS1, BS2, BP1, BP3, BP4, BP6, BP7).

## Fixed (clearly wrong)

| Problem | Fix |
|---|---|
| Two rule sets mixed: SVI thresholds for PVS1/PP3/BP4/SpliceAI, but ACMG 2015 PM2 strength and Table 5 combining, while the evidence bar showed ClinGen points. The badge and the bar could disagree (PVS1 + PM2 moderate: badge LP, bar 10 points = P). | `RULES["framework"]`: `clingen` (default: PM2 supporting, Tavtigian points decide the class) or `acmg2015` (PM2 moderate, Table 5). The result also gives the points and the Table 5 class. |
| Very strong benign (BP4 from REVEL ≤ 0.003) was ignored by the Table 5 combiner. | Counts as two strong (equal to its 8 points). |
| Two very strong pathogenic criteria with nothing else gave no class. | Pathogenic. |
| PS3 from papers got stronger with more papers (1 moderate, 2+ strong). No guideline counts papers; Brnich 2019 sets the strength from the assay's validation. | Papers give PS3/BS3 supporting; MaveDB calibrated assays keep their calibrated strength. |
| A de novo proband counted for PS2/PM6 and again for PS4. | De novo probands are excluded from the PS4 count. |
| PS2/PM6 used fixed ACMG 2015 strengths. | `clingen`: SVI de novo points (confirmed 1, assumed 0.5 per proband). |
| PM2 applied in an X-linked gene even with hemizygous carriers in gnomAD (relevant for IKBKG). | No PM2 when hemizygotes are present in an X-linked gene. |
| PVS1 at full strength when loss of function was inferred from gnomAD constraint only. | Still applied, but flagged as a departure (Abou Tayoun asks for an established mechanism). |
| PP2 used missense Z only. | Flagged: ACMG 2015 also requires missense to be a common disease mechanism (GeneBe checks this from ClinVar). |
| PM2 for dominant genes allowed AF ≤ 0.001%; ACMG 2015 says absent. | Flagged (many VCEPs allow a low threshold). |

## Added later

- PS1 / PM5 from ClinVar records at the same residue (see README).
- ClinVar exact matching fixed for indels in repeats and by HGVS name; "no assertion criteria provided" no longer counts as 1 star.
- The LLM literature step was removed. The rules no longer count PS3/BS3 from papers, PS4, PS2/PM6 or PP1 from
  facts a model read in abstracts; a curator adds those as clinical evidence. The fixes above for those criteria no
  longer apply to the rules.

## Gaps, not fixed (need data or a decision)

- **PM1** (hotspot or critical domain): GeneBe counts pathogenic variants in a window or UniProt domain.
- **BS2** (healthy adult carriers): needs full penetrance; GeneBe uses gnomAD homozygote/allele counts.
- **BP7** (synonymous, no splice effect, not conserved; Walker 2023) and **BP3** (in-frame in a repeat): need phyloP and repeat annotation.
- **BA1 exception list** (Ghosh 2018) is not checked.
- **PM2 coverage**: absent from gnomAD is not checked against site coverage.
- **Phenotype**: PS4, PS2 and PP4 assume the patients have the gene's disease.

GeneBe also uses PP5/BP6 (a reputable source says P/B). ClinGen SVI retired these
(Biesecker 2018), so we deliberately do not.
