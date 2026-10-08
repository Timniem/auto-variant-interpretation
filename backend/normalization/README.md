# Core variant normalization

Every variant entering the suite passes through `normalize()` before any skill
(AlphaGenome, literature search, ACMG, ...) sees it. Skills only ever receive
the universal notation:

```
chrom-pos-ref-alt + build      e.g.  17-43045712-G-A  on GRCh38
```

- 1-based VCF coordinates, indels carry their left anchor base
- left-aligned and parsimonious (Tan et al. 2015, same result as `vt normalize` / `bcftools norm`)
- chromosome without `chr` prefix: `1`..`22`, `X`, `Y`, `MT`
- always on GRCh38; input on another build is lifted over (see below)
- one result per ALT allele (multi-allelic records and rsIDs are split)

## Inputs

| Notation | Examples | Resolved by |
|---|---|---|
| chrom-pos-ref-alt | `17-43045712-G-A`, `chr17:43045712:G:A`, `chr17:43045712 G>A`, `X 100 AT -` | local |
| VCF data line | `17<TAB>43045712<TAB>.<TAB>G<TAB>A,T` | local |
| HGVS genomic | `NC_000017.11:g.43045712G>A`, `chr17:g.100_102del`, `g.100dup`, `g.100_101insTT`, `g.100_102delinsA`, `g.100_103inv` | local |
| HGVS transcript | `NM_007294.4:c.68_69del`, `NR_...:n.` | VariantValidator, fallback Ensembl variant_recoder |
| rsID | `rs113993960` | Ensembl |

Remote services only place a variant on the genome; the final representation is
always computed locally, so all inputs end up with identical keys.

## Reference sequence

Left-alignment and the REF check need reference bases. Options:

- default: Ensembl REST (`rest.ensembl.org` for GRCh38, `grch37.rest.ensembl.org` for GRCh37), cached in 2 kb blocks
- `FastaReference("/data/GRCh38.fa", "GRCh38")`: local indexed FASTA, no network (run `samtools faidx` once)
- `DictReference({...}, build)`: in-memory, for tests
- `allow_remote=False` and no reference: trimmed only, flagged `left_aligned=False`
- Ensembl unreachable: the same trim-only fallback with a warning, so a job keeps
  going offline. After one failure Ensembl is skipped for 60 s instead of timing out
  on every record. Indels given without an anchor base still fail, since they
  cannot be written down without reference sequence (`ReferenceUnavailable`).

A REF that disagrees with the genome is kept and flagged (`ref_matches_genome=False`
plus a warning), like interAGt's confirmation step, rather than silently dropped.
## Liftover

GRCh38 is the base build. Input on GRCh37 (pass `build="GRCh37"`, or use a
GRCh37 accession such as `NC_000017.10`) is first normalized on GRCh37, then
lifted with VariantValidator (Ensembl's assembly mapper as fallback), then
normalized again on GRCh38. The result keeps `lifted_from`, e.g.
`GRCh37:<chrom>-<pos>-<ref>-<alt>`. A REF that does not match GRCh37 is refused
rather than lifted, since that usually means the build is wrong. rsIDs and
transcript HGVS are placed on GRCh38 directly and need no liftover.

## Usage

```python
from normalization import normalize, FastaReference

normalize("rs113993960")                                  # GRCh38 via Ensembl
normalize("NM_000492.4:c.1521_1523del", build="GRCh38")
normalize("17-100-AG-A", reference=FastaReference("GRCh38.fa", "GRCh38"))
normalize("17-100-AG-A", build="GRCh37")                  # lifted to GRCh38
```

HTTP: `normalization.api.router` adds `POST /variants/normalize {"variant": "...", "build": "GRCh37"}`; `build` is the input build and the response is GRCh38.

## Try it

From `backend/`:

```
python examples/normalize_examples.py            # offline, toy reference
python examples/normalize_examples.py --online   # real GRCh38 variants, needs internet
python examples/normalize_examples.py "rs334" "NM_000518.5:c.20A>T"
python -m unittest -v tests.test_normalization
```

Reference for remote lookups: https://github.com/molgenis/interAGt (`helper_functions.py`).
