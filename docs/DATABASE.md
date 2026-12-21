# Immu Research Database

Implemented September 5, 2026 from pages 2, 8 and 9 of
`Immu_Project_Review_and_Research_Plan.pdf`. This is the first data-repair
milestone, not the complete eight-week research programme.

## Current Data

`data/immu.sqlite3` contains one empirical dataset: `afnd-3257-A-2026-09-05`.
It has 29 positive HLA-A allele frequencies for **Netherlands Leiden**, AFND
sample 3257, n=1305, test date 2008. The sample page describes blood donors,
SSP/sequencing, and an unpublished submission by Willem Verduijn. No broad
ancestry label or invented study count has been substituted.

Sources: [AFND frequency query](https://www.allelefrequencies.net/hla6006a.asp?hla_population=3257&hla_locus=A&hla_show=%3E)
and [population record](https://www.allelefrequencies.net/pop6001c.asp?pop_id=3257).
The website supports direct queries through its
[external access interface](https://www.allelefrequencies.net/extaccess.asp).
The original response bytes, exact URLs, access date, SHA-256 checksums,
processing decisions and limitations are retained in
`data/empirical/afnd_3257_A_2026-09-05/`.

The query includes all positive frequencies, 29 of 29 results on one page.
They sum to 1.0. Excluded zero-frequency rows contribute no probability mass.
There is no allele collapsing, mass imputation or numerical normalization for
this pilot. The importer checks the processed table against the archived AFND
rows, not just against a claimed checksum.

## Reproduce

From the repository root, using the existing environment:

```bash
PYTHONPATH=src .venv/bin/python -m hla_sim.database import data/empirical/afnd_3257_A_2026-09-05/manifest.json
PYTHONPATH=src .venv/bin/python -m hla_sim.database list
PYTHONPATH=src .venv/bin/python -m hla_sim.exact afnd-3257-A-2026-09-05 --output data/empirical/afnd_3257_A_2026-09-05/validation.json
.venv/bin/python -m pytest -q
```

No network access is needed to rebuild or validate the pilot. `database init`
creates an empty database; `--db PATH` selects a separate database. Identical
imports do not duplicate records. Changed metadata requires a new dataset ID.

The exact probabilities for 0, 1 and 2 shared allele copies are
`[0.54243787146, 0.418758617232, 0.038803511308]`. With seed 20260424 and
100,000 pairs, simulated probabilities are `[0.54286, 0.41852, 0.03862]`.
All pass the declared per-state tolerance of five binomial Monte Carlo
standard errors plus `1/N`. Entropy is 3.3122780833 bits.

The implementation also reproduces the PDF's exact two-allele benchmark
`[0.125, 0.500, 0.375]` and convolves single-locus distributions when loci are
assumed independent. Tests compare against exhaustive genotype enumeration.

## Retrieval: AFND Migrated Off the ASP Pages

Checked December 19, 2026. The `hla6006a.asp` and `pop6001c.asp` URLs that
`hla_sim.fetch_afnd` scrapes now return **HTTP 404**; so does `extaccess.asp`.
AFND serves a documented JSON API instead
([API documentation](https://www.allelefrequencies.net/api-documentation/)):

```
GET https://www.allelefrequencies.net/api/hla/allele-frequencies/search
```

`hla_sim.afnd_api` is the replacement retrieval path. `hla_sim.fetch_afnd` is
kept because it parses the archived HTML that evidences the pilot, but it can
no longer download.

### Verified equivalence

A live API fetch of population 3257, locus A reproduces the September 5
HTML-era pilot table **byte for byte** — same 29 alleles, no value differing by
more than 0, same sample size 1305, and `frequencies.tsv` hashing to the same
`5aa42797c95f4b45c02c40f02f5dda787f5553fa0b1ac50dcb4856626de3d2bf`. The
migration therefore does not move any published number. One archived API page
is committed at `tests/data/afnd_api_3257_A/` so the comparison runs offline.

### What the API does and does not give

- **No population filter.** `populationId` is accepted and then *silently
  ignored*: it returns the unfiltered result set. Narrow with `country`,
  `geographicalRegion`, `ethnicity` or `populationStandard`, archive every
  page, and select the population client-side. `afnd_api.collect_rows`
  refuses to proceed on an incomplete page walk, because selecting from a
  truncated union would silently drop alleles.
- **Pagination does not work at all.** The `page` parameter is silently
  ignored: every request returns the first page and reports `currentPage: 1`,
  whatever page was asked for. Verified December 19, 2026 against
  `locus=A&populationStandard=goldOnly`, which advertises
  `totalElements: 12478` over `totalPages: 63` and then serves byte-identical
  page-1 content for pages 1, 2 and 7. Two of those responses are committed at
  `tests/data/afnd_pagination_bug/`.

  **Consequence: only the first 200 records of any query are reachable.** A
  query must be narrowed — by `country`, `geographicalRegion` or `ethnicity` —
  until its complete result fits one page. `afnd_api.download_pages` raises
  when `totalPages > 1` rather than returning a truncated slice that would
  look complete, and re-checks that page 2 still matches page 1 so the day
  AFND fixes pagination this assumption fails loudly instead of silently.

  A bulk inventory of gold-standard populations is therefore **not** possible
  in one sweep; population discovery has to proceed country by country.
- **`size` caps at 500**, not 200: larger values return HTTP 400 with
  "Page size must be between 1 and 500". Since pagination does not work, 500
  is the hard ceiling on what any single query can return.
- **`population` (exact population name) is the one filter that isolates a
  single population.** `populationId`, `page`, `allele`, `sortBy`, and `locus`
  on the populations endpoint are all accepted and silently ignored. Confirm a
  filter actually narrows the result before trusting it.
- **Undocumented endpoints the site itself uses:** `/api/hla/countries` (248
  countries), `/api/hla/allele-frequencies/populations` (the full gold-standard
  roster, 1,327 populations, unpaginated), and
  `/api/populations/population-details?populationId=` (study metadata: method,
  year, source, contact).
- **`populationStandard`** accepts `goldOnly` / `goldAndSilver`, which is the
  gold-standard filter the analysis plan needs.
- Useful fields: `allele`, `geneFrequency`, `population`, `populationId`,
  `populationStandard`, `sampleSize`, `sampleYear`, `ethnicity`,
  `countryCode`, `typeStudy`, `dataset`.
- The documentation states no rate limit, licence or citation requirement.

### Retrieve a sample

```bash
PYTHONPATH=src .venv/bin/python -m hla_sim.afnd_api \
    --population-id 3257 --locus A --country Netherlands \
    --out-dir data/empirical/afnd_3257_A_<date>
```

As before, the result is a receipt and not an approved manifest: review the
population record on AFND and write `manifest.json` before importing.

## Database Structure

| Table | Purpose |
| --- | --- |
| `source_files` | Unchanged source/TSV bytes, keyed by full SHA-256 |
| `datasets` | Sample, locus, count, complete manifest and normalization audit |
| `dataset_sources` | Links each dataset to its evidence |
| `allele_frequencies` | Reported and analysis frequencies with unique allele keys |

SQLite uses schema version 1, foreign keys and transactional imports. It adds
no database-server dependency. Source files/manifests are versionable; the
database is ignored by Git and can be rebuilt from them. `load_dataset()`
checks source checksums and verifies stored frequencies against the archived
TSV before returning an `AlleleFrequencyTable` for the existing simulator.

Imports reject missing provenance, duplicate/wrong-locus alleles, non-finite or
negative frequencies, invalid sample counts, unsupported resolution and
unexplained missing/excess mass. A declared absolute rounding budget up to
0.001 is supported; the original mass and adjustment factor are recorded.
This small allowance must not be used to disguise truncation.

Allele checks enforce two-field **syntax**, retaining expression suffixes.
They do not yet verify allele existence against a pinned IPD-IMGT/HLA release.
Source metadata beyond the parsed AFND frequency page requires human review;
checksums establish file integrity, not the truth of the underlying study.

## Add a Sample

Choose an AFND population **ID**, inspect its population page for locus
coverage, typing and sample context, then retrieve a separate snapshot:

```bash
PYTHONPATH=src .venv/bin/python -m hla_sim.fetch_afnd --sample-id 3257 --locus A --out-dir /tmp/immu-new-afnd-snapshot
```

The fetcher writes unchanged HTML, a processed TSV and `receipt.json`. Review
the evidence and prepare `manifest.json` using the pilot as the field template,
with the new study's own metadata and checksums. A receipt alone is not enough
for empirical import. Never reuse the pilot's facts for another population.
For already downloaded files, pass both `--frequency-page` and
`--population-page`, plus their actual `--accessed` date.

The initial parser deliberately rejects paginated, annotated, derived-frequency
or mixed-resolution tables that need a documented preprocessing policy. It
does not silently drop incompatible positive rows or fetch a partial table.
The next importer extension should explicitly support archived multi-page
exports and reviewed allele-resolution mappings.

## Legacy Data and Next Work

Old `data/raw/afnd_*.tsv`, `data/derived/` results and manuscript figures are
preserved synthetic development records. The old source ledger is archived
with a correction notice. New generators label their outputs synthetic, omit
invented sample sizes and use `data/synthetic/`. The empirical TSV entrypoint
rejects unverifiable inputs; synthetic test loading requires explicit opt-in.
Legacy simulation/figure commands cannot regenerate purported empirical
results. Use the pilot commands above while the full workflow is repaired.

Next: validate names against a pinned nomenclature release, add a second
source-defined sample, then expand to A/B/C/DRB1. Repair independent population
resampling and separate simulation/resampling random streams before a new
multi-population analysis. The full manuscript and its figures still need the
scientific corrections in the claim ledger.

Keep the coating/homing branch separate. Its future evidence records need
species, cell population, graft composition, chemistry, chain length,
attachment/exposure conditions, times, readout, independent donor count,
uncertainty and exact figure/table, as required by PDF page 6. No coating rates,
HLA tolerance calibration or clinical predictions have been inferred from this
allele database.
