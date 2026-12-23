# PDF Review and Claim Ledger

Reviewed September 5, 2026: all 10 pages of
`Immu_Project_Review_and_Research_Plan.pdf`, then the local code, source ledger,
development log and manuscript. The separate `immu_transcript.pdf` cited by the
review was not present here; manuscript observations below refer to the local
`docs/manuscript/paper.tex`. The numerical reproduction of all old manuscript
tables is reported by the supplied review, not newly performed in this change.

## Assessment

The PDF's priority is supported by the local implementation: `build_tables.py`
constructed Zipf frequencies with random jitter while attributing them to
AFND; the previous fetcher performed no download. Consequently, the old
results cannot support empirical population or clinical claims. Fixing input
provenance and verifying exact matching is an appropriate first milestone.

The proposed CXCR4-dependent homing/immune-shielding trade-off is a separate
research branch. Public allele frequencies cannot identify its transition
rates. A future model must label assumed inputs and report conditional
constraints, as the PDF specifies, until appropriate functional data exist.

## Claim Ledger

| Claim or issue | Evidence / status | Action |
| --- | --- | --- |
| Existing manuscript uses real AFND data | Contradicted by former generator and development log | Old outputs marked synthetic; provenance ledger corrected; default unverified input loading blocked |
| Generator sample counts describe actual studies | Invented constants in former generator | Removed from new synthetic outputs; historical inputs preserved |
| AFND fetch command downloads observations | Former implementation wrote empty stubs | Replaced with explicit sample-ID retrieval, snapshots and count validation |
| Coating tolerates 1-2 HLA mismatches | No quantitative calibration supplied | Unsupported; keep genetics and coating branches separate |
| Equity improved by about 85% | PDF reports a synthetic ratio reduction while the absolute gap grows | Do not preserve as empirical conclusion; report absolute and relative changes separately |
| Larger absolute gains in underserved populations | Contradicted by synthetic values reproduced in PDF page 2 | Manuscript rewrite pending |
| Host attack on donor cells is GVHD | Figure caption reverses immune direction per PDF page 3 | Manuscript/figure correction pending; define coated cell population |
| Draft single-locus partial-match expression is valid | Fails the PDF's f=(0.5,0.5) example | Correct exact distribution and enumeration tests implemented |
| Displayed entropy and prose agree | PDF identifies inconsistent values | New pilot entropy is machine-readable; historical prose rewrite pending |
| Existing LD panel uses observed haplotypes | Existing figure code modifies simulated match outcomes | Relabel or replace before reuse; no haplotype claim in this database |
| Independent populations are statistically paired | Existing resampling logic does not justify pairing | Repair before full population analysis; new one-locus pilot uses exact MC bounds |
| Pair compatibility estimates donor-search success | Missing registry composition, counts and availability model | No registry or transplant extrapolation in pilot |
| Current pilot is independently validated population truth | AFND lists Leiden source as unpublished | Source-traceable only; typing accuracy and representativeness not independently established |

| AFND `.asp` fetch path still works | Contradicted December 19, 2026: `hla6006a.asp`, `pop6001c.asp` and `extaccess.asp` all return 404; the site now serves a JSON API | Replaced by `hla_sim.afnd_api`; equivalence to the pilot verified byte for byte |
| API `populationId` parameter filters results | Contradicted by probe: the parameter is accepted and silently ignored, returning the unfiltered set | Narrow by country/region/ethnicity, archive every page, select client-side; incomplete page walks rejected |
| API results can be paged through | Contradicted December 19, 2026: `page` is silently ignored; pages 1, 2 and 7 of a 63-page result return byte-identical page-1 content | Only the first 200 records of a query are reachable; queries must be narrowed until complete in one page, and oversized queries now raise |

| NMDP slate frequencies are observed high-resolution typings | Contradicted by Gragert 2013: frequencies are EM-derived from mixed-resolution typing against IMGT/HLA v3.4.0 | Describe as model estimates; AFND's calculatedFrequency is null, so the upstream derivation is invisible to the pipeline |
| AFND sampleSize reflects donors typed at that locus | Contradicted: AFND reports the full cohort at every locus, but only 25.8% were typed at C and 5.2% at DQB1 | Primary analysis restricted to A, B, DRB1; locus C sensitivity only, with coverage stated |
| Gragert 2013 is the source of the NMDP AFND records | Supported: abstract's "1,242,890 for European Caucasian" matches the AFND sample size exactly | Cite the paper directly; AFND's own article fields are empty |
| The unreachable locus-B alleles bias the equity comparison | Bounded, not assumed: 5.6e-07 across every completion consistent with the missing mass | Adopted renormalised with complete=false recorded in the receipt |

| Equity improves under coating tolerance | Split: the ratio falls 29.7 -> 8.6, the absolute gap grows 1,400x, and fold gain is 3.5x larger for the underserved | Report all three; the fold gain is the defensible form, the ratio alone is not |
| Europeans are the best-served population | Contradicted: European Caucasian and Chinese differ by 0.8%; adding HLA-C flips the ranking | Drop the European-versus-everyone framing; name the locus set with any such claim |
| African Americans are the worst-served population | Contradicted: Caribbean Hispanic is lowest at every tolerance | Correct throughout the rewrite |
| Masking donor HLA prevents GvHD | Unresolved: masking donor HLA shields the graft from recipient recognition, which is rejection; GvHD is driven by donor T cells recognising recipient antigen | Figure 1 caption direction corrected; the mechanism question is flagged in paper.tex for the author |

## Completed Milestone

- One archived AFND sample/locus, full manifest, checksums and SQLite import.
- Strict input validation and comparison of processed AFND rows to source HTML.
- Exact single-locus probabilities, independent enumeration tests, multi-locus
  convolution and a seeded empirical Monte Carlo check.
- Corrected synthetic-generator labels and directories, and prominent draft
  notices. Historical manuscripts/figures have not been scientifically rewritten.

### December 19, 2026 — retrieval path restored

- AFND retired the scraped `.asp` pages; `hla_sim.fetch_afnd` could no longer
  download. `hla_sim.afnd_api` retrieves through the documented JSON API and
  preserves the same guarantees: archived source bytes, checksums, completeness
  checks, no automatic import, and a receipt that is not a manifest.
- A live API fetch of population 3257 locus A reproduces the pilot
  `frequencies.tsv` byte for byte, so no published number moves. One archived
  API page is committed for an offline regression test.
- This restores the ability to collect data. It does **not** add a population:
  the database still holds one empirical dataset, and every manuscript number
  remains synthetic.

### December 21, 2026 — the slate is in the database

- **37 empirical datasets**: nine USA NMDP populations x four loci, plus the
  pilot. One registry, one protocol, one year, n = 70,890 to 1,242,890.
  See [POPULATION_SLATE.md](POPULATION_SLATE.md).
- Citation verified by exact sample-size match, not inference.
- Two caveats the citation exposed are recorded per dataset: EM-derived
  frequencies, and AFND overstating locus C coverage.
- The one incomplete table is bounded and marked `complete: false`.
### December 21, 2026 — analysis regenerated, manuscript errors corrected

- Real results computed exactly (no Monte Carlo error) in
  [RESULTS_DRAFT.md](manuscript/RESULTS_DRAFT.md); limitations in
  [LIMITATIONS_DRAFT.md](manuscript/LIMITATIONS_DRAFT.md).
- The three flagged draft errors are fixed: duplicated Reproducibility
  subsection removed, Figure 1 immunology direction corrected, and the
  "85% equity improvement" superseded by the split finding above.
- The forbidden registry extrapolation ("several hundred additional grafts
  per year") is removed.
- **Superseded 2026-12-21 (commit 480cafd):** `paper.tex` was rewritten
  against the real data. See the next entry for what that rewrite missed.

### December 23, 2026 — supplementary material repaired, two Methods errors fixed

The December 21 rewrite covered the Abstract, Methods, Results, Discussion,
Limitations and Conclusion. It did not reach the appendix, and the appendix
still reported the discarded synthetic study. Found and fixed:

- **The whole supplementary appendix was synthetic.** Its source files are
  dated 26 April 2026 and name six populations that are not in the slate
  (`European (CEU)`, `Han Chinese`, ...). It claimed 18 (population, locus)
  cells, which is 6x3; the real slate has 27. Its alternative-tolerance
  section reported pooled disparity ratios of 10.4 and 4.7, computed from a
  strict-match probability of 1.08% that the real data puts at 2.7e-06.
  Both supplementary analyses are recomputed on the provenance database by
  `scripts/run_supplementary_analyses.py`; figures S1 and S3 are redrawn by
  `scripts/make_supplementary_figures.py`. Real values: every one of the 27
  cells is within its predeclared five-SE bound, worst discrepancy 0.405
  percentage points; per-locus disparity ratios 29.72 / 4.60 / 1.00 against
  pooled 29.72 / 15.99 / 8.57. **The qualitative conclusion survives; every
  number in the appendix changed.**
- **The convergence appendix was dropped, not recomputed.** It bounded the
  standard error of a Monte Carlo estimator in the pair count N. The reported
  values are exact convolutions, so there is no N and no sampling error to
  converge. `figS2_convergence` is deleted.
- **Two closed forms in the Methods were wrong.** The displayed expression
  for `Pr(m=2)` asserted an equality between two unequal quantities (its
  left side evaluates to 0.0449 where the right side and the implementation
  both give 0.0323). The compact form given for `Pr(m>=1)`,
  `1-(1-sum f^2)^2`, is simply not that probability: 0.2604 against a true
  0.4252. Neither error reached a reported number, because the implementation
  never used either expression. Replaced with
  `Pr(m=2) = 2(sum f^2)^2 - sum f^4` and the genotype-conditioned form of
  `Pr(m=0)`, both verified against exhaustive enumeration.
- **The Methods promised an analysis that does not exist** --- "a
  haplotype-level sensitivity analysis for the two populations where AFND
  publishes LD data" --- while the Sensitivity section two pages later
  correctly said no such analysis was performed. The promise is removed.
- **The Reproducibility section listed the retired pipeline** (`fetch_afnd`,
  `hla_sim.simulate`, `hla_sim.make_figures`) and a GitHub URL misspelt
  `hhttps://`. Replaced with the four scripts that actually regenerate the
  reported numbers.
- **The GvHD-versus-rejection question is resolved.** Masking donor HLA hides
  it from recipient recognition, which is the host-versus-graft direction;
  GvHD runs the other way and is untouched. `tau` is now read as a
  host-versus-graft tolerance throughout, the Discussion states that
  relaxing the threshold would raise the GvHD hazard the coating leaves in
  place, and Figure 1 is redrawn to show two reactions rather than one box
  reading "GvHD / rejection".
- The stale red "Development draft: synthetic results" banner, which
  contradicted the draft notice directly above it, is removed.

### December 23, 2026 — the independence assumption is bounded, not removed

Linkage disequilibrium was the last open item. It is still assumed away in the
reported numbers, but it is no longer asserted to be harmless.

- **AFND carries the Gragert 2013 six-locus haplotypes for the slate**, at
  `/api/hla/haplotype-frequencies/search` — an endpoint the project had not
  used. Sample sizes, year and study type match the allele tables exactly
  (1,242,890 / 2013 / Bone Marrow Registry for European Caucasian).
- **It exposes only the most common 57–81 per group, covering 8.8–28.9% of
  the mass.** Too little to recompute the analysis. Note the frequencies are
  **percentages** here, unlike the allele endpoint's fractions.
- **A one-sided bound is still available.** Collapse each haplotype onto
  A/B/DRB1; two individuals carrying the same unordered haplotype pair must
  match at every locus. Summing P(pair)² over observed pairs gives a rigorous
  lower bound on the true full-match probability — it discards all unobserved
  haplotypes and all matching-without-phase, so it can only understate.
- **Result: independence understates in all nine groups, by 3× to 67×.** The
  direction earlier drafts asserted is now established. The margin is larger
  than any effect the paper reports.
- **The factors are NOT comparable between groups.** The bound is weaker where
  coverage is thinner, and coverage varies 8.8%–28.9%. The smallest factor
  (African American, 3×) has the thinnest coverage (8.8%); that is as easily
  seeing less as weaker LD. Ranking groups by these factors, or using them to
  correct Table 1, would repeat the error that produced the discarded "85%
  equity improvement" — reading a quantity whose denominator varies as though
  it did not. Whether LD moves the disparity measures is left open.
- Raw responses and manifests archived under `data/haplotypes/`; the analysis
  reruns offline from them. `scripts/bound_ld.py`, `src/hla_sim/haplotypes.py`,
  22 new tests checking the bound against exhaustive enumeration rather than
  against itself. 102 tests pass; paper 17pp, clean.

Still outstanding: removing the assumption, which needs the complete haplotype
tables from the registry. AFND's public subset is not sufficient, and no
registration or license acceptance was performed here.

The pilot result is in [validation.json](../data/empirical/afnd_3257_A_2026-09-05/validation.json).
Its full-match probability is about 3.88% for a random same-sample HWE pair at
HLA-A alone. It is not a multi-locus transplant match rate or donor availability.

## Remaining Milestones

Prioritize a second well-documented population sample and nomenclature
verification; then expand locus coverage, repair multi-population uncertainty,
and regenerate the empirical analysis and text together. Prefer a published
source for the next sample. NMDP access should be investigated only when its
haplotype data are needed; no registration, license acceptance or download was
performed here.

For the coating branch, extract source-specific homing and immune-function
evidence before implementing the competing-rate model. Preserve the PDF's
separation between accessibility, proliferation, killing and functional
migration measurements. No experimental work or molecular modelling has been
performed in this milestone.
