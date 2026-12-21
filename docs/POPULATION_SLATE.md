# Candidate Population Slate

Surveyed December 21, 2026 against the AFND JSON API. This proposes a slate;
nothing here is imported, and no manuscript number depends on it yet.

## Proposal: the USA NMDP registry set

Nine populations from one registry, all `populationStandard: Gold`.

| Sample size | A | B | C | DRB1 | Complete at A/B/DRB1 | Population | AFND ethnicity |
|---:|---:|---:|---:|---:|:---:|---|---|
| 1,242,890 | 317 | **517** | 181 | 278 | **no** | USA NMDP European Caucasian | Caucasoid |
| 416,581 | 196 | 321 | 129 | 169 | yes | USA NMDP African American pop 2 | Black |
| 261,235 | 197 | 302 | 91 | 167 | yes | USA NMDP Mexican or Chicano | Hispanic |
| 185,391 | 144 | 242 | 79 | 153 | yes | USA NMDP South Asian Indian | Asian |
| 146,714 | 195 | 318 | 81 | 160 | yes | USA NMDP Hispanic South or Central American | Hispanic |
| 115,374 | 146 | 243 | 55 | 138 | yes | USA NMDP Caribean Hispanic | Hispanic |
| 99,672 | 133 | 227 | 57 | 134 | yes | USA NMDP Chinese | Oriental |
| 77,584 | 127 | 174 | 55 | 93 | yes | USA NMDP Korean | Oriental |
| 70,890 | 163 | 255 | 93 | 156 | yes | USA NMDP Middle Eastern or North Coast of Africa | (as listed) |

Counts are positive two-field alleles per locus. Every locus shown sums to
exactly 1.0000 except the one noted below. Ethnicity labels are AFND's own
wording, including dated terms such as "Oriental"; the manuscript should use
its own vocabulary and say so.

## Why this set

- **One registry, one protocol.** All nine are `source: Bone Marrow Registry`,
  `sampleYear: 2013`, `method: SBT, SSP, SSCP, Sequencing`, submitted by the
  same contact (`lgragert@nmdp.org`). Comparing across them does not confound
  ancestry with typing method, sampling frame or era. The claim ledger's
  complaint about "unevenly sized AFND samples" drawn from heterogeneous
  studies is largely answered by holding the source fixed.
- **The ancestry spread is the one the research question is about**, and the
  comparator (European Caucasian) is in the same registry as the underserved
  groups rather than a different country's blood-donor panel.
- **Sample sizes are two to five orders of magnitude above the pilot**
  (n=1,305). Allele-frequency uncertainty stops being a leading error term.
- **Complete two-field tables**, so no collapsing or imputation is needed.

## Resolved since the proposal

### 1. The citation is verified

Gragert L, Madbouly A, Freeman J, Maiers M. "Six-locus high resolution HLA
haplotype frequencies derived from mixed-resolution DNA typing for the entire
US donor registry." *Human Immunology* 2013; 1313–1320.
PMID 23806270, DOI 10.1016/j.humimm.2013.06.025 (via Europe PMC; PubMed
blocks automated access).

The match is decisive rather than circumstantial: the abstract states "Sample
sizes at the detailed race level range from **1,242,890 for European
Caucasian** to 1,376 Alaskan Native or Aleut", and AFND reports exactly
1,242,890 for `USA NMDP European Caucasian`. The paper describes 21 detailed
race subgroups, which is the set these nine are drawn from.

### 2. Two caveats the citation exposes

**The frequencies are EM-derived, not directly observed.** The paper computes
haplotype frequencies from *mixed-resolution* typing using an
expectation–maximization algorithm against the IMGT/HLA v3.4.0 allele list.
These are model estimates reconstructed from partly low-resolution data, not
counts of observed high-resolution genotypes. AFND's `calculatedFrequency`
field is null for these records, so the pipeline's derived-value check does
not catch it — the derivation happened upstream, before AFND.

**AFND's `sampleSize` overstates locus C coverage.** AFND reports
`sampleSize: 1242890` for European Caucasian at *every* locus, but the paper
states "Overall 25.8% of the individuals were typed at the C locus, and 5.2%
typed at the DQB1 locus, while **all individuals were typed for A, B, DRB1**".
So the C-locus table rests on roughly a quarter of the cohort plus imputation,
while carrying a sample size implying the whole cohort.

*Consequence:* keep **A, B and DRB1** as the primary loci, which is already
the plan and is exactly the set the paper typed completely. Treat locus C as
a sensitivity analysis only, and state its typing coverage when used. Do not
report C-locus sample sizes as AFND gives them.

### 3. The locus B truncation is negligible — bounded, not assumed

`scripts/bound_truncation.py` bounds the effect of the 17 unreachable alleles
over *every* completion consistent with what is known (17 non-negative
frequencies summing to the missing 0.00062), taking the two majorization
extremes: all mass on one allele, and mass split evenly.

| Quantity | Result |
|---|---|
| Width of the bound at locus B | 1.3 × 10⁻⁶ |
| Widest difference, any match count across A/B/DRB1 | 5.6 × 10⁻⁷ |
| P(6/6) | 0.00000267 under all three completions |

The truncation cannot move any match probability by more than about one part
in two million — four to five orders of magnitude below the effects the paper
discusses. **Decision: use the renormalised table.** Retrieval still refuses
it by default; `--accept-truncation` records it with `complete: false` and a
`truncation` block giving the declared and retrieved counts and the missing
mass, so it cannot be mistaken for a complete table later.

### 4. Ethnicity vocabulary

Default adopted: keep AFND's population names verbatim in the data and
receipts, so provenance is traceable, and use neutral descriptive wording in
the manuscript with an explicit mapping table. AFND's ethnicity field uses
dated terms ("Oriental", "Caucasoid") that should not appear in the prose.
Three distinct panels are labelled "Hispanic"; they are separate populations
and must not be pooled without saying so.

## Open problems — read before adopting

1. ~~**European Caucasian locus B is not retrievable.**~~ Resolved above:
   bounded at 5.6 × 10⁻⁷ and adopted with an explicit truncation record.
2. ~~**AFND records no publication for these.**~~ Resolved above: the citation
   is verified by an exact sample-size match. AFND's own `article` fields
   remain empty, so cite the paper directly rather than AFND's metadata.
3. **Registry ≠ population.** A bone-marrow registry is a volunteer donor
   panel, not a random sample of an ancestral population, and its composition
   reflects recruitment. This supports statements about *allele frequencies
   among registered donors*; it does not by itself support statements about
   donor-search success, which the ledger already flags as unsupported.
4. **Ethnic categories are the registry's self-reported ones**, not genetic
   ancestry, and "Hispanic" appears three times as distinct panels. How these
   map onto the paper's equity groups is a decision to state explicitly.
5. **Still no linkage disequilibrium.** These are per-locus frequencies.
   The independence assumption in the simulator is unchanged by this slate.

## Retrieval

Each population/locus fetches in one query, except where noted above:

```bash
PYTHONPATH=src .venv/bin/python -m hla_sim.afnd_api \
    --population-id 3214 --locus A --population "USA NMDP Korean" \
    --out-dir data/empirical/afnd_3214_A_<date>
```

Verified end to end for USA NMDP Korean locus A: 127 alleles, mass 1.0000.

`slate_survey.json` holds the machine-readable survey behind the table.
