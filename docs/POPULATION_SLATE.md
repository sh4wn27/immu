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

## Open problems — read before adopting

1. **European Caucasian locus B is not retrievable.** It has 517 positive
   alleles against a hard API ceiling of 500 records per query, and AFND's
   pagination does not work, so the remaining 17 cannot be fetched. Retrieval
   refuses this locus rather than writing 500 alleles as if complete. The
   missing mass is 0.000615 — small, and *within* `validate_frequencies`'s
   0.001 rounding tolerance, which means it would pass validation silently if
   forced through. It should not be forced through without a decision.
   Options: (a) ask AFND for the full table or a bulk download, (b) use a
   different European population for all four loci, (c) document the
   truncation and renormalize, which slightly reduces the rare-allele tail for
   the one population the equity comparison is measured *against*.
2. **AFND records no publication for these.** The `article` fields are empty;
   provenance is the registry submission and a contact address. The underlying
   NMDP frequencies are published (Gragert et al., *Human Immunology*, 2013),
   but that citation must be verified against these exact AFND records before
   the manuscript claims it. The ledger's "prefer a published source" is not
   satisfied by AFND's metadata alone.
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
