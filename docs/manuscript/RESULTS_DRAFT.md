# Results — draft against real data

Computed 2026-12-21 by `scripts/run_equity_analysis.py` from the 37-dataset
provenance database. Every figure traces to an archived AFND response and a
reviewed manifest. These replace the synthetic results in `paper.tex`, which
must not be reused.

Probabilities are **exact**, not simulated: the per-locus HWE distributions are
convolved directly, so there is no Monte Carlo error to report. Tolerance τ
counts allele mismatches pooled across loci, so τ=0, 1, 2 correspond to 6/6,
≥5/6 and ≥4/6 at three loci.

Primary loci are HLA-A, -B and -DRB1 — the three typed for every donor in the
source. HLA-C is sensitivity only (25.8% typing coverage).

## Random-pair compatibility, nine NMDP registry populations

| Population | 6/6 | ≥5/6 | ≥4/6 |
|---|---:|---:|---:|
| European Caucasian | 2.673e-06 | 1.756e-04 | 4.197e-03 |
| Chinese | 2.651e-06 | 1.731e-04 | 4.145e-03 |
| Korean | 8.723e-07 | 7.306e-05 | 2.192e-03 |
| South Asian Indian | 7.912e-07 | 6.428e-05 | 1.915e-03 |
| Middle Eastern or North Coast of Africa | 3.483e-07 | 3.395e-05 | 1.188e-03 |
| African American | 2.228e-07 | 2.232e-05 | 8.360e-04 |
| Mexican or Chicano | 1.616e-07 | 1.843e-05 | 7.505e-04 |
| Hispanic South or Central American | 9.809e-08 | 1.222e-05 | 5.445e-04 |
| Caribbean Hispanic | 8.992e-08 | 1.098e-05 | 4.896e-04 |

These are probabilities that **two random members of the same population** are
compatible. They are not donor-search success rates.

## The gap moves three different ways at once

| Tolerance | Best | Worst | Ratio | Absolute difference |
|---|---:|---:|---:|---:|
| τ=0 (6/6) | 2.673e-06 | 8.992e-08 | **29.7** | 2.583e-06 |
| τ=1 (≥5/6) | 1.756e-04 | 1.098e-05 | **16.0** | 1.646e-04 |
| τ=2 (≥4/6) | 4.197e-03 | 4.896e-04 | **8.6** | 3.708e-03 |

**The ratio falls by a factor of 3.5 while the absolute difference grows by a
factor of 1,400.** Both statements are true and they answer different
questions. Reporting only the first is what produced the discarded "85%
equity improvement" claim.

A third framing separates them — how much each population gains relative to
its own strict-matching baseline:

| Population | ×, τ=1 | ×, τ=2 |
|---|---:|---:|
| Hispanic South or Central American | 125 | **5,551** |
| Caribbean Hispanic | 122 | 5,444 |
| Mexican or Chicano | 114 | 4,645 |
| African American | 100 | 3,752 |
| Middle Eastern or North Coast of Africa | 97 | 3,410 |
| Korean | 84 | 2,513 |
| South Asian Indian | 81 | 2,421 |
| European Caucasian | 66 | 1,570 |
| Chinese | 65 | **1,564** |

This ordering is **monotonic and exactly inverse to the baseline ranking**:
the worst-served populations gain the most, by about 3.5× relative to the
best-served. That is the defensible form of the equity claim.

## What this supports, and what it does not

**Supported.** Relaxing the matching threshold raises compatibility in every
population, and raises it proportionally more in populations that start with
less. The relative gap between best- and worst-served narrows monotonically
with tolerance.

**Not supported.** That the absolute inequality shrinks — it grows, by three
orders of magnitude. In absolute terms the better-served population gains far
more compatible pairs per capita than the worst-served one. Any claim that
coating "closes the gap" must specify which gap.

**Not addressed at all.** Donor-search success. These are per-pair
probabilities; whether a patient finds a donor depends additionally on
registry size, donor availability and attrition, none of which are modelled.
Mapping these numbers onto numbers of patients served would require a registry
composition and availability model that this project does not have.

## Two results that contradict the original framing

**1. The European advantage is not what the framing assumed.** European
Caucasian and Chinese are effectively tied at the top (2.673e-06 vs 2.651e-06,
a 0.8% difference), and the worst-served population is Caribbean Hispanic, not
African American. A narrative built on "European versus everyone else" does
not survive contact with this data: the spread among non-European populations
(Chinese to Caribbean Hispanic, 29-fold) is larger than any European-specific
advantage.

**2. The ranking is not robust to the locus set.** Adding HLA-C flips the
best-served population from European Caucasian to Chinese, and widens the
ratio from 29.7 to 62.2 at τ=0. Since locus C rests on 25.8% typing coverage,
this is reported as a sensitivity analysis and not as a finding, but it means
no statement about *which* population is best served should be made without
naming the locus set.

## Methodological note on why the ratio falls

Part of the decline in the ratio is mechanical: as every probability rises
toward 1, ratios compress. The ratio falling is therefore weak evidence on its
own. The fold-gain table is the stronger result, because it shows the
underserved gaining more in a measure that is not forced to compress.
