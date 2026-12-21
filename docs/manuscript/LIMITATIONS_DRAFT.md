# Limitations — draft for the real-data rewrite

Drafted December 21, 2026 against the USA NMDP slate. These replace the
limitations of the synthetic-data draft, which should not be reused.

## 1. A registry is not a population

The nine cohorts are volunteer donor panels from the Be The Match registry,
not random samples of ancestral populations. Who joins a marrow registry is
shaped by recruitment campaigns, geography, age eligibility and outreach to
particular communities. Allele frequencies estimated here therefore describe
*registered donors in each self-reported race category*, and generalise to
the underlying populations only to the degree that registration is
independent of HLA type — which is plausible but untested.

This bounds what the results can claim. They support statements about the
genetic structure of the donor pool. They do not, on their own, support
statements about any individual patient's probability of finding a donor,
which depends additionally on registry size, donor availability at the time
of search, and attrition — none of which are modelled here.

## 2. The frequencies are model estimates, not observed genotypes

Gragert et al. (2013) derive these frequencies from *mixed-resolution* typing
using an expectation–maximization algorithm against IMGT/HLA v3.4.0. Many
contributing donors were typed at low or intermediate resolution, and the
high-resolution allele frequencies are reconstructed rather than observed.
Two consequences follow. Rare alleles are estimated with more uncertainty
than their reported precision suggests, and the estimates inherit the allele
list and ambiguity structure of the 2013 IMGT/HLA release, which has since
been superseded.

## 3. Locus coverage is uneven, and the reported sample sizes hide it

All donors were typed at A, B and DRB1; only 25.8% were typed at C and 5.2%
at DQB1. AFND nevertheless reports the full cohort size at every locus. The
primary analysis therefore uses A, B and DRB1 only. Where locus C appears, it
is a sensitivity analysis, and its effective typing coverage is stated rather
than the cohort size.

## 4. One locus is truncated by a data-access limit

AFND caps any query at 500 records and its pagination is non-functional, so
17 of the 517 alleles for European Caucasian at locus B could not be
retrieved. The missing mass is 0.00062. The effect on any reported match
probability is bounded at 5.6 × 10⁻⁷ over every completion consistent with
the missing alleles' total (`scripts/bound_truncation.py`), which is
negligible at the precision reported here. The table is used renormalised and
is recorded as incomplete in its provenance receipt.

## 5. Loci are treated as independent; HLA is not

Match counts are convolved across loci under an independence assumption.
HLA loci are in strong linkage disequilibrium, so this is wrong in a known
direction: it understates the probability of a full match in populations with
common extended haplotypes, which are better characterised in European
cohorts than in others. The published source contains six-locus *haplotype*
frequencies that would remove this assumption; incorporating them is the
clearest available improvement and is not done here.

## 6. Race and ethnicity categories are self-reported administrative labels

The categories are the registry's own, collected at recruitment. They are not
genetic ancestry, their boundaries are inconsistent (three distinct panels are
labelled "Hispanic"), and AFND's ethnicity vocabulary includes dated terms.
Treating them as proxies for ancestry is a simplification that the equity
argument depends on, and it should be read as describing administrative
categories rather than biological groups.

## 7. The coating tolerance parameter remains an abstraction

No published measurement maps stealth-coating efficacy onto a number of
tolerable allele mismatches. Results are reported across tau in {0, 1, 2}
rather than at a calibrated value, and no claim is made that any particular
tau is achievable.
