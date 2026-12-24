"""Check the linkage-disequilibrium bound against enumeration, not against itself.

The bound claims to be a lower bound on the full-match probability. That claim
is what these tests exercise: on small haplotype worlds the true value is
enumerable, so the bound can be checked rather than asserted.
"""

import json
from collections import defaultdict
from itertools import product

import numpy as np
import pytest

from hla_sim.haplotypes import (
    enrichment_ratios,
    spearman,
    MAX_PAGE_SIZE,
    PERCENT,
    build_query,
    collapse,
    identical_pair_probability,
    independence_full_match,
    parse_response,
    table_from_response,
)


def enumerate_world(haplotypes: dict[tuple[str, ...], float]):
    """Return (P(same haplotype pair), P(same alleles at every locus)) exactly."""
    keys = list(haplotypes)
    p = [haplotypes[k] for k in keys]

    genotypes: dict[tuple[int, int], float] = defaultdict(float)
    for i, j in product(range(len(keys)), repeat=2):
        genotypes[tuple(sorted((i, j)))] += p[i] * p[j]

    pair_match = sum(v * v for v in genotypes.values())

    by_alleles: dict[tuple, float] = defaultdict(float)
    for (i, j), v in genotypes.items():
        signature = tuple(tuple(sorted((keys[i][locus], keys[j][locus])))
                          for locus in range(len(keys[0])))
        by_alleles[signature] += v
    allele_match = sum(v * v for v in by_alleles.values())
    return pair_match, allele_match


WORLDS = [
    {("A1", "B1"): 0.4, ("A2", "B2"): 0.3, ("A1", "B2"): 0.2, ("A2", "B1"): 0.1},
    {("A1", "B1"): 1.0},
    {("A1", "B1"): 0.5, ("A2", "B2"): 0.5},
    {("A1", "B1", "D1"): 0.25, ("A2", "B2", "D2"): 0.25,
     ("A1", "B2", "D1"): 0.25, ("A3", "B1", "D2"): 0.25},
]


@pytest.mark.parametrize("world", WORLDS)
def test_matches_enumerated_pair_coincidence(world):
    expected, _ = enumerate_world(world)
    assert identical_pair_probability(world) == pytest.approx(expected, abs=1e-14)


@pytest.mark.parametrize("world", WORLDS)
def test_is_a_lower_bound_on_the_allele_match(world):
    """Matching haplotype pairs implies matching alleles, never the reverse."""
    _, allele_match = enumerate_world(world)
    assert identical_pair_probability(world) <= allele_match + 1e-15


@pytest.mark.parametrize("world", WORLDS)
def test_dropping_haplotypes_can_only_lower_the_bound(world):
    """An incomplete table understates, which is what makes the subset usable."""
    full = identical_pair_probability(world)
    for drop in list(world):
        subset = {k: v for k, v in world.items() if k != drop}
        if subset:
            assert identical_pair_probability(subset) <= full + 1e-15


def test_linkage_disequilibrium_raises_the_match_above_independence():
    """A world in complete LD beats the independence prediction for it."""
    # Two haplotypes only: alleles are perfectly correlated across loci.
    world = {("A1", "B1"): 0.5, ("A2", "B2"): 0.5}
    bound = identical_pair_probability(world)
    # Marginal allele frequencies are 0.5/0.5 at both loci.
    marginals = [np.array([0.5, 0.5]), np.array([0.5, 0.5])]
    assert bound > independence_full_match(marginals)


def test_independence_full_match_multiplies_per_locus():
    freqs = [np.array([0.5, 0.5]), np.array([0.25, 0.75])]
    from hla_sim.exact import single_locus_distribution
    expected = np.prod([single_locus_distribution(f)[2] for f in freqs])
    assert independence_full_match(freqs) == pytest.approx(expected, abs=1e-15)


# --- collapsing six-locus records onto the analysis loci --------------------

def _record(haplotype, frequency, population="P"):
    return {"haplotype": haplotype, "frequency": frequency,
            "population": population, "sampleSize": 100}


def test_collapse_sums_haplotypes_sharing_the_kept_loci():
    records = [
        _record("A*01:01-B*08:01-C*07:01-DRB1*03:01", 1.0),
        _record("A*01:01-B*08:01-C*07:02-DRB1*03:01", 2.0),
        _record("A*02:01-B*08:01-C*07:01-DRB1*03:01", 4.0),
    ]
    out = collapse(records, ("A", "B", "DRB1"))
    assert out[("A*01:01", "B*08:01", "DRB1*03:01")] == pytest.approx(3.0 / PERCENT)
    assert out[("A*02:01", "B*08:01", "DRB1*03:01")] == pytest.approx(4.0 / PERCENT)


def test_collapse_drops_records_missing_a_locus_rather_than_imputing():
    records = [_record("A*01:01-B*08:01", 5.0),
               _record("A*01:01-B*08:01-DRB1*03:01", 1.0)]
    out = collapse(records, ("A", "B", "DRB1"))
    assert list(out) == [("A*01:01", "B*08:01", "DRB1*03:01")]


def test_collapse_requires_loci():
    with pytest.raises(ValueError):
        collapse([], ())


# --- responses --------------------------------------------------------------

def _payload(records, total_pages=1):
    return json.dumps({"content": records, "totalElements": len(records),
                       "totalPages": total_pages}).encode()


def test_parse_response_rejects_a_multi_page_result():
    """AFND serves page 1 for every page, so a slice would look complete."""
    with pytest.raises(ValueError, match="paging is broken"):
        parse_response(_payload([_record("A*01:01-B*08:01", 1.0)], total_pages=4))


def test_table_rejects_a_response_carrying_another_population():
    content = _payload([_record("A*01:01-B*08:01-DRB1*03:01", 1.0, "Other")])
    with pytest.raises(ValueError, match="did not isolate"):
        table_from_response("P", content, ("A", "B", "DRB1"))


def test_table_reports_coverage_mass_as_a_fraction():
    content = _payload([_record("A*01:01-B*08:01-DRB1*03:01", 25.0)])
    table = table_from_response("P", content, ("A", "B", "DRB1"))
    assert table.coverage_mass == pytest.approx(0.25)
    assert table.source_sha256


def test_build_query_rejects_an_oversize_page():
    with pytest.raises(ValueError):
        build_query("P", size=MAX_PAGE_SIZE + 1)


def test_identical_pair_probability_rejects_impossible_mass():
    with pytest.raises(ValueError, match="above one"):
        identical_pair_probability({("A",): 0.7, ("B",): 0.7})


# --- enrichment, the coverage-independent companion to the bound ------------

def test_enrichment_is_one_when_loci_are_independent():
    """Built from marginals by multiplication, every haplotype scores 1."""
    marginals = [{"A1": 0.6, "A2": 0.4}, {"B1": 0.5, "B2": 0.5}]
    observed = {(a, b): fa * fb
                for a, fa in marginals[0].items()
                for b, fb in marginals[1].items()}
    e = enrichment_ratios(observed, marginals)
    assert e["median"] == pytest.approx(1.0)
    assert e["min"] == pytest.approx(1.0)
    assert e["max"] == pytest.approx(1.0)


def test_enrichment_exceeds_one_under_linkage_disequilibrium():
    """Perfect correlation across loci doubles each surviving haplotype."""
    marginals = [{"A1": 0.5, "A2": 0.5}, {"B1": 0.5, "B2": 0.5}]
    observed = {("A1", "B1"): 0.5, ("A2", "B2"): 0.5}
    e = enrichment_ratios(observed, marginals)
    assert e["median"] == pytest.approx(2.0)


def test_enrichment_does_not_scale_with_how_many_haplotypes_are_seen():
    """The point of the ratio: a subset gives the same median as the whole."""
    marginals = [{"A1": 0.5, "A2": 0.5}, {"B1": 0.5, "B2": 0.5}]
    full = {("A1", "B1"): 0.5, ("A2", "B2"): 0.5}
    subset = {("A1", "B1"): 0.5}
    assert (enrichment_ratios(subset, marginals)["median"]
            == pytest.approx(enrichment_ratios(full, marginals)["median"]))


def test_enrichment_drops_haplotypes_whose_allele_is_absent():
    marginals = [{"A1": 1.0}, {"B1": 1.0}]
    observed = {("A1", "B1"): 0.5, ("A9", "B1"): 0.5}
    e = enrichment_ratios(observed, marginals)
    assert e["n_scored"] == 1 and e["n_dropped"] == 1


def test_enrichment_rejects_a_haplotype_of_the_wrong_width():
    with pytest.raises(ValueError, match="one allele per marginal"):
        enrichment_ratios({("A1",): 1.0}, [{"A1": 1.0}, {"B1": 1.0}])


def test_spearman_recovers_monotone_relationships():
    assert spearman([1, 2, 3, 4], [10, 20, 30, 40]) == pytest.approx(1.0)
    assert spearman([1, 2, 3, 4], [40, 30, 20, 10]) == pytest.approx(-1.0)
    # Monotone but not linear still ranks perfectly.
    assert spearman([1, 2, 3, 4], [1, 4, 9, 16]) == pytest.approx(1.0)


def test_spearman_rejects_mismatched_input():
    with pytest.raises(ValueError):
        spearman([1, 2, 3], [1, 2])
