"""Compare formulas with exhaustive ordered genotype draws, not copied formulas."""

from itertools import product

import numpy as np
import pytest

from hla_sim.exact import single_locus_distribution, multilocus_distribution, validate_dataset
from hla_sim.database import connect, import_dataset
from test_database import PILOT


@pytest.mark.parametrize("freqs", [[0.5, 0.5], [1.0], [0.1, 0.3, 0.6], [0, 0.4, 0.6]])
def test_exact_matches_exhaustive_enumeration(freqs):
    expected = np.zeros(3)
    for a, b, c, d in product(range(len(freqs)), repeat=4):
        patient, donor = [a, b], [c, d]
        matched = sum(min(patient.count(x), donor.count(x)) for x in set(patient))
        expected[matched] += freqs[a] * freqs[b] * freqs[c] * freqs[d]
    np.testing.assert_allclose(single_locus_distribution(freqs), expected, atol=1e-14)


def test_pdf_two_allele_benchmark():
    np.testing.assert_allclose(single_locus_distribution([0.5, 0.5]), [0.125, 0.5, 0.375])


def test_two_locus_convolution():
    expected = np.array([1, 8, 22, 24, 9]) / 64
    np.testing.assert_allclose(multilocus_distribution([[0.5, 0.5], [0.5, 0.5]]), expected)


def test_empirical_pilot_monte_carlo_agrees(tmp_path):
    conn = connect(tmp_path / "pilot.sqlite3")
    try:
        key = import_dataset(conn, PILOT / "manifest.json")
        assert validate_dataset(conn, key)["passed"]
    finally:
        conn.close()


# The manuscript's Methods state two per-locus closed forms and the appendix
# states the per-locus tolerance factorisation. Earlier drafts printed two
# expressions that were simply wrong (the displayed Pr(m=2) equated two unequal
# quantities, and Pr(m>=1) was given as 1-(1-sum f^2)^2, which it is not).
# These tests pin the published forms to the implementation.

@pytest.mark.parametrize("freqs", [[0.5, 0.5], [0.1, 0.3, 0.6], [0.2, 0.2, 0.25, 0.35]])
def test_published_full_match_closed_form(freqs):
    """Paper eq. (hwe-full): Pr(m=2) = 2(sum f^2)^2 - sum f^4."""
    f = np.asarray(freqs, dtype=float)
    expected = 2 * (f ** 2).sum() ** 2 - (f ** 4).sum()
    assert single_locus_distribution(f)[2] == pytest.approx(expected, abs=1e-14)


@pytest.mark.parametrize("freqs", [[0.5, 0.5], [0.1, 0.3, 0.6], [0.2, 0.2, 0.25, 0.35]])
def test_published_no_match_closed_form(freqs):
    """Paper eq. (hwe-none), conditioning on the patient's unordered genotype."""
    f = np.asarray(freqs, dtype=float)
    expected = sum(f[k] ** 2 * (1 - f[k]) ** 2 for k in range(len(f)))
    expected += sum(2 * f[k] * f[j] * (1 - f[k] - f[j]) ** 2
                    for k in range(len(f)) for j in range(k + 1, len(f)))
    assert single_locus_distribution(f)[0] == pytest.approx(expected, abs=1e-14)


def test_discarded_at_least_one_formula_is_not_the_probability():
    """Guard against reinstating 1-(1-sum f^2)^2, which an earlier draft printed."""
    f = np.asarray([0.1, 0.3, 0.6])
    truth = single_locus_distribution(f)[1:].sum()
    assert truth != pytest.approx(1 - (1 - (f ** 2).sum()) ** 2, abs=1e-6)


@pytest.mark.parametrize("freqs", [[0.1, 0.3, 0.6], [0.2, 0.2, 0.25, 0.35]])
def test_per_locus_tolerance_factorises(freqs):
    """Appendix A.2: per-locus tau factorises, and its endpoints pin to the pooled ones."""
    per_locus = single_locus_distribution(freqs)
    pooled = multilocus_distribution([freqs] * 3)

    # tau=0 demands every locus fully matched under either reading.
    assert np.prod([per_locus[2]] * 3) == pytest.approx(pooled[6], abs=1e-14)
    # tau=2 per locus demands nothing of any locus.
    assert np.prod([per_locus[0:].sum()] * 3) == pytest.approx(1.0, abs=1e-12)
    # And it is strictly more permissive than pooled in between.
    assert np.prod([per_locus[1:].sum()] * 3) > pooled[5:].sum()
