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
