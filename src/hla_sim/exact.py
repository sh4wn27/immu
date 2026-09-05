"""Exact HWE pair compatibility, independently of Monte Carlo sampling."""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
from pathlib import Path

import numpy as np

from . import SEED


def single_locus_distribution(freqs: np.ndarray) -> np.ndarray:
    """Return P(m=0), P(m=1), P(m=2) for independent HWE diploids.

    Uses the benchmark in the research review, page 8. The heterozygous
    sum is evaluated one row at a time to avoid a quadratic-size array.
    """
    f = np.asarray(freqs, dtype=float)
    if (f.ndim != 1 or not f.size or not np.isfinite(f).all()
            or (f < 0).any() or not np.isclose(f.sum(), 1, rtol=0, atol=1e-12)):
        raise ValueError("Expected a finite, nonnegative frequency vector summing to one")
    p2 = 2 * np.sum(f ** 2) ** 2 - np.sum(f ** 4)
    p0 = np.sum(f ** 2 * (1 - f) ** 2)
    for i, fi in enumerate(f):
        fj = f[i + 1:]
        p0 += np.sum(2 * fi * fj * (1 - fi - fj) ** 2)
    return np.array([p0, 1 - p0 - p2, p2]).clip(0, 1)


def multilocus_distribution(frequencies: list[np.ndarray]) -> np.ndarray:
    """Convolve match counts assuming independence between loci (not LD)."""
    if not frequencies:
        raise ValueError("At least one locus is required")
    result = np.array([1.0])
    for freqs in frequencies:
        result = np.convolve(result, single_locus_distribution(freqs))
    return result


def validate_dataset(conn, dataset_id: str, n_pairs: int = 100_000, seed: int = SEED) -> dict:
    """Compare all three match states against a predeclared five-SE MC bound.

    The bound measures simulation error only, not uncertainty in the source
    frequencies or the biological assumptions.
    """
    from .database import load_dataset
    from .simulate import sample_individuals, match_count_per_pair

    if n_pairs < 1:
        raise ValueError("n_pairs must be positive")
    table = load_dataset(conn, dataset_id)
    exact = single_locus_distribution(table.freqs)
    rng = np.random.default_rng(seed)
    counts = match_count_per_pair(sample_individuals(table, n_pairs, rng),
                                  sample_individuals(table, n_pairs, rng))
    observed = np.bincount(counts, minlength=3) / n_pairs
    tolerance = 5 * np.sqrt(exact * (1 - exact) / n_pairs) + 1 / n_pairs
    positive = table.freqs[table.freqs > 0]
    manifest_json = conn.execute("SELECT manifest_json FROM datasets WHERE dataset_id=?", (dataset_id,)).fetchone()[0]
    return dict(dataset_id=dataset_id, population=table.population, locus=table.locus,
                manifest_sha256=hashlib.sha256(manifest_json.encode()).hexdigest(),
                python_version=platform.python_version(), numpy_version=np.__version__,
                n_pairs=n_pairs, seed=seed, exact=exact.tolist(), monte_carlo=observed.tolist(),
                tolerance=tolerance.tolist(), passed=bool((abs(observed - exact) <= tolerance).all()),
                entropy_bits=float(-np.sum(positive * np.log2(positive))),
                interpretation="Single-locus random-pair compatibility under HWE; not registry availability")


def main() -> None:
    """Validate an imported empirical dataset and optionally save the report."""
    from .database import DEFAULT_DB, connect

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset_id")
    parser.add_argument("--db", type=Path, default=DEFAULT_DB)
    parser.add_argument("--pairs", type=int, default=100_000)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    conn = connect(args.db)
    try:
        report = validate_dataset(conn, args.dataset_id, args.pairs)
    finally:
        conn.close()
    encoded = json.dumps(report, indent=2) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(encoded)
    print(encoded)
    if not report["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
