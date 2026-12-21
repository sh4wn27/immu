#!/usr/bin/env python3
"""Bound the effect of AFND's unreachable alleles on match probabilities.

``USA NMDP European Caucasian`` at locus B has 517 positive alleles, but
AFND caps any query at 500 records and its pagination does not work, so 17
alleles holding 0.00062 of the mass cannot be retrieved. That population is
the comparator for the entire equity question, so the size of the resulting
error has to be a number rather than an assurance.

The retrieved 500 are an arbitrary subset: the smallest retrieved frequency
(1e-07) is far below the missing alleles' mean (3.6e-05), so the missing
alleles are *not* simply the rarest and no ordering assumption is available.
The bound is therefore taken over every completion consistent with what is
known: 17 non-negative frequencies summing to the missing mass.

Because the match statistics are Schur-convex in the frequency vector, the
extremes are the two endpoints of majorization:

``concentrated``
    One allele holds the entire missing mass; the other 16 are ~0. Maximises
    the missing alleles' contribution to matching.
``dispersed``
    All 17 share the missing mass equally. Minimises it.

Reporting both, alongside the renormalised table actually used, brackets the
true value. Usage::

    PYTHONPATH=src python scripts/bound_truncation.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from hla_sim.exact import multilocus_distribution, single_locus_distribution  # noqa: E402

TRUNCATED_LOCUS = "B"
POPULATION = "USA NMDP European Caucasian"
POPULATION_ID = "3210"
N_MISSING = 17


def read_table(path: Path) -> np.ndarray:
    """Return the frequency column of a snapshot's TSV, renormalised to one."""
    rows = [line.split("\t") for line in path.read_text().splitlines()[1:] if line]
    freqs = np.array([float(r[1]) for r in rows], dtype=float)
    return freqs / freqs.sum()


def completions(retrieved: np.ndarray, missing_mass: float) -> dict[str, np.ndarray]:
    """Return the renormalised table and the two majorization extremes."""
    if missing_mass < 0:
        raise ValueError("Missing mass cannot be negative")
    return {
        "renormalised": retrieved / retrieved.sum(),
        "concentrated": np.append(retrieved, [missing_mass] + [0.0] * (N_MISSING - 1)),
        "dispersed": np.append(retrieved, [missing_mass / N_MISSING] * N_MISSING),
    }


def describe(label: str, dist: np.ndarray) -> None:
    print(f"  {label:<14} P(0)={dist[0]:.8f}  P(1)={dist[1]:.8f}  P(2)={dist[2]:.8f}")


def main() -> None:
    empirical = PROJECT_ROOT / "data" / "empirical"
    raw = json.load(open("/tmp/eurcauc_B_truncated.json"))
    retrieved = np.array([r["geneFrequency"] for r in raw["content"]], dtype=float)
    total_declared = raw["totalElements"]
    missing_mass = 1.0 - retrieved.sum()

    print(f"{POPULATION}, locus {TRUNCATED_LOCUS}")
    print(f"  retrieved {len(retrieved)} of {total_declared} alleles; "
          f"missing mass {missing_mass:.8f}\n")

    print("Single-locus match distribution at locus B:")
    dists = {}
    for label, freqs in completions(retrieved, missing_mass).items():
        dists[label] = single_locus_distribution(freqs / freqs.sum())
        describe(label, dists[label])

    spread = max(abs(dists["concentrated"][k] - dists["dispersed"][k]) for k in range(3))
    print(f"\n  width of the bound at locus B: {spread:.3e}")

    # Propagate through the three primary loci, using the real A and DRB1
    # tables for this population so the figure is the one the paper reports.
    others = []
    for locus in ("A", "DRB1"):
        matches = sorted(empirical.glob(f"afnd_{POPULATION_ID}_{locus}_*/frequencies.tsv"))
        if not matches:
            print(f"\n  (no snapshot for locus {locus}; skipping the 6/6 figure)")
            return
        others.append(read_table(matches[-1]))

    print("\nSix-of-six strict match across A, B, DRB1:")
    results = {}
    for label, freqs in completions(retrieved, missing_mass).items():
        full = multilocus_distribution([others[0], freqs / freqs.sum(), others[1]])
        results[label] = full
        print(f"  {label:<14} P(6/6)={full[6]:.8f}  P(>=5/6)={full[5:].sum():.8f}  "
              f"P(>=4/6)={full[4:].sum():.8f}")

    worst = max(
        abs(results["concentrated"][k] - results["dispersed"][k])
        for k in range(len(results["concentrated"]))
    )
    p66 = [results[k][6] for k in results]
    print(f"\n  P(6/6) spans {min(p66):.8f} - {max(p66):.8f}")
    print(f"  widest difference across all match counts: {worst:.3e}")
    print("\nInterpretation: the interval above is the complete range the 17 "
          "unreachable\nalleles can produce. Compare it against the effect "
          "sizes the paper claims\nbefore deciding whether the truncation "
          "needs resolving.")


if __name__ == "__main__":
    main()
