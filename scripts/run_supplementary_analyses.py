#!/usr/bin/env python3
"""Regenerate the supplementary analyses from the imported real data.

The committed supplementary material predates the real data. Its numbers come
from the discarded synthetic tables (``data/derived/*.csv``, April 2026, six
invented populations) and contradict the current Results: the alternative-tau
appendix, for instance, reports a pooled disparity ratio of 10.4 at tau=1,
derived from a strict-match probability of 1.08% that the real data puts at
2.7e-06. This script recomputes both surviving supplementary analyses against
the provenance database, so the appendix traces back to archived AFND
responses like the rest of the paper.

Two analyses are regenerated:

``validation``
    The retained Monte Carlo sampler against the exact closed form, at every
    (population, locus) cell of the primary slate. The main text now reports
    exact convolution, so this is an implementation check on the sampler
    rather than a bound on any reported number -- which is precisely the claim
    the Methods section makes for it.

``alt_tau``
    Per-locus tolerance against tolerance pooled across loci, computed
    exactly. Under a per-locus definition the requirement factorises, so
    P = prod_l P(m_l >= 2 - tau); no sampling step is involved.

The convergence appendix is deliberately not regenerated. It reported the
standard error of a Monte Carlo estimator as a function of the pair count N,
which was meaningful only while the headline numbers came from sampling. They
are now exact, so there is no N and no simulation error to converge.

Usage::

    PYTHONPATH=src python scripts/run_supplementary_analyses.py
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from hla_sim.database import connect, load_dataset  # noqa: E402
from hla_sim.exact import (  # noqa: E402
    multilocus_distribution,
    single_locus_distribution,
    validate_dataset,
)

PRIMARY_LOCI = ("A", "B", "DRB1")
SLATE_PREFIX = "USA NMDP"
N_PAIRS = 100_000


def slate_datasets(conn) -> dict[str, dict[str, str]]:
    """Return {population: {locus: dataset_id}} for complete primary-slate rows."""
    rows = conn.execute(
        "SELECT dataset_id, population, locus FROM datasets WHERE population LIKE ?",
        (f"{SLATE_PREFIX}%",),
    ).fetchall()
    found: dict[str, dict[str, str]] = {}
    for dataset_id, population, locus in rows:
        found.setdefault(population, {})[locus] = dataset_id
    return {
        population: ids
        for population, ids in found.items()
        if all(locus in ids for locus in PRIMARY_LOCI)
    }


def run_validation(conn, datasets: dict[str, dict[str, str]]) -> dict:
    """Monte Carlo against the closed form at every primary (population, locus)."""
    cells = []
    for population in sorted(datasets):
        for locus in PRIMARY_LOCI:
            report = validate_dataset(conn, datasets[population][locus],
                                      n_pairs=N_PAIRS)
            exact = np.asarray(report["exact"])
            observed = np.asarray(report["monte_carlo"])
            cells.append({
                "population": population,
                "locus": locus,
                "exact_full_match": float(exact[2]),
                "monte_carlo_full_match": float(observed[2]),
                "max_abs_discrepancy": float(np.abs(observed - exact).max()),
                "passed": bool(report["passed"]),
                "entropy_bits": report["entropy_bits"],
            })
    discrepancies = [cell["max_abs_discrepancy"] for cell in cells]
    return {
        "n_cells": len(cells),
        "n_pairs": N_PAIRS,
        "all_passed": all(cell["passed"] for cell in cells),
        "max_abs_discrepancy": max(discrepancies),
        "max_abs_discrepancy_pp": max(discrepancies) * 100,
        "worst_cell": max(cells, key=lambda c: c["max_abs_discrepancy"]),
        "cells": cells,
    }


def run_alt_tau(conn, datasets: dict[str, dict[str, str]]) -> dict:
    """Exact per-locus tolerance beside tolerance pooled across loci."""
    per_population = {}
    for population in sorted(datasets):
        tables = []
        for locus in PRIMARY_LOCI:
            freqs = np.asarray(load_dataset(conn, datasets[population][locus]).freqs,
                               dtype=float)
            tables.append(freqs / freqs.sum())
        per_locus_dists = [single_locus_distribution(f) for f in tables]
        pooled_dist = multilocus_distribution(tables)
        max_alleles = 2 * len(PRIMARY_LOCI)

        entry = {}
        for tau in (0, 1, 2):
            pooled = float(pooled_dist[max_alleles - tau:].sum())
            # Per-locus: every locus must clear 2 - tau matches on its own, and
            # loci are modelled as independent, so the requirement factorises.
            threshold = 2 - tau
            per_locus = float(np.prod([d[threshold:].sum() for d in per_locus_dists]))
            entry[f"tau{tau}"] = {"pooled": pooled, "per_locus": per_locus}
        per_population[population] = entry

    gaps = {}
    for tau in (0, 1, 2):
        key = f"tau{tau}"
        for definition in ("pooled", "per_locus"):
            values = {p: v[key][definition] for p, v in per_population.items()}
            best, worst = max(values.values()), min(values.values())
            gaps.setdefault(key, {})[definition] = {
                "best": best,
                "worst": worst,
                "ratio": best / worst if worst > 0 else float("inf"),
            }
    return {"loci": list(PRIMARY_LOCI), "per_population": per_population,
            "gap": gaps}


def report_validation(result: dict) -> None:
    print(f"\nVALIDATION — retained Monte Carlo vs exact closed form "
          f"({result['n_cells']} cells, N={result['n_pairs']:,} pairs)")
    print(f"  {'population':<46}{'locus':>6}{'exact P(2/2)':>14}"
          f"{'MC P(2/2)':>12}{'max |diff| pp':>15}")
    for cell in result["cells"]:
        print(f"  {cell['population']:<46}{cell['locus']:>6}"
              f"{cell['exact_full_match']:>14.3e}"
              f"{cell['monte_carlo_full_match']:>12.3e}"
              f"{cell['max_abs_discrepancy'] * 100:>15.4f}")
    worst = result["worst_cell"]
    print(f"\n  all cells within their 5-SE bound: {result['all_passed']}")
    print(f"  largest discrepancy: {result['max_abs_discrepancy_pp']:.4f} "
          f"percentage points ({worst['population']}, HLA-{worst['locus']})")


def report_alt_tau(result: dict) -> None:
    print("\nALTERNATIVE TOLERANCE DEFINITION — per-locus vs pooled (exact)")
    print(f"  {'population':<46}" + "".join(
        f"{f'tau={tau} {d}':>16}" for tau in (1, 2) for d in ("pooled", "per-locus")))
    for population, entry in sorted(result["per_population"].items(),
                                    key=lambda kv: -kv[1]["tau0"]["pooled"]):
        print(f"  {population:<46}" + "".join(
            f"{entry[f'tau{tau}'][d]:>16.3e}"
            for tau in (1, 2) for d in ("pooled", "per_locus")))
    print(f"\n  {'tolerance':<12}{'pooled ratio':>16}{'per-locus ratio':>18}")
    for tau in (0, 1, 2):
        g = result["gap"][f"tau{tau}"]
        print(f"  tau={tau:<9}{g['pooled']['ratio']:>16.2f}"
              f"{g['per_locus']['ratio']:>18.2f}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", type=Path,
                        default=PROJECT_ROOT / "data" / "immu.sqlite3")
    parser.add_argument("--out", type=Path,
                        default=PROJECT_ROOT / "data" / "derived"
                        / "supplementary_results.json")
    args = parser.parse_args()

    conn = connect(args.db)
    try:
        datasets = slate_datasets(conn)
        if not datasets:
            raise SystemExit("No complete primary-slate populations in the database")
        validation = run_validation(conn, datasets)
        alt_tau = run_alt_tau(conn, datasets)
    finally:
        conn.close()

    report_validation(validation)
    report_alt_tau(alt_tau)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(
        {"validation": validation, "alt_tau": alt_tau}, indent=2) + "\n")
    print(f"\nwrote {args.out.relative_to(PROJECT_ROOT)}")

    if not validation["all_passed"]:
        raise SystemExit("At least one validation cell exceeded its 5-SE bound")


if __name__ == "__main__":
    main()
