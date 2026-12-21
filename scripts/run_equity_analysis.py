#!/usr/bin/env python3
"""Compute match probabilities and the equity gap from the imported data.

Replaces the synthetic analysis. Every number here is derived from the
provenance database, so each figure traces back to an archived AFND response
and a reviewed manifest.

The distribution over match counts is computed *exactly* by convolving the
per-locus HWE distributions, not by Monte Carlo. Simulation error is
therefore absent rather than bounded, and the only uncertainty left is in the
source frequencies and the modelling assumptions, both documented in
``docs/manuscript/LIMITATIONS_DRAFT.md``.

Tolerance ``tau`` counts *allele* mismatches pooled across loci, which is the
sense in which 6/6, 5/6 and 4/6 are used clinically: three loci contribute two
alleles each.

Primary analysis uses HLA-A, -B and -DRB1, the three loci the source typed for
every donor. HLA-C is reported separately as a sensitivity analysis because
only 25.8% of donors were typed there.

Both the ratio and the absolute difference between the best- and worst-served
populations are reported at every tolerance, because they can move in opposite
directions and the ratio alone has previously been over-read.

Usage::

    PYTHONPATH=src python scripts/run_equity_analysis.py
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
from hla_sim.exact import multilocus_distribution  # noqa: E402

PRIMARY_LOCI = ("A", "B", "DRB1")
SENSITIVITY_LOCI = ("A", "B", "C", "DRB1")
SLATE_PREFIX = "USA NMDP"


def population_tables(conn, loci: tuple[str, ...]) -> dict[str, dict[str, np.ndarray]]:
    """Return {population: {locus: renormalised frequency vector}}.

    Only populations carrying every requested locus are returned; a partial
    population would otherwise be silently compared against complete ones.
    """
    rows = conn.execute(
        "SELECT dataset_id, population, locus FROM datasets WHERE population LIKE ?",
        (f"{SLATE_PREFIX}%",),
    ).fetchall()
    by_pop: dict[str, dict[str, str]] = {}
    for dataset_id, population, locus in rows:
        by_pop.setdefault(population, {})[locus] = dataset_id

    tables: dict[str, dict[str, np.ndarray]] = {}
    for population, found in by_pop.items():
        if not all(locus in found for locus in loci):
            continue
        tables[population] = {}
        for locus in loci:
            table = load_dataset(conn, found[locus])
            freqs = np.asarray(table.freqs, dtype=float)
            tables[population][locus] = freqs / freqs.sum()
    return tables


def match_profile(freqs_by_locus: dict[str, np.ndarray],
                  loci: tuple[str, ...]) -> dict[str, float]:
    """Exact P(allele mismatches <= tau) for tau = 0, 1, 2."""
    dist = multilocus_distribution([freqs_by_locus[locus] for locus in loci])
    max_alleles = 2 * len(loci)
    return {
        f"tau{tau}": float(dist[max_alleles - tau:].sum())
        for tau in (0, 1, 2)
    }


def summarise(tables: dict[str, dict[str, np.ndarray]],
              loci: tuple[str, ...]) -> dict:
    """Per-population probabilities plus the gap between best and worst."""
    per_pop = {
        population: match_profile(freqs, loci)
        for population, freqs in tables.items()
    }
    gaps = {}
    for tau in (0, 1, 2):
        key = f"tau{tau}"
        values = {p: v[key] for p, v in per_pop.items()}
        best = max(values, key=values.get)
        worst = min(values, key=values.get)
        gaps[key] = {
            "best_population": best,
            "best": values[best],
            "worst_population": worst,
            "worst": values[worst],
            "ratio": values[best] / values[worst] if values[worst] > 0 else float("inf"),
            "absolute_difference": values[best] - values[worst],
        }

    # Fold gain from strict matching to each tolerance, per population. The
    # ratio and the absolute difference answer different questions and move in
    # opposite directions here; this is the third framing, and the only one
    # that asks whether relaxing the threshold helps the underserved *more*.
    gain = {
        population: {
            f"tau{tau}": (probs[f"tau{tau}"] / probs["tau0"]
                          if probs["tau0"] > 0 else float("inf"))
            for tau in (1, 2)
        }
        for population, probs in per_pop.items()
    }
    return {"loci": list(loci), "per_population": per_pop, "gap": gaps,
            "fold_gain_vs_strict": gain}


def report(title: str, result: dict) -> None:
    loci = "/".join(result["loci"])
    n = 2 * len(result["loci"])
    print(f"\n{title}  (loci {loci}; tolerance in allele mismatches out of {n})")
    print(f"  {'population':<46}{f'{n}/{n}':>12}{f'{n-1}/{n}':>12}{f'{n-2}/{n}':>12}")
    ordered = sorted(result["per_population"].items(),
                     key=lambda kv: -kv[1]["tau0"])
    for population, probs in ordered:
        print(f"  {population:<46}{probs['tau0']:>12.3e}{probs['tau1']:>12.3e}"
              f"{probs['tau2']:>12.3e}")

    print(f"\n  {'tolerance':<12}{'best':>12}{'worst':>12}{'ratio':>10}"
          f"{'absolute diff':>16}")
    for tau in (0, 1, 2):
        g = result["gap"][f"tau{tau}"]
        print(f"  tau={tau:<9}{g['best']:>12.3e}{g['worst']:>12.3e}"
              f"{g['ratio']:>10.2f}{g['absolute_difference']:>16.3e}")
    g0 = result["gap"]["tau0"]
    print(f"\n  best served:  {g0['best_population']}")
    print(f"  worst served: {g0['worst_population']}")

    print(f"\n  fold gain relative to strict matching")
    print(f"  {'population':<46}{'tau=1':>12}{'tau=2':>12}")
    for population, g in sorted(result["fold_gain_vs_strict"].items(),
                                key=lambda kv: -kv[1]["tau2"]):
        print(f"  {population:<46}{g['tau1']:>12.0f}x{g['tau2']:>11.0f}x")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", type=Path, default=PROJECT_ROOT / "data" / "immu.sqlite3")
    parser.add_argument("--out", type=Path,
                        default=PROJECT_ROOT / "data" / "derived" / "equity_results.json")
    args = parser.parse_args()

    conn = connect(args.db)
    primary = summarise(population_tables(conn, PRIMARY_LOCI), PRIMARY_LOCI)
    report("PRIMARY", primary)

    sensitivity = summarise(population_tables(conn, SENSITIVITY_LOCI), SENSITIVITY_LOCI)
    report("SENSITIVITY — adds HLA-C, typed in only 25.8% of donors", sensitivity)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(
        {"primary": primary, "sensitivity_with_C": sensitivity}, indent=2) + "\n")
    print(f"\nwrote {args.out.relative_to(PROJECT_ROOT)}")

    print("\nReading: these are random-pair compatibility probabilities under "
          "HWE and\nlocus independence. They are not donor-search success "
          "rates, which also\ndepend on registry size, donor availability and "
          "attrition.")


if __name__ == "__main__":
    main()
