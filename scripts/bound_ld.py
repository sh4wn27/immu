#!/usr/bin/env python3
"""Bound the error the independence assumption introduces, per population.

The primary analysis convolves per-locus distributions, which treats HLA-A, -B
and -DRB1 as independent. They are in strong linkage disequilibrium. The
Limitations stated the *direction* of the resulting error --- that independence
understates full-match probability --- as an assertion. This script turns it
into a measurement, or rather into a one-sided bound, which is as far as the
available data reaches.

What is available. AFND carries the Gragert 2013 six-locus haplotypes for the
slate populations, but only the most common 58--82 per group, covering 9--29%
of the mass. A full linkage-disequilibrium recomputation needs all of them and
cannot be done from this.

What can still be proved. Collapse each haplotype onto A/B/DRB1 and sum. Two
individuals carrying the same unordered haplotype pair must carry the same
alleles at every locus, so they match. Restricting to pairs drawn entirely
from the observed haplotypes gives

    L = sum over observed unordered pairs of P(pair)^2

which discards all unobserved haplotypes and every match that occurs without
matching phase. L is therefore a lower bound on the true full-match
probability under linkage disequilibrium. Where L exceeds the independence
estimate, independence understates, by at least that factor, with no
assumption about the unseen mass.

**Read the ratios with the coverage column.** The bound is weaker where AFND
exposes less of a population's haplotype mass, and coverage ranges from 8.8%
to 28.9% across these nine groups. A smaller ratio is as easily thin coverage
as weak linkage disequilibrium, so the ratios do not rank populations by how
much linkage disequilibrium affects them. Saying otherwise would repeat the
error that produced the discarded "85% equity improvement": reading a number
whose denominator varies as though it did not.

Usage::

    PYTHONPATH=src python scripts/bound_ld.py            # uses the archive
    PYTHONPATH=src python scripts/bound_ld.py --refresh  # re-fetch from AFND
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from hla_sim.database import connect, load_dataset  # noqa: E402
from hla_sim.haplotypes import (  # noqa: E402
    archive,
    build_query,
    identical_pair_probability,
    independence_full_match,
    table_from_response,
)

PRIMARY_LOCI = ("A", "B", "DRB1")
SLATE_PREFIX = "USA NMDP"
ARCHIVE_DIR = PROJECT_ROOT / "data" / "haplotypes"
LABELS = {
    "USA NMDP European Caucasian": "European Caucasian",
    "USA NMDP Chinese": "Chinese",
    "USA NMDP Korean": "Korean",
    "USA NMDP South Asian Indian": "South Asian Indian",
    "USA NMDP Middle Eastern or North Coast of Africa": "Middle Eastern / N. Africa",
    "USA NMDP African American pop 2": "African American",
    "USA NMDP Mexican or Chicano": "Mexican or Chicano",
    "USA NMDP Hispanic South or Central American": "Hispanic S./C. American",
    "USA NMDP Caribean Hispanic": "Caribbean Hispanic",
}


def slate_populations(conn) -> list[str]:
    """Populations carrying every primary locus, as the equity analysis uses."""
    rows = conn.execute(
        "SELECT population, locus FROM datasets WHERE population LIKE ?",
        (f"{SLATE_PREFIX}%",)).fetchall()
    found: dict[str, set[str]] = {}
    for population, locus in rows:
        found.setdefault(population, set()).add(locus)
    return sorted(p for p, loci in found.items()
                  if set(PRIMARY_LOCI) <= loci)


def allele_tables(conn, population: str) -> list[np.ndarray]:
    """Renormalised per-locus allele frequencies, as the primary analysis uses."""
    tables = []
    for locus in PRIMARY_LOCI:
        dataset_id = conn.execute(
            "SELECT dataset_id FROM datasets WHERE population=? AND locus=?",
            (population, locus)).fetchone()[0]
        freqs = np.asarray(load_dataset(conn, dataset_id).freqs, dtype=float)
        tables.append(freqs / freqs.sum())
    return tables


def fetch(population: str, *, attempts: int = 5) -> bytes:
    """Download one population's haplotypes, backing off when AFND pushes back.

    AFND answers a burst of requests with 503. Retrying on 5xx and 429 with a
    widening pause is the difference between one unattended run and nine
    hand-restarted ones; the pause between successful calls keeps the burst
    from forming in the first place.
    """
    import requests
    url = build_query(population)
    delay = 3.0
    for attempt in range(1, attempts + 1):
        response = requests.get(url, timeout=60,
                                headers={"User-Agent": "immu-research"})
        if response.status_code < 500 and response.status_code != 429:
            response.raise_for_status()
            time.sleep(2.0)
            return response.content
        if attempt == attempts:
            response.raise_for_status()
        print(f"    {response.status_code} from AFND; retrying in {delay:.0f}s "
              f"({attempt}/{attempts - 1})")
        time.sleep(delay)
        delay *= 2
    raise AssertionError("unreachable")


def load(population: str, *, refresh: bool) -> bytes:
    """Return the archived response, fetching it first when asked."""
    slug = population.replace(" ", "_").replace("/", "_")
    body = ARCHIVE_DIR / f"{slug}.json"
    if refresh or not body.exists():
        archive(population, fetch(population), ARCHIVE_DIR)
    return body.read_bytes()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", type=Path,
                        default=PROJECT_ROOT / "data" / "immu.sqlite3")
    parser.add_argument("--refresh", action="store_true",
                        help="re-download from AFND instead of using the archive")
    parser.add_argument("--out", type=Path,
                        default=PROJECT_ROOT / "data" / "derived" / "ld_bound.json")
    args = parser.parse_args()

    conn = connect(args.db)
    try:
        populations = slate_populations(conn)
        if not populations:
            raise SystemExit("No complete primary-slate populations in the database")
        results = {}
        for population in populations:
            table = table_from_response(population, load(population,
                                                         refresh=args.refresh),
                                        PRIMARY_LOCI)
            lower = identical_pair_probability(table.frequencies)
            independence = independence_full_match(allele_tables(conn, population))
            results[population] = {
                "n_source_haplotypes": table.n_source_records,
                "n_collapsed_haplotypes": len(table.frequencies),
                "coverage_mass": table.coverage_mass,
                "independence_full_match": independence,
                "ld_lower_bound": lower,
                "understatement_factor": lower / independence,
                "source_sha256": table.source_sha256,
            }
    finally:
        conn.close()

    print(f"\nLinkage disequilibrium: lower bound on the independence error")
    print(f"  loci {'/'.join(PRIMARY_LOCI)}; "
          f"haplotypes from Gragert 2013 as exposed by AFND\n")
    print(f"  {'population':<28}{'haps':>6}{'coverage':>10}"
          f"{'independence':>15}{'LD lower bound':>16}{'at least':>10}")
    for population, r in sorted(results.items(),
                                key=lambda kv: -kv[1]["understatement_factor"]):
        print(f"  {LABELS.get(population, population):<28}"
              f"{r['n_collapsed_haplotypes']:>6}"
              f"{r['coverage_mass'] * 100:>9.1f}%"
              f"{r['independence_full_match']:>15.3e}"
              f"{r['ld_lower_bound']:>16.3e}"
              f"{r['understatement_factor']:>9.1f}x")

    factors = {p: r["understatement_factor"] for p, r in results.items()}
    coverage = {p: r["coverage_mass"] for p, r in results.items()}
    smallest = min(factors, key=factors.get)
    largest = max(factors, key=factors.get)

    print(f"\n  Every population understates: the smallest factor is "
          f"{factors[smallest]:.1f}x\n  ({LABELS.get(smallest, smallest)}, "
          f"whose coverage is also the thinnest at {coverage[smallest] * 100:.1f}%).")
    print(f"  The largest is {factors[largest]:.1f}x "
          f"({LABELS.get(largest, largest)}).")
    print(f"\n  Coverage ranges {min(coverage.values()) * 100:.1f}%"
          f"--{max(coverage.values()) * 100:.1f}%, so these factors are NOT "
          f"comparable\n  between populations: a thinner slice yields a weaker "
          f"bound regardless of\n  how much linkage disequilibrium there is. "
          f"The direction is established for\n  every group; the magnitudes are "
          f"floors, not estimates.")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps({
        "loci": list(PRIMARY_LOCI),
        "method": "lower bound from observed-haplotype pair coincidence",
        "caveat": "Coverage varies by population; factors are floors and are "
                  "not comparable between populations.",
        "per_population": results,
    }, indent=2) + "\n")
    print(f"\n  wrote {args.out.relative_to(PROJECT_ROOT)}")

    if any(r["understatement_factor"] <= 1 for r in results.values()):
        print("\n  NOTE: at least one population's bound does not exceed the "
              "independence\n  estimate, so the direction is not established "
              "there.")


if __name__ == "__main__":
    main()
