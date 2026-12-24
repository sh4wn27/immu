"""Multi-locus haplotype frequencies, and what they prove about independence.

The primary analysis convolves per-locus distributions, which assumes the loci
are independent. They are not: the HLA region is in strong linkage
disequilibrium, and the Limitations say so. What the Limitations also claimed,
until this module existed, was the *direction* of the resulting error --- that
independence understates full-match probability --- and that was an assertion
with nothing behind it.

AFND carries the Gragert 2013 six-locus haplotypes for the slate populations,
but only the most common 58--82 of them, covering 9--29% of the haplotype mass
depending on the group. That is far too little to recompute the analysis under
linkage disequilibrium. It is enough to bound it from below, which settles the
direction.

The bound. Collapse each six-locus haplotype onto the loci the analysis uses
and sum. Two individuals who carry the *same unordered pair of haplotypes*
necessarily carry the same alleles at every locus, so they are a full match.
Restricting further to pairs drawn entirely from the observed haplotypes:

    L = sum over observed unordered pairs {h, h'} of P({h, h'})^2

is a lower bound on the true full-match probability. It discards every
unobserved haplotype and every way of matching alleles without matching phase,
so it can only understate. If L exceeds the independence estimate, then
independence understates --- provably, with no assumption about the unobserved
mass.

**The bound's tightness varies with coverage, which varies by population.**
A group whose haplotypes AFND exposes less of gets a weaker bound. Differences
in L between populations therefore say more about AFND's coverage than about
linkage disequilibrium, and must not be read as the latter. See
``coverage_mass`` on every result.
"""

from __future__ import annotations

import hashlib
import json
import urllib.parse
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path

import numpy as np

SEARCH_URL = "https://www.allelefrequencies.net/api/hla/haplotype-frequencies/search"

#: AFND reports haplotype frequencies as percentages, unlike the allele
#: endpoint, which reports fractions. Verified by summing: a complete
#: population's allele table sums to ~1, these sum to 9--29.
PERCENT = 100.0

#: The size ceiling AFND enforces. Every slate population returns fewer
#: haplotypes than this in one page, so the broken `page` parameter --- which
#: is silently ignored --- is never exercised. See the gotchas in the project
#: notes before raising this.
MAX_PAGE_SIZE = 500


@dataclass(frozen=True)
class HaplotypeTable:
    """Observed haplotypes for one population, collapsed onto chosen loci."""

    population: str
    loci: tuple[str, ...]
    #: {(allele at loci[0], ...): frequency as a fraction}
    frequencies: dict[tuple[str, ...], float]
    #: Number of source records before collapsing.
    n_source_records: int
    sample_size: int | None = None
    source_sha256: str | None = None
    retrieved: str | None = None
    notes: list[str] = field(default_factory=list)

    @property
    def coverage_mass(self) -> float:
        """Fraction of the haplotype mass these records account for."""
        return float(sum(self.frequencies.values()))


def build_query(population: str, *, size: int = MAX_PAGE_SIZE) -> str:
    """Return the request URL for one population's haplotypes.

    ``population`` (exact name) is the one filter AFND honours reliably; the
    allele endpoint silently ignores ``populationId``, ``allele``, ``sortBy``
    and ``page``, so nothing else is trusted here either.
    """
    if not population:
        raise ValueError("population is required")
    if not 1 <= size <= MAX_PAGE_SIZE:
        raise ValueError(f"size must be between 1 and {MAX_PAGE_SIZE}")
    return SEARCH_URL + "?" + urllib.parse.urlencode(
        {"population": population, "size": size})


def parse_response(content: bytes) -> dict:
    """Decode one response, rejecting a truncated page rather than slicing it."""
    payload = json.loads(content.decode("utf-8"))
    for key in ("content", "totalElements", "totalPages"):
        if key not in payload:
            raise ValueError(f"Response is missing {key!r}")
    if payload["totalPages"] > 1:
        raise ValueError(
            f"{payload['totalElements']} records over {payload['totalPages']} "
            "pages: AFND's paging is broken and silently returns page 1 for "
            "every request, so the remainder is unreachable. Narrow the query "
            "instead of accepting a slice that looks complete."
        )
    return payload


def collapse(records: list[dict], loci: tuple[str, ...]) -> dict[tuple[str, ...], float]:
    """Sum six-locus haplotype frequencies onto ``loci``.

    Records that do not type every requested locus are dropped rather than
    imputed; a partial haplotype cannot be placed on the collapsed table
    without inventing the missing allele.
    """
    if not loci:
        raise ValueError("At least one locus is required")
    collapsed: dict[tuple[str, ...], float] = {}
    for record in records:
        by_locus = {}
        for allele in record["haplotype"].split("-"):
            locus, _, _ = allele.partition("*")
            if locus in loci:
                by_locus[locus] = allele
        if len(by_locus) != len(loci):
            continue
        key = tuple(by_locus[locus] for locus in loci)
        collapsed[key] = collapsed.get(key, 0.0) + record["frequency"] / PERCENT
    return collapsed


def table_from_response(population: str, content: bytes,
                        loci: tuple[str, ...]) -> HaplotypeTable:
    """Build a collapsed table from one archived response."""
    payload = parse_response(content)
    records = payload["content"]
    if not records:
        raise ValueError(f"No haplotypes returned for {population!r}")
    mismatched = {r["population"] for r in records} - {population}
    if mismatched:
        raise ValueError(
            f"Response for {population!r} also carries {sorted(mismatched)!r}; "
            "the population filter did not isolate the population")
    frequencies = collapse(records, loci)
    if not frequencies:
        raise ValueError(
            f"No haplotype in {population!r} types every locus of {loci}")
    sizes = {r.get("sampleSize") for r in records}
    return HaplotypeTable(
        population=population,
        loci=tuple(loci),
        frequencies=frequencies,
        n_source_records=len(records),
        sample_size=sizes.pop() if len(sizes) == 1 else None,
        source_sha256=hashlib.sha256(content).hexdigest(),
        retrieved=date.today().isoformat(),
    )


def identical_pair_probability(frequencies) -> float:
    """P(two random individuals carry the same unordered haplotype pair).

    Individuals are two independent haplotype draws, so an individual is
    ``{h, h}`` with probability ``p_h^2`` and ``{h, h'}`` with probability
    ``2 p_h p_h'``. Two independent individuals coincide on the pair with the
    square of that, summed over unordered pairs.

    Computed over whatever frequencies are supplied. When those are an
    incomplete subset, as AFND's are, this is a lower bound on the true value.
    """
    p = np.asarray(sorted(_values(frequencies), reverse=True), dtype=float)
    if p.size == 0:
        raise ValueError("At least one haplotype is required")
    if (p < 0).any() or not np.isfinite(p).all():
        raise ValueError("Frequencies must be finite and non-negative")
    if p.sum() > 1 + 1e-9:
        raise ValueError(f"Frequencies sum to {p.sum()}, above one")

    homozygous = float(np.sum(p ** 4))
    upper = np.triu_indices(p.size, k=1)
    heterozygous = float(np.sum((2 * np.outer(p, p)[upper]) ** 2))
    return homozygous + heterozygous


def independence_full_match(allele_frequencies: list[np.ndarray]) -> float:
    """P(full match at every locus) when loci are assumed independent.

    The per-locus full-match probabilities multiply, which is the assumption
    the bound is being compared against.
    """
    from .exact import single_locus_distribution
    if not allele_frequencies:
        raise ValueError("At least one locus is required")
    return float(np.prod([single_locus_distribution(f)[2]
                          for f in allele_frequencies]))


def enrichment_ratios(observed: dict[tuple[str, ...], float],
                      marginals: list[dict[str, float]]) -> dict:
    """How many times more common each observed haplotype is than independence says.

    ``r_h = p_observed(h) / prod_l f_l(allele of h at l)``. Unlike the bound,
    this is a ratio per haplotype rather than a sum over a set, so it does not
    scale with how many haplotypes the source exposes, and the values are
    therefore more comparable between populations than the bound is.

    It is still computed on the *most common* haplotypes, which is where
    linkage disequilibrium concentrates, so these are enrichments on a selected
    tail and not population averages. Treat a difference between groups as a
    hint, never as a measurement.

    Returns the ratios with their quartiles and the mass-weighted mean, plus
    the count of haplotypes dropped because an allele was absent from the
    marginal table.
    """
    ratios, weights, dropped = [], [], 0
    for alleles, p_obs in observed.items():
        if len(alleles) != len(marginals):
            raise ValueError("Each haplotype must carry one allele per marginal")
        independent = 1.0
        for allele, marginal in zip(alleles, marginals):
            independent *= marginal.get(allele, 0.0)
        if independent <= 0:
            dropped += 1
            continue
        ratios.append(p_obs / independent)
        weights.append(p_obs)

    if not ratios:
        raise ValueError("No haplotype could be scored against the marginals")
    r = np.asarray(ratios, dtype=float)
    w = np.asarray(weights, dtype=float)
    q1, median, q3 = (float(x) for x in np.percentile(r, [25, 50, 75]))
    return {"n_scored": len(ratios), "n_dropped": dropped,
            "median": median, "q1": q1, "q3": q3,
            "weighted_mean": float(np.sum(w * r) / np.sum(w)),
            "min": float(r.min()), "max": float(r.max())}


def spearman(x, y) -> float:
    """Rank correlation, without pulling in SciPy for one number."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    if x.size != y.size or x.size < 2:
        raise ValueError("Two equal-length sequences of at least two values")

    def ranks(v):
        order = np.argsort(v)
        out = np.empty(v.size, dtype=float)
        out[order] = np.arange(1, v.size + 1)
        return out

    return float(np.corrcoef(ranks(x), ranks(y))[0, 1])


def _values(frequencies):
    if isinstance(frequencies, dict):
        return list(frequencies.values())
    return list(frequencies)


def archive(population: str, content: bytes, out_dir: Path) -> Path:
    """Store a raw response beside a manifest, so the bound stays traceable."""
    out_dir.mkdir(parents=True, exist_ok=True)
    slug = population.replace(" ", "_").replace("/", "_")
    body = out_dir / f"{slug}.json"
    body.write_bytes(content)
    payload = parse_response(content)
    (out_dir / f"{slug}.manifest.json").write_text(json.dumps({
        "population": population,
        "url": build_query(population),
        "sha256": hashlib.sha256(content).hexdigest(),
        "retrieved": date.today().isoformat(),
        "n_records": len(payload["content"]),
        "total_elements": payload["totalElements"],
        "source": "Gragert L, Madbouly A, Freeman J, Maiers M. Hum Immunol 2013; "
                  "1313-1320. PMID 23806270. AFND exposes only the most common "
                  "haplotypes of this table.",
    }, indent=2) + "\n")
    return body
