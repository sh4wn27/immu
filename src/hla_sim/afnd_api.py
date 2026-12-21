"""Retrieve one AFND sample through the JSON API and retain source evidence.

AFND retired the ``*.asp`` pages that :mod:`hla_sim.fetch_afnd` scrapes; those
URLs now return 404 and the site serves a documented JSON API instead
(https://www.allelefrequencies.net/api-documentation/). This module is the
replacement retrieval path. It keeps the guarantees the HTML fetcher provided:
unchanged source bytes are archived, completeness is checked rather than
assumed, and a receipt is not an approved manifest.

The API exposes no population-id filter. A query is therefore narrowed with
``country`` (or another documented filter), every page is archived, and the
requested population is selected client-side from the union. Selecting
client-side is only sound if the pagination is known to be complete, so the
page walk fails loudly rather than truncating.

No default ancestry aliases, placeholder downloads, or automatic empirical
imports. Review the population record and write a manifest before importing.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
from datetime import date
from pathlib import Path
from urllib.parse import urlencode

import requests

BASE_URL = "https://www.allelefrequencies.net/api/hla/allele-frequencies/search"

#: The API rejects larger page sizes with HTTP 400 ("Page size must be
#: between 1 and 500"). Because pagination does not work, this is also the
#: hard ceiling on how many records any single query can return.
MAX_PAGE_SIZE = 500

#: Guards against an unbounded walk if the API reports an implausible total.
MAX_PAGES = 400


def build_query(locus: str, page: int, *, size: int = MAX_PAGE_SIZE,
                **filters: str) -> str:
    """Return the full request URL for one page of an allele-frequency search.

    ``filters`` carries API parameters such as ``population``, ``country``,
    ``geographicalRegion``, ``ethnicity`` or ``populationStandard``. Empty
    values are dropped so an unset filter never becomes ``param=``.

    ``population`` (the exact population name) is the only filter observed to
    isolate a single AFND population. ``populationId``, ``page``, ``locus`` on
    the populations endpoint, ``allele`` and ``sortBy`` are all accepted and
    silently ignored, so none of them can be relied on to narrow a query.
    """
    if not 1 <= size <= MAX_PAGE_SIZE:
        raise ValueError(f"Page size must be between 1 and {MAX_PAGE_SIZE}")
    if page < 1:
        raise ValueError("Pages are one-based")
    params = {k: v for k, v in sorted(filters.items()) if v}
    params.update(locus=locus, showFrequencies="positives", size=str(size),
                  page=str(page))
    return BASE_URL + "?" + urlencode(params)


def parse_page(content: bytes) -> dict:
    """Decode one API page and check the envelope fields this module relies on."""
    try:
        payload = json.loads(content)
    except json.JSONDecodeError as exc:
        raise ValueError(f"AFND response is not JSON: {exc}") from exc
    if not isinstance(payload, dict):
        raise ValueError("AFND response is not a JSON object")
    missing = {"content", "currentPage", "totalPages", "totalElements"} - set(payload)
    if missing:
        raise ValueError(f"AFND response envelope changed; missing {sorted(missing)}")
    if not isinstance(payload["content"], list):
        raise ValueError("AFND response content is not a list")
    return payload


def collect_rows(pages: list[bytes], *, allow_incomplete: bool = False) -> list[dict]:
    """Return the deduplicated union of records across archived pages.

    The API repeats the final page when asked for a page past ``totalPages``,
    so identical records are collapsed. Records that share a key but disagree
    on their values are a contradiction and are rejected rather than resolved.
    """
    if not pages:
        raise ValueError("No archived pages to read")
    first = parse_page(pages[0])
    expected_pages, expected_total = first["totalPages"], first["totalElements"]
    if expected_pages > MAX_PAGES:
        raise ValueError(f"Query spans {expected_pages} pages; narrow the filters")
    if len(pages) != expected_pages and not allow_incomplete:
        raise ValueError(
            f"Archived {len(pages)} page(s) but the API reports {expected_pages}; "
            "archive every page before import"
        )
    seen: dict[tuple[str, str], dict] = {}
    for number, raw in enumerate(pages, start=1):
        payload = parse_page(raw)
        if payload["totalPages"] != expected_pages or payload["totalElements"] != expected_total:
            raise ValueError("AFND result set changed between pages; re-run the query")
        if payload["currentPage"] != number:
            raise ValueError(
                f"Page {number} reports currentPage={payload['currentPage']}; "
                "pages were archived out of order or the API truncated the walk"
            )
        for record in payload["content"]:
            key = (str(record.get("populationId")), str(record.get("allele")))
            if key in seen and seen[key] != record:
                raise ValueError(f"Conflicting records for {key}; re-run the query")
            seen[key] = record
    return list(seen.values())


def select_population(rows: list[dict], population_id: int, locus: str, *,
                      allow_incomplete: bool = False) -> tuple[str, list[dict]]:
    """Narrow the union to one population and validate it as a usable table.

    Returns the population name and rows ordered by allele, in the same
    ``allele`` / ``frequency`` / ``sample_size`` shape the HTML fetcher wrote,
    so downstream snapshot and import code is unchanged.

    Frequencies are written at six decimals, the precision the API itself
    supplies. The HTML pages showed four, which is lossless for a small
    cohort but not for a registry: in ``USA NMDP Mexican or Chicano`` at
    locus A, 142 of 197 alleles fall below ``0.00005`` and would round to
    zero, and the rounded table sums to 0.9987 rather than 1.
    """
    from .database import validate_frequencies

    selected = [r for r in rows if str(r.get("populationId")) == str(population_id)]
    if not selected:
        available = sorted({str(r.get("populationId")) for r in rows})
        raise ValueError(
            f"Population {population_id} is absent from this query; "
            f"{len(available)} population(s) returned"
        )
    names = {r.get("population") for r in selected}
    if len(names) != 1:
        raise ValueError(f"Population {population_id} has conflicting names: {sorted(names)}")
    sizes = {r.get("sampleSize") for r in selected}
    if len(sizes) != 1:
        raise ValueError(f"Inconsistent sample sizes for population {population_id}: {sorted(sizes)}")
    sample_size = sizes.pop()
    if not isinstance(sample_size, int) or sample_size <= 0:
        raise ValueError(f"Unusable sample size: {sample_size!r}")
    for record in selected:
        if record.get("phenoFrequency"):
            raise ValueError(
                f"{record['allele']} reports a phenotype frequency; "
                "allele and phenotype frequencies must not be mixed"
            )
        if record.get("calculatedFrequency") is not None:
            raise ValueError(
                f"{record['allele']} carries a derived frequency; needs manual review"
            )
    table = [
        dict(allele=str(r["allele"]), frequency=f"{float(r['geneFrequency']):.6f}",
             sample_size=sample_size)
        for r in sorted(selected, key=lambda r: str(r["allele"]))
    ]
    if allow_incomplete:
        # The mass check is the thing being deliberately waived; every other
        # check above still applies. Renormalisation happens at load time.
        for r in table:
            if not 0.0 <= float(r["frequency"]) <= 1.0:
                raise ValueError(f"Frequency out of range for {r['allele']}")
    else:
        validate_frequencies([r["allele"] for r in table], [r["frequency"] for r in table],
                             locus, rounding_tolerance=0.001)
    return names.pop(), table


def prepare_snapshot(pages: list[bytes], urls: list[str], out_dir: Path,
                     population_id: int, locus: str, accessed: str, *,
                     allow_incomplete: bool = False) -> dict:
    """Preserve the API responses and produce a reproducible TSV and receipt.

    A receipt is not an approved manifest; study metadata requires reviewing
    the population record on AFND. Existing snapshots are never overwritten
    with different bytes.
    """
    if len(pages) != len(urls):
        raise ValueError("Each archived page needs its request URL")
    declared = parse_page(pages[0])["totalElements"] if pages else 0
    population, rows = select_population(
        collect_rows(pages, allow_incomplete=allow_incomplete),
        population_id, locus, allow_incomplete=allow_incomplete)

    table = io.StringIO(newline="")
    writer = csv.DictWriter(table, fieldnames=["allele", "frequency", "sample_size"],
                            delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)

    files = {f"api_page_{n:03d}.json": raw for n, raw in enumerate(pages, start=1)}
    files["frequencies.tsv"] = table.getvalue().encode()
    retrieved_mass = sum(float(r["frequency"]) for r in rows)
    truncation = None
    if allow_incomplete and declared > len(rows):
        truncation = dict(
            declared_records=declared, retrieved_records=len(rows),
            unreachable_records=declared - len(rows),
            retrieved_mass=round(retrieved_mass, 8),
            missing_mass=round(1.0 - retrieved_mass, 8),
            reason="AFND caps a query at %d records and ignores the page "
                   "parameter, so the remainder cannot be retrieved"
                   % MAX_PAGE_SIZE,
        )
    receipt = dict(
        population=population, sample_id=str(population_id), locus=locus,
        accessed=accessed, sample_size=rows[0]["sample_size"],
        retrieval="json-api", complete=truncation is None,
        truncation=truncation, source_url=urls[0],
        sources=[dict(path=f"api_page_{n:03d}.json", url=url,
                      sha256=hashlib.sha256(pages[n - 1]).hexdigest())
                 for n, url in enumerate(urls, start=1)],
        table=dict(path="frequencies.tsv",
                   sha256=hashlib.sha256(files["frequencies.tsv"]).hexdigest()),
    )
    files["receipt.json"] = (json.dumps(receipt, indent=2) + "\n").encode()

    for name, content in files.items():
        path = out_dir / name
        if path.exists() and path.read_bytes() != content:
            raise ValueError(f"Refusing to replace snapshot {path}; choose a new directory")
    out_dir.mkdir(parents=True, exist_ok=True)
    for name, content in files.items():
        (out_dir / name).write_bytes(content)
    return receipt


def download_pages(locus: str, *, session: requests.Session | None = None,
                   accept_truncation: bool = False,
                   **filters: str) -> tuple[list[bytes], list[str]]:
    """Retrieve one query's results, returning raw bytes and the URLs used.

    AFND ignores the ``page`` parameter: every request returns the first page
    and reports ``currentPage: 1`` regardless (verified December 19, 2026
    against ``locus=A&populationStandard=goldOnly``, which claims 63 pages and
    serves page 1 for all of them). A result set larger than one page is
    therefore unreachable, and this raises rather than returning a silently
    truncated slice that would look complete.
    """
    client = session or requests.Session()
    url = build_query(locus, 1, **filters)
    response = client.get(url, timeout=60)
    response.raise_for_status()
    payload = parse_page(response.content)

    total_pages = payload["totalPages"]
    if total_pages > 1 and not accept_truncation:
        raise ValueError(
            f"Query returns {payload['totalElements']} records over "
            f"{total_pages} pages, but AFND ignores the page parameter and "
            f"serves only the first {MAX_PAGE_SIZE}. Narrow the filters "
            f"(for example add country=) until the result fits one page, or "
            f"pass accept_truncation=True to record a deliberately "
            f"incomplete table."
        )

    pages, urls = [response.content], [url]
    if total_pages > 1:
        return pages, urls
    second = build_query(locus, 2, **filters)
    probe = client.get(second, timeout=60)
    probe.raise_for_status()
    if probe.content != response.content:
        raise ValueError(
            "AFND returned different content for page 2 of a single-page "
            "result; pagination behaviour changed and this module's "
            "completeness check is no longer valid"
        )
    return pages, urls


def main() -> None:
    """Download one population/locus through the API, or re-process archived pages."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--population-id", type=int, required=True,
                        help="AFND population id, as shown on the population record")
    parser.add_argument("--locus", choices=["A", "B", "C", "DRB1"], required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--population",
                        help="Exact AFND population name; the only filter that "
                             "isolates one population")
    parser.add_argument("--country", help="Documented API filter used to narrow the query")
    parser.add_argument("--population-standard", choices=["goldOnly", "goldAndSilver"],
                        help="Restrict to AFND gold-standard populations")
    parser.add_argument("--pages", type=Path, nargs="*",
                        help="Re-process archived page files instead of downloading")
    parser.add_argument("--accept-truncation", action="store_true",
                        help="Record a deliberately incomplete table when the "
                             "result exceeds the API's record ceiling. The "
                             "receipt then carries a truncation block and "
                             "complete=false.")
    parser.add_argument("--accessed", default=date.today().isoformat())
    args = parser.parse_args()

    if args.pages:
        pages = [p.read_bytes() for p in args.pages]
        urls = [f"archived:{p.name}" for p in args.pages]
    else:
        if not (args.population or args.country or args.population_standard):
            parser.error("Give --population, --country or --population-standard "
                         "to narrow the query")
        pages, urls = download_pages(
            args.locus, accept_truncation=args.accept_truncation,
            population=args.population or "",
            country=args.country or "",
            populationStandard=args.population_standard or "",
        )
    result = prepare_snapshot(pages, urls, args.out_dir, args.population_id,
                              args.locus, args.accessed,
                              allow_incomplete=args.accept_truncation)
    print(json.dumps(result, indent=2))
    print("Snapshot prepared. Review study metadata and add manifest.json before database import.")


if __name__ == "__main__":
    main()
