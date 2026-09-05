"""Retrieve a specific AFND sample and retain unchanged source evidence.

No default ancestry aliases, placeholder downloads, or automatic empirical
imports. Review the population page and create a manifest before importing.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import re
from datetime import date
from pathlib import Path
from urllib.parse import urlencode

import requests
from bs4 import BeautifulSoup


def parse_frequency_page(content: bytes, sample_id: int, locus: str) -> tuple[str, list[dict]]:
    """Parse one complete AFND page; reject pagination and unsupported rows."""
    from .database import validate_frequencies

    soup = BeautifulSoup(content, "html.parser")
    paging = re.search(r"Displaying\s+(\d+)\s+to\s+(\d+)\s+\(from\s+(\d+)\)",
                       soup.get_text(" ", strip=True))
    if not paging:
        raise ValueError("AFND response has no result-count marker")
    start, end, count = map(int, paging.groups())
    if start != 1 or end != count:
        raise ValueError("Paginated/incomplete AFND response: archive all pages before import")
    rows, populations = [], set()
    for link in soup.find_all("a", href=f"pop6001c.asp?pop_id={sample_id}"):
        cells = link.find_parent("tr").find_all("td", recursive=False)
        if len(cells) != 12:
            raise ValueError("AFND table layout changed")
        values = [cell.get_text(" ", strip=True) for cell in cells]
        if cells[5].find("font") or cells[11].get_text(strip=True):
            raise ValueError("Derived or annotated frequency needs manual review")
        rows.append(dict(allele=values[1], frequency=values[5],
                         sample_size=int(values[7].replace(",", ""))))
        populations.add(values[3])
    if len(rows) != count or len(populations) != 1:
        raise ValueError("AFND row count or population mismatch")
    if len({r["sample_size"] for r in rows}) != 1:
        raise ValueError("Inconsistent sample sizes in AFND table")
    validate_frequencies([r["allele"] for r in rows], [r["frequency"] for r in rows],
                         locus, rounding_tolerance=0.001)
    return populations.pop(), rows


def prepare_snapshot(frequency_page: Path, population_page: Path, out_dir: Path,
                     sample_id: int, locus: str, accessed: str) -> dict:
    """Preserve downloaded bytes and produce a reproducible TSV and receipt.

    A receipt is not an approved manifest; study metadata requires source review.
    Existing snapshots cannot be overwritten with different bytes.
    """
    raw = frequency_page.read_bytes()
    population, rows = parse_frequency_page(raw, sample_id, locus)
    base = "https://www.allelefrequencies.net/"
    query_url = base + "hla6006a.asp?" + urlencode(dict(hla_population=sample_id, hla_locus=locus, hla_show=">"))
    population_url = base + f"pop6001c.asp?pop_id={sample_id}"
    table = io.StringIO(newline="")
    writer = csv.DictWriter(table, fieldnames=["allele", "frequency", "sample_size"],
                            delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    files = {"frequencies.html": raw, "population.html": population_page.read_bytes(),
             "frequencies.tsv": table.getvalue().encode()}
    receipt = dict(population=population, sample_id=str(sample_id), locus=locus,
                   accessed=accessed, sample_size=rows[0]["sample_size"], source_url=query_url,
                   sources=[dict(path=name, url=url, sha256=hashlib.sha256(files[name]).hexdigest())
                            for name, url in [("frequencies.html", query_url), ("population.html", population_url)]],
                   table=dict(path="frequencies.tsv", sha256=hashlib.sha256(files["frequencies.tsv"]).hexdigest()))
    files["receipt.json"] = (json.dumps(receipt, indent=2) + "\n").encode()
    for name, content in files.items():
        path = out_dir / name
        if path.exists() and path.read_bytes() != content:
            raise ValueError(f"Refusing to replace snapshot {path}; choose a new directory")
    out_dir.mkdir(parents=True, exist_ok=True)
    for name, content in files.items():
        (out_dir / name).write_bytes(content)
    return receipt


def main() -> None:
    """Download a named sample or process an existing pair of source snapshots."""
    import tempfile

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample-id", type=int, required=True)
    parser.add_argument("--locus", choices=["A", "B", "C", "DRB1"], required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--frequency-page", type=Path)
    parser.add_argument("--population-page", type=Path)
    parser.add_argument("--accessed", default=date.today().isoformat())
    args = parser.parse_args()
    if bool(args.frequency_page) != bool(args.population_page):
        parser.error("Provide both source pages or neither")
    with tempfile.TemporaryDirectory() as tmp:
        if not args.frequency_page:
            args.frequency_page, args.population_page = Path(tmp) / "frequencies.html", Path(tmp) / "population.html"
            for path, endpoint, params in [
                (args.frequency_page, "hla6006a.asp", dict(hla_population=args.sample_id, hla_locus=args.locus, hla_show=">")),
                (args.population_page, "pop6001c.asp", dict(pop_id=args.sample_id)),
            ]:
                response = requests.get("https://www.allelefrequencies.net/" + endpoint, params=params, timeout=30)
                response.raise_for_status()
                path.write_bytes(response.content)
        result = prepare_snapshot(args.frequency_page, args.population_page, args.out_dir,
                                  args.sample_id, args.locus, args.accessed)
    print(json.dumps(result, indent=2))
    print("Snapshot prepared. Review study metadata and add manifest.json before database import.")


if __name__ == "__main__":
    main()
