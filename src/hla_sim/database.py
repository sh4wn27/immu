"""Auditable SQLite storage for empirical allele-frequency datasets.

The JSON manifest and unchanged source files are the portable source of truth;
SQLite is a rebuildable local index. Importing records evidence, not a claim of
clinical validity or independent verification of the underlying study.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import re
import sqlite3
from datetime import date
from pathlib import Path
from urllib.parse import urlparse

import numpy as np

DEFAULT_DB = Path("data/immu.sqlite3")
ALLELE = re.compile(r"(A|B|C|DRB1)\*\d{2,3}:\d{2,3}[NLSCAQ]?")
SCHEMA = """
CREATE TABLE IF NOT EXISTS source_files (
    sha256 TEXT PRIMARY KEY CHECK(length(sha256) = 64),
    content BLOB NOT NULL
);
CREATE TABLE IF NOT EXISTS datasets (
    dataset_id TEXT PRIMARY KEY,
    population TEXT NOT NULL,
    locus TEXT NOT NULL CHECK(locus IN ('A','B','C','DRB1')),
    sample_size INTEGER NOT NULL CHECK(sample_size > 0),
    manifest_json TEXT NOT NULL,
    frequency_sum REAL NOT NULL CHECK(frequency_sum > 0),
    normalization_factor REAL NOT NULL CHECK(normalization_factor > 0)
);
CREATE TABLE IF NOT EXISTS dataset_sources (
    dataset_id TEXT NOT NULL REFERENCES datasets(dataset_id),
    sha256 TEXT NOT NULL REFERENCES source_files(sha256),
    PRIMARY KEY(dataset_id, sha256)
);
CREATE TABLE IF NOT EXISTS allele_frequencies (
    dataset_id TEXT NOT NULL REFERENCES datasets(dataset_id),
    allele TEXT NOT NULL,
    reported_frequency REAL NOT NULL CHECK(reported_frequency BETWEEN 0 AND 1),
    frequency REAL NOT NULL CHECK(frequency BETWEEN 0 AND 1),
    PRIMARY KEY(dataset_id, allele)
);
"""


def sha256(content: bytes) -> str:
    """Return the full content checksum."""
    return hashlib.sha256(content).hexdigest()


def connect(path: Path = DEFAULT_DB) -> sqlite3.Connection:
    """Open/create the project database with foreign keys enabled."""
    path.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(path)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys = ON")
    version = conn.execute("PRAGMA user_version").fetchone()[0]
    if version not in (0, 1):
        conn.close()
        raise ValueError(f"Unsupported database schema version: {version}")
    conn.executescript(SCHEMA)
    conn.execute("PRAGMA user_version = 1")
    return conn


def validate_frequencies(alleles, frequencies, locus: str, *, rounding_tolerance=0.0):
    """Validate two-field names and mass; return probabilities and original sum.

    Expression suffixes remain distinct. No collapsing or imputation is done.
    The tolerance is an explicit absolute rounding budget, capped at 0.001.
    """
    f = np.asarray(frequencies, dtype=float)
    if f.ndim != 1 or not len(f) or len(alleles) != len(f):
        raise ValueError("Expected a nonempty one-dimensional allele table")
    if len(set(alleles)) != len(alleles):
        raise ValueError("Duplicate alleles; document aggregation before import")
    for allele in alleles:
        match = ALLELE.fullmatch(allele)
        if match is None or match.group(1) != locus:
            raise ValueError(f"Unsupported two-field allele or wrong locus: {allele}")
    if not np.isfinite(f).all() or (f < 0).any() or (f > 1).any():
        raise ValueError("Frequencies must be finite values between zero and one")
    if not 0 <= rounding_tolerance <= 0.001:
        raise ValueError("Rounding tolerance must be between 0 and 0.001")
    total = float(f.sum())
    if total <= 0 or abs(total - 1) > rounding_tolerance + 1e-12:
        raise ValueError(f"Frequency sum {total:.10g}: unexplained missing/excess mass")
    return f / total, total


def _source_bytes(spec: dict, base: Path) -> bytes:
    content = (base / spec["path"]).read_bytes()
    if sha256(content) != spec["sha256"]:
        raise ValueError(f"Checksum mismatch: {spec['path']}")
    return content


def read_manifest(path: Path) -> tuple[dict, list[str], np.ndarray, float, dict]:
    """Verify a manifest, its source evidence and processed TSV before import."""
    meta = json.loads(path.read_text())
    required = ("dataset_id", "population", "sample_id", "study_year", "sample_size",
                "locus", "typing_resolution", "citation", "source_url", "accessed",
                "preprocessing", "rounding_tolerance", "sources", "table", "kind")
    for key in required:
        if key not in meta or meta[key] is None or meta[key] == "":
            raise ValueError(f"Missing manifest field: {key}")
    if meta["kind"] != "empirical" or meta["typing_resolution"] != "2-field":
        raise ValueError("Empirical imports require declared two-field data")
    if type(meta["sample_size"]) is not int or meta["sample_size"] <= 0:
        raise ValueError("sample_size must be a positive integer")
    accessed = date.fromisoformat(meta["accessed"])
    if accessed > date.today():
        raise ValueError("Access date cannot be in the future")
    if type(meta["study_year"]) is not int or not 1900 <= meta["study_year"] <= accessed.year:
        raise ValueError("Invalid study year")
    if not meta["sources"] or not isinstance(meta["preprocessing"], list) or not meta["preprocessing"]:
        raise ValueError("Source evidence and explicit preprocessing decisions are required")
    blobs = {}
    urls = []
    for spec in meta["sources"]:
        url = urlparse(spec["url"])
        if url.scheme not in ("http", "https") or not url.netloc:
            raise ValueError("Each source requires a direct HTTP(S) URL")
        urls.append(spec["url"])
        blobs[spec["sha256"]] = _source_bytes(spec, path.parent)
    if meta["source_url"] not in urls:
        raise ValueError("The primary source URL must have a checksummed snapshot")
    table = _source_bytes(meta["table"], path.parent)
    blobs[meta["table"]["sha256"]] = table
    rows = list(csv.DictReader(io.StringIO(table.decode("utf-8")), delimiter="\t"))
    if not rows or set(rows[0]) != {"allele", "frequency", "sample_size"}:
        raise ValueError("TSV requires allele, frequency, sample_size columns")
    if any(int(r["sample_size"]) != meta["sample_size"] for r in rows):
        raise ValueError("TSV sample sizes disagree with the source metadata")
    alleles = [r["allele"] for r in rows]
    reported = np.array([float(r["frequency"]) for r in rows])
    if meta.get("provider") == "AFND":
        source = next(s for s in meta["sources"] if s["url"] == meta["source_url"])
        raw = blobs[source["sha256"]]
        if raw.lstrip()[:1] == b"{":
            # JSON API snapshot. Re-derive the table from the archived response
            # exactly as retrieval did, so the import checks the bytes rather
            # than trusting a checksum over an already-processed file.
            from .afnd_api import collect_rows, select_population

            incomplete = not meta.get("complete", True)
            population, source_rows = select_population(
                collect_rows([raw], allow_incomplete=incomplete),
                int(meta["sample_id"]), meta["locus"], allow_incomplete=incomplete)
        else:
            from .fetch_afnd import parse_frequency_page

            population, source_rows = parse_frequency_page(raw, int(meta["sample_id"]),
                                                           meta["locus"])
        expected = [(r["allele"], float(r["frequency"]), int(r["sample_size"]))
                    for r in source_rows]
        actual = [(r["allele"], float(r["frequency"]), int(r["sample_size"])) for r in rows]
        if population != meta["population"] or sorted(expected) != sorted(actual):
            raise ValueError("Processed TSV or population differs from the archived AFND source")
    if meta.get("complete", True):
        _, total = validate_frequencies(alleles, reported, meta["locus"],
                                        rounding_tolerance=meta["rounding_tolerance"])
    else:
        # The mass check is waived only where the manifest declares the table
        # incomplete and records why; every other check still applies.
        if "truncation" not in meta:
            raise ValueError("An incomplete dataset must carry a truncation record")
        _, total = validate_frequencies(alleles, reported / reported.sum(), meta["locus"],
                                        rounding_tolerance=0.0)
        total = float(reported.sum())
    return meta, alleles, reported, total, blobs


def import_dataset(conn: sqlite3.Connection, manifest: Path) -> str:
    """Atomically import evidence and frequencies; identical imports are idempotent."""
    meta, alleles, reported, total, blobs = read_manifest(manifest)
    encoded = json.dumps(meta, sort_keys=True)
    dataset_id = meta["dataset_id"]
    existing = conn.execute("SELECT manifest_json FROM datasets WHERE dataset_id=?",
                            (dataset_id,)).fetchone()
    if existing:
        if existing[0] != encoded:
            raise ValueError("Dataset ID already exists with different metadata; use a new version")
        return dataset_id
    with conn:
        conn.execute("INSERT INTO datasets VALUES (?,?,?,?,?,?,?)",
                     (dataset_id, meta["population"], meta["locus"], meta["sample_size"],
                      encoded, total, 1 / total))
        for checksum, content in blobs.items():
            conn.execute("INSERT OR IGNORE INTO source_files VALUES (?,?)", (checksum, content))
            conn.execute("INSERT INTO dataset_sources VALUES (?,?)", (dataset_id, checksum))
        conn.executemany("INSERT INTO allele_frequencies VALUES (?,?,?,?)",
                         [(dataset_id, a, float(f), float(f / total))
                          for a, f in zip(alleles, reported)])
    return dataset_id


def load_dataset(conn: sqlite3.Connection, dataset_id: str):
    """Load verified empirical frequencies into the existing simulation type."""
    from .simulate import AlleleFrequencyTable

    row = conn.execute("SELECT * FROM datasets WHERE dataset_id=?", (dataset_id,)).fetchone()
    if row is None:
        raise ValueError(f"Unknown empirical dataset: {dataset_id}")
    blobs = {}
    for source in conn.execute(
        "SELECT s.* FROM source_files s JOIN dataset_sources d USING (sha256) WHERE d.dataset_id=?",
        (dataset_id,),
    ):
        if sha256(source["content"]) != source["sha256"]:
            raise ValueError("Stored source checksum mismatch")
        blobs[source["sha256"]] = source["content"]
    meta = json.loads(row["manifest_json"])
    required = {s["sha256"] for s in meta["sources"]} | {meta["table"]["sha256"]}
    if set(blobs) != required:
        raise ValueError("Stored source evidence is missing")
    if (row["population"], row["locus"], row["sample_size"]) != (
            meta["population"], meta["locus"], meta["sample_size"]):
        raise ValueError("Stored dataset metadata differs from manifest")
    original = list(csv.DictReader(io.StringIO(blobs[meta["table"]["sha256"]].decode()), delimiter="\t"))
    original.sort(key=lambda r: r["allele"])
    reported = np.array([float(r["frequency"]) for r in original])
    normalized, total = validate_frequencies([r["allele"] for r in original], reported,
                                              row["locus"], rounding_tolerance=meta["rounding_tolerance"])
    values = conn.execute("SELECT allele, frequency, reported_frequency FROM allele_frequencies WHERE dataset_id=? ORDER BY allele",
                          (dataset_id,)).fetchall()
    if (len(values) != len(original) or [r[0] for r in values] != [r["allele"] for r in original]
            or not np.array_equal([r[1] for r in values], normalized)
            or not np.array_equal([r[2] for r in values], reported)
            or row["frequency_sum"] != total or row["normalization_factor"] != 1 / total):
        raise ValueError("Stored frequencies differ from checksummed input")
    alleles = np.array([r[0] for r in values])
    freqs, _ = validate_frequencies(alleles, [r[1] for r in values], row["locus"])
    return AlleleFrequencyTable(row["population"], row["locus"], alleles, freqs)


def main() -> None:
    """Create, populate or inspect the local research database."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", type=Path, default=DEFAULT_DB)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("init")
    sub.add_parser("list")
    imp = sub.add_parser("import")
    imp.add_argument("manifest", type=Path)
    args = parser.parse_args()
    conn = connect(args.db)
    try:
        if args.command == "import":
            print(import_dataset(conn, args.manifest))
        elif args.command == "list":
            rows = conn.execute("SELECT dataset_id, population, locus, sample_size, frequency_sum FROM datasets")
            print(json.dumps([dict(r) for r in rows], indent=2))
        else:
            print(f"Initialized {args.db}")
    finally:
        conn.close()


if __name__ == "__main__":
    main()
