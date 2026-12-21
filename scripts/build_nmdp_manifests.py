#!/usr/bin/env python3
"""Write reviewed manifests for the USA NMDP slate snapshots.

A receipt records what was downloaded; a manifest records what a human
concluded about it after reading the source. This script encodes the review
carried out on December 21, 2026 and documented in ``docs/POPULATION_SLATE.md``:
the Gragert 2013 citation was verified against these records by an exact
sample-size match, and two caveats of that paper — EM-derived frequencies and
uneven locus coverage — apply to every dataset here.

Limitations are emitted per locus, because they differ: locus C rests on 25.8%
typing coverage, and European Caucasian at locus B is deliberately truncated.

Usage::

    PYTHONPATH=src python scripts/build_nmdp_manifests.py [--force]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
EMPIRICAL = PROJECT_ROOT / "data" / "empirical"

CITATION = (
    "Gragert L, Madbouly A, Freeman J, Maiers M. Six-locus high resolution HLA "
    "haplotype frequencies derived from mixed-resolution DNA typing for the "
    "entire US donor registry. Human Immunology 2013; 1313-1320. "
    "PMID 23806270; doi:10.1016/j.humimm.2013.06.025. "
    "Database: Gonzalez-Galarza et al. (2020), Nucleic Acids Research 48:D783-D788."
)

TYPING_METHODS = "SBT, SSP, SSCP, Sequencing"
STUDY_YEAR = 2013
STUDY_YEAR_BASIS = "AFND population record Test date; matches the 2013 publication year"

SHARED_LIMITATIONS = [
    "Volunteer bone-marrow registry panel, not a random sample of an ancestral "
    "population. Supports statements about registered donors; does not by itself "
    "support donor-search success, which also depends on registry size, donor "
    "availability and attrition.",
    "Frequencies are expectation-maximization estimates reconstructed from "
    "mixed-resolution typing against IMGT/HLA v3.4.0, not observed "
    "high-resolution genotypes. AFND's calculatedFrequency field is null because "
    "the derivation happened upstream of AFND.",
    "Race and ethnicity categories are self-reported administrative labels "
    "collected at recruitment, not genetic ancestry. Three distinct panels in "
    "this slate are labelled Hispanic and must not be pooled implicitly.",
    "Per-locus frequencies only. Loci are combined under an independence "
    "assumption that linkage disequilibrium violates in a known direction; the "
    "source paper's six-locus haplotype frequencies would remove it.",
    "Allele syntax is checked; names have not been independently validated "
    "against a pinned IPD-IMGT/HLA release.",
]

C_LOCUS_LIMITATION = (
    "Locus C coverage is partial: the source reports that only 25.8% of donors "
    "were typed at C, while all were typed at A, B and DRB1. AFND nonetheless "
    "reports the full cohort size at this locus, so sample_size here overstates "
    "the number actually typed. Sensitivity analysis only; do not report this "
    "sample size as C-locus coverage."
)


def truncation_limitation(trunc: dict) -> str:
    return (
        f"Deliberately incomplete: {trunc['unreachable_records']} of "
        f"{trunc['declared_records']} alleles are unreachable because AFND caps a "
        f"query at 500 records and its pagination is non-functional. Missing mass "
        f"{trunc['missing_mass']}. The effect on any match probability is bounded "
        f"at 5.6e-07 over every completion consistent with that mass "
        f"(scripts/bound_truncation.py). Use renormalised."
    )


def preprocessing(receipt: dict, n_rows: int) -> list[str]:
    steps = [
        "Retrieved through the AFND JSON API "
        "(/api/hla/allele-frequencies/search) with showFrequencies=positives and "
        "the exact population name as the filter. The .asp pages the earlier "
        "fetcher scraped were retired and return 404.",
        f"Retrieved {n_rows} positive two-field alleles in a single response. "
        "Zero-frequency rows are excluded by the query and contribute no mass.",
        "Frequencies are written at the six decimals the API supplies. The "
        "four decimals the old HTML pages displayed are lossy for registry "
        "tables, where many alleles fall below 0.00005.",
        "Retained source allele labels, frequencies and sample sizes unchanged; "
        "no aggregation, truncation, imputation or renaming.",
    ]
    if receipt.get("complete"):
        steps.append("Frequencies sum to 1.0; no missing-mass correction applied.")
    return steps


def build(snapshot: Path, force: bool) -> str | None:
    receipt = json.loads((snapshot / "receipt.json").read_text())
    manifest_path = snapshot / "manifest.json"
    if manifest_path.exists() and not force:
        return None

    rows = (snapshot / "frequencies.tsv").read_text().splitlines()[1:]
    locus = receipt["locus"]
    trunc = receipt.get("truncation")

    limitations = list(SHARED_LIMITATIONS)
    if locus == "C":
        limitations.insert(0, C_LOCUS_LIMITATION)
    if trunc:
        limitations.insert(0, truncation_limitation(trunc))

    manifest = {
        "dataset_id": f"afnd-{receipt['sample_id']}-{locus}-{receipt['accessed']}",
        "kind": "empirical",
        "provider": "AFND",
        "population": receipt["population"],
        "sample_id": receipt["sample_id"],
        "study_year": STUDY_YEAR,
        "study_year_basis": STUDY_YEAR_BASIS,
        "sample_size": receipt["sample_size"],
        "locus": locus,
        "typing_resolution": "2-field",
        "typing_methods": TYPING_METHODS,
        "sample_context": "Be The Match / NMDP volunteer donor registry, United States",
        "citation": CITATION,
        "source_url": receipt["source_url"],
        "accessed": receipt["accessed"],
        "complete": receipt.get("complete", True),
        "rounding_tolerance": 0.001,
        "preprocessing": preprocessing(receipt, len(rows)),
        "limitations": limitations,
        "sources": receipt["sources"],
        "table": receipt["table"],
    }
    if trunc:
        manifest["truncation"] = trunc
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest["dataset_id"]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--force", action="store_true",
                        help="Rewrite manifests that already exist")
    args = parser.parse_args()

    written = []
    for snapshot in sorted(EMPIRICAL.glob("afnd_32*_2026-12-21")):
        if not (snapshot / "receipt.json").exists():
            continue
        dataset_id = build(snapshot, args.force)
        if dataset_id:
            written.append(dataset_id)
    print(f"wrote {len(written)} manifest(s)")
    for d in written:
        print(" ", d)


if __name__ == "__main__":
    main()
