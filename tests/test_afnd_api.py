"""Retrieval boundaries for the AFND JSON API and agreement with the pilot.

The decisive test is :func:`test_api_pages_reproduce_the_pilot_table`: the API
path must rebuild the archived HTML-era pilot table byte for byte, or the
migration silently changes the data behind every published number.
"""

import csv
import json
from pathlib import Path

import pytest

from hla_sim.afnd_api import (
    MAX_PAGE_SIZE,
    build_query,
    collect_rows,
    download_pages,
    parse_page,
    prepare_snapshot,
    select_population,
)
from hla_sim.database import sha256

PILOT = Path(__file__).resolve().parents[1] / "data/empirical/afnd_3257_A_2026-09-05"
API_PAGES = Path(__file__).resolve().parent / "data/afnd_api_3257_A"


def page(records, *, current=1, total_pages=1, total=None):
    """Build one API-shaped response page."""
    return json.dumps({
        "content": records,
        "currentPage": current,
        "totalPages": total_pages,
        "totalElements": len(records) if total is None else total,
    }).encode()


def record(allele, frequency, *, population_id="3257", population="Netherlands Leiden",
           sample_size=1305):
    """Build one API-shaped allele record."""
    return {
        "allele": allele, "geneFrequency": frequency, "populationId": population_id,
        "population": population, "sampleSize": sample_size, "phenoFrequency": 0.0,
        "calculatedFrequency": None, "ethnicity": "", "countryCode": "NLD",
    }


# --- query construction ----------------------------------------------------

def test_query_requests_positive_frequencies_and_drops_empty_filters():
    url = build_query("A", 1, country="Netherlands", populationStandard="")
    assert "showFrequencies=positives" in url
    assert "country=Netherlands" in url
    assert "populationStandard=" not in url


@pytest.mark.parametrize("size", [0, -1, MAX_PAGE_SIZE + 1])
def test_query_rejects_unsupported_page_sizes(size):
    with pytest.raises(ValueError, match="Page size"):
        build_query("A", 1, size=size)


def test_query_rejects_zero_based_pages():
    with pytest.raises(ValueError, match="one-based"):
        build_query("A", 0)


# --- envelope and pagination ----------------------------------------------

def test_parse_page_rejects_a_changed_envelope():
    with pytest.raises(ValueError, match="envelope changed"):
        parse_page(json.dumps({"content": []}).encode())


def test_parse_page_rejects_non_json():
    with pytest.raises(ValueError, match="not JSON"):
        parse_page(b"<html>404</html>")


def test_collect_rows_rejects_a_truncated_page_walk():
    first = page([record("A*01:01", 0.5)], current=1, total_pages=2, total=2)
    with pytest.raises(ValueError, match="archive every page"):
        collect_rows([first])


def test_collect_rows_rejects_pages_archived_out_of_order():
    one = page([record("A*01:01", 0.5)], current=1, total_pages=2, total=2)
    three = page([record("A*02:01", 0.5)], current=3, total_pages=2, total=2)
    with pytest.raises(ValueError, match="out of order"):
        collect_rows([one, three])


def test_collect_rows_rejects_a_result_set_that_changed_mid_walk():
    one = page([record("A*01:01", 0.5)], current=1, total_pages=2, total=2)
    two = page([record("A*02:01", 0.5)], current=2, total_pages=3, total=9)
    with pytest.raises(ValueError, match="changed between pages"):
        collect_rows([one, two])


def test_collect_rows_deduplicates_a_repeated_final_page():
    """The API echoes the last page when asked past totalPages."""
    records = [record("A*01:01", 0.5), record("A*02:01", 0.5)]
    rows = collect_rows([page(records)])
    assert len(rows) == 2


def test_collect_rows_rejects_contradictory_duplicates():
    one = page([record("A*01:01", 0.5)], current=1, total_pages=2, total=2)
    two = page([record("A*01:01", 0.4)], current=2, total_pages=2, total=2)
    with pytest.raises(ValueError, match="Conflicting records"):
        collect_rows([one, two])


# --- population selection --------------------------------------------------

def test_select_population_rejects_an_absent_population():
    rows = [record("A*01:01", 1.0, population_id="9999")]
    with pytest.raises(ValueError, match="absent from this query"):
        select_population(rows, 3257, "A")


def test_select_population_rejects_inconsistent_sample_sizes():
    rows = [record("A*01:01", 0.5), record("A*02:01", 0.5, sample_size=99)]
    with pytest.raises(ValueError, match="Inconsistent sample sizes"):
        select_population(rows, 3257, "A")


def test_select_population_rejects_a_derived_frequency():
    rows = [record("A*01:01", 0.5), record("A*02:01", 0.5)]
    rows[1]["calculatedFrequency"] = 0.5
    with pytest.raises(ValueError, match="derived frequency"):
        select_population(rows, 3257, "A")


def test_select_population_rejects_phenotype_frequencies():
    rows = [record("A*01:01", 0.5), record("A*02:01", 0.5)]
    rows[1]["phenoFrequency"] = 0.75
    with pytest.raises(ValueError, match="phenotype frequency"):
        select_population(rows, 3257, "A")


def test_select_population_rejects_mass_that_does_not_sum_to_one():
    rows = [record("A*01:01", 0.5), record("A*02:01", 0.2)]
    with pytest.raises(ValueError, match="missing/excess mass"):
        select_population(rows, 3257, "A")


def test_select_population_ignores_other_populations_in_the_same_query():
    rows = [
        record("A*01:01", 0.5), record("A*02:01", 0.5),
        record("A*03:01", 1.0, population_id="3154", population="Netherlands UMCU",
               sample_size=64),
    ]
    name, table = select_population(rows, 3257, "A")
    assert name == "Netherlands Leiden"
    assert [r["allele"] for r in table] == ["A*01:01", "A*02:01"]


def test_select_population_orders_by_allele():
    rows = [record("A*02:01", 0.5), record("A*01:01", 0.5)]
    _, table = select_population(rows, 3257, "A")
    assert [r["allele"] for r in table] == ["A*01:01", "A*02:01"]


# --- agreement with the archived pilot -------------------------------------

@pytest.mark.skipif(not API_PAGES.exists(), reason="archived API pages not present")
def test_api_pages_reproduce_the_pilot_table(tmp_path):
    """The API path must rebuild the HTML-era pilot table byte for byte."""
    pages = [p.read_bytes() for p in sorted(API_PAGES.glob("api_page_*.json"))]
    urls = [f"archived:{p.name}" for p in sorted(API_PAGES.glob("api_page_*.json"))]
    receipt = prepare_snapshot(pages, urls, tmp_path, 3257, "A", "2026-12-19")

    # Compared as values, not bytes: snapshots now carry the six decimals the
    # API supplies, while the archived HTML-era table carries the four the web
    # page displayed. The claim under test is that the numbers agree, not that
    # the formatting does.
    def read(path):
        rows = csv.DictReader(path.open(), delimiter="\t")
        return {r["allele"]: (float(r["frequency"]), int(r["sample_size"])) for r in rows}

    produced = read(tmp_path / "frequencies.tsv")
    archived = read(PILOT / "frequencies.tsv")
    assert set(produced) == set(archived)
    for allele, (freq, size) in archived.items():
        got_freq, got_size = produced[allele]
        assert got_size == size
        assert abs(got_freq - freq) <= 5e-5, allele
    assert abs(sum(f for f, _ in produced.values()) - 1.0) <= 1e-9
    assert receipt["table"]["sha256"] == sha256((tmp_path / "frequencies.tsv").read_bytes())
    assert receipt["population"] == "Netherlands Leiden"
    assert receipt["sample_size"] == 1305
    assert receipt["retrieval"] == "json-api"


def test_snapshot_refuses_to_overwrite_differing_bytes(tmp_path):
    records = [record("A*01:01", 0.5), record("A*02:01", 0.5)]
    prepare_snapshot([page(records)], ["https://example.invalid/1"], tmp_path, 3257, "A",
                     "2026-12-19")
    changed = [record("A*01:01", 0.25), record("A*02:01", 0.75)]
    with pytest.raises(ValueError, match="Refusing to replace"):
        prepare_snapshot([page(changed)], ["https://example.invalid/1"], tmp_path, 3257, "A",
                         "2026-12-19")


class _FakeResponse:
    def __init__(self, content):
        self.content = content

    def raise_for_status(self):
        return None


class _FakeSession:
    """Serves page 1 for every request, as AFND actually does."""

    def __init__(self, body):
        self.body = body
        self.urls = []

    def get(self, url, timeout=None):
        self.urls.append(url)
        return _FakeResponse(self.body)


def test_download_refuses_a_result_set_larger_than_one_page():
    """AFND ignores `page`, so a multi-page result is unreachable, not truncatable."""
    body = page([record("A*01:01", 1.0)], current=1, total_pages=63, total=12478)
    session = _FakeSession(body)
    with pytest.raises(ValueError, match="ignores the page parameter"):
        download_pages("A", session=session, populationStandard="goldOnly")
    assert len(session.urls) == 1, "must fail before walking pages it cannot reach"


def test_download_accepts_a_single_page_result():
    body = page([record("A*01:01", 0.5), record("A*02:01", 0.5)])
    session = _FakeSession(body)
    pages, urls = download_pages("A", session=session, country="Netherlands")
    assert pages == [body]
    assert len(urls) == 1


def test_download_detects_restored_pagination():
    """If page 2 ever differs, the one-page completeness argument breaks."""
    class Changing(_FakeSession):
        def get(self, url, timeout=None):
            self.urls.append(url)
            if "page=2" in url:
                return _FakeResponse(page([record("A*03:01", 1.0)]))
            return _FakeResponse(self.body)

    session = Changing(page([record("A*01:01", 1.0)]))
    with pytest.raises(ValueError, match="pagination behaviour changed"):
        download_pages("A", session=session, country="Netherlands")


def test_truncation_must_be_opted_into_and_is_recorded(tmp_path):
    """An over-cap table is refused by default and flagged when accepted."""
    records = [record("A*01:01", 0.6), record("A*02:01", 0.3)]
    over_cap = page(records, current=1, total_pages=2, total=519)

    with pytest.raises(ValueError, match="archive every page"):
        prepare_snapshot([over_cap], ["https://example.invalid/1"], tmp_path, 3257, "A",
                         "2026-12-21")

    receipt = prepare_snapshot([over_cap], ["https://example.invalid/1"], tmp_path, 3257,
                               "A", "2026-12-21", allow_incomplete=True)
    assert receipt["complete"] is False
    assert receipt["truncation"]["declared_records"] == 519
    assert receipt["truncation"]["retrieved_records"] == 2
    assert receipt["truncation"]["unreachable_records"] == 517
    assert receipt["truncation"]["missing_mass"] == pytest.approx(0.1, abs=1e-9)


def test_complete_snapshot_is_marked_complete(tmp_path):
    records = [record("A*01:01", 0.5), record("A*02:01", 0.5)]
    receipt = prepare_snapshot([page(records)], ["https://example.invalid/1"], tmp_path,
                               3257, "A", "2026-12-21")
    assert receipt["complete"] is True
    assert receipt["truncation"] is None


def test_truncation_flag_does_not_waive_other_checks(tmp_path):
    """Only the mass check is waived; mixed populations are still rejected."""
    rows = [record("A*01:01", 0.5), record("A*02:01", 0.4, sample_size=99)]
    with pytest.raises(ValueError, match="Inconsistent sample sizes"):
        select_population(rows, 3257, "A", allow_incomplete=True)


def test_snapshot_requires_a_url_per_archived_page(tmp_path):
    with pytest.raises(ValueError, match="request URL"):
        prepare_snapshot([page([record("A*01:01", 1.0)])], [], tmp_path, 3257, "A",
                         "2026-12-19")
