"""Provenance boundaries and the real, offline pilot import."""

import json
import shutil
from pathlib import Path

import pytest

from hla_sim.database import connect, import_dataset, load_dataset, sha256, validate_frequencies
from hla_sim.fetch_afnd import parse_frequency_page
from hla_sim.simulate import AlleleFrequencyTable

PILOT = Path(__file__).resolve().parents[1] / "data/empirical/afnd_3257_A_2026-09-05"


@pytest.fixture
def conn(tmp_path):
    db = connect(tmp_path / "test.sqlite3")
    yield db
    db.close()


def test_pilot_import_is_idempotent_and_preserves_evidence(conn):
    key = import_dataset(conn, PILOT / "manifest.json")
    assert import_dataset(conn, PILOT / "manifest.json") == key
    assert conn.execute("SELECT count(*) FROM datasets").fetchone()[0] == 1
    assert conn.execute("SELECT count(*) FROM source_files").fetchone()[0] == 3
    table = load_dataset(conn, key)
    assert table.population == "Netherlands Leiden"
    assert len(table.alleles) == 29
    assert table.freqs.sum() == pytest.approx(1)
    assert table.freqs[list(table.alleles).index("A*02:01")] == 0.292


def test_changed_source_rejected_without_partial_import(conn, tmp_path):
    snapshot = tmp_path / "snapshot"
    shutil.copytree(PILOT, snapshot)
    with (snapshot / "frequencies.html").open("ab") as f:
        f.write(b"changed")
    with pytest.raises(ValueError, match="Checksum"):
        import_dataset(conn, snapshot / "manifest.json")
    assert conn.execute("SELECT count(*) FROM datasets").fetchone()[0] == 0


def test_processed_table_must_match_source_even_with_updated_checksum(conn, tmp_path):
    snapshot = tmp_path / "snapshot"
    shutil.copytree(PILOT, snapshot)
    table = snapshot / "frequencies.tsv"
    table.write_text(table.read_text().replace("0.1750", "0.1760").replace("0.2920", "0.2910"))
    path = snapshot / "manifest.json"
    meta = json.loads(path.read_text())
    meta["table"]["sha256"] = sha256(table.read_bytes())
    path.write_text(json.dumps(meta))
    with pytest.raises(ValueError, match="archived AFND"):
        import_dataset(conn, path)
    assert conn.execute("SELECT count(*) FROM datasets").fetchone()[0] == 0


@pytest.mark.parametrize("change", ["source", "frequency", "missing_evidence"])
def test_database_corruption_is_detected_on_load(conn, change):
    key = import_dataset(conn, PILOT / "manifest.json")
    if change == "source":
        conn.execute("UPDATE source_files SET content=?", (b"changed",))
    elif change == "frequency":
        conn.execute("UPDATE allele_frequencies SET frequency=0.1 WHERE allele='A*01:01'")
    else:
        conn.execute("DELETE FROM dataset_sources")
    with pytest.raises(ValueError):
        load_dataset(conn, key)


def test_changed_manifest_cannot_replace_existing_dataset(conn, tmp_path):
    key = import_dataset(conn, PILOT / "manifest.json")
    snapshot = tmp_path / "snapshot"
    shutil.copytree(PILOT, snapshot)
    path = snapshot / "manifest.json"
    meta = json.loads(path.read_text())
    meta["citation"] += " revised"
    path.write_text(json.dumps(meta))
    with pytest.raises(ValueError, match="already exists"):
        import_dataset(conn, path)
    assert load_dataset(conn, key).population == "Netherlands Leiden"


def test_synthetic_generators_label_fixtures_without_study_counts(tmp_path):
    from hla_sim.build_tables import generate_all as zipf
    from hla_sim.synthetic_data import generate_all as dirichlet

    for name, generate in [("zipf", zipf), ("dirichlet", dirichlet)]:
        path = generate(populations=["European (CEU)"], loci=["A"], out_dir=tmp_path / name)[0]
        assert path.name.startswith("synthetic_")
        assert "sample_size" not in path.read_text()
        assert "gold-standard subset" not in path.read_text()
        table = AlleleFrequencyTable.from_tsv(path, allow_synthetic=True)
        assert table.freqs.sum() == pytest.approx(1)


@pytest.mark.parametrize("field,value", [("kind", "synthetic"), ("sample_size", 0),
                                         ("sources", []), ("typing_resolution", "1-field"),
                                         ("citation", ""), ("accessed", "2999-01-01")])
def test_incomplete_or_invalid_metadata_rejected(conn, tmp_path, field, value):
    snapshot = tmp_path / "snapshot"
    shutil.copytree(PILOT, snapshot)
    path = snapshot / "manifest.json"
    meta = json.loads(path.read_text())
    meta[field] = value
    path.write_text(json.dumps(meta))
    with pytest.raises(ValueError):
        import_dataset(conn, path)
    assert conn.execute("SELECT count(*) FROM datasets").fetchone()[0] == 0


@pytest.mark.parametrize("alleles,freqs", [
    (["A*01:01", "A*01:01"], [0.5, 0.5]),
    (["A*01", "A*02:01"], [0.5, 0.5]),
    (["B*01:01", "A*02:01"], [0.5, 0.5]),
    (["A*01:01", "A*02:01"], [0.3, 0.3]),
    (["A*01:01", "A*02:01"], [-0.1, 1.1]),
    (["A*01:01", "A*02:01"], [float("nan"), 0.5]),
    (["A*01:01", "A*02:01"], [float("inf"), 0.5]),
    (["A*01:01", "A*02:01"], [0, 0]),
    ([], []),
])
def test_invalid_frequencies_rejected(alleles, freqs):
    with pytest.raises(ValueError):
        validate_frequencies(alleles, freqs, "A")


def test_rounding_requires_explicit_budget():
    alleles = ["A*01:01", "A*02:01"]
    with pytest.raises(ValueError, match="mass"):
        validate_frequencies(alleles, [0.5, 0.4999], "A")
    freqs, total = validate_frequencies(alleles, [0.5, 0.4999], "A", rounding_tolerance=0.0001)
    assert total == pytest.approx(0.9999)
    assert freqs.sum() == pytest.approx(1)


def test_unverified_tsv_cannot_enter_empirical_simulation(tmp_path):
    path = tmp_path / "afnd_Invented_A.tsv"
    path.write_text("# source: AFND\nallele\tfrequency\nA*01:01\t1\n")
    with pytest.raises(ValueError, match="Unverified"):
        AlleleFrequencyTable.from_tsv(path)
    with pytest.raises(ValueError, match="SYNTHETIC"):
        AlleleFrequencyTable.from_tsv(path, allow_synthetic=True)


def test_complete_afnd_page_parses_but_truncated_page_fails():
    content = (PILOT / "frequencies.html").read_bytes()
    population, rows = parse_frequency_page(content, 3257, "A")
    assert population == "Netherlands Leiden"
    assert len(rows) == 29
    assert {r["sample_size"] for r in rows} == {1305}
    from bs4 import BeautifulSoup
    soup = BeautifulSoup(content, "html.parser")
    soup.find("a", href="pop6001c.asp?pop_id=3257").find_parent("tr").decompose()
    with pytest.raises(ValueError, match="row count"):
        parse_frequency_page(str(soup).encode(), 3257, "A")
