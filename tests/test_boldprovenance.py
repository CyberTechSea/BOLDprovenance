#!/usr/bin/env python3
"""
Regression tests for BOLDprovenance. No network and no data package needed:
each test builds a small Parquet fixture with known composition and checks the
counts against values computed by hand.

    pip install pytest pyarrow
    pytest tests/ -v
"""

import csv
import json
import os
import subprocess
import sys
import tempfile

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

COLUMNS = ["processid", "sampleid", "inst", "insdc_acs", "marker_code",
           "processid_minted_date", "kingdom", "phylum", "class", "order"]


def make_package(path, rows):
    table = pa.table({c: [r.get(c, "") for r in rows] for c in COLUMNS})
    pq.write_table(table, path)


def fixture_rows():
    """400 imported, 300 native+deposited, 300 native+exclusive, 100 non-COI.
    Expected for class Bivalvia: 1100 records, imported 36.36%,
    deposited 27.27%, exclusive 36.36%, shared 63.64%."""
    rows = []
    for i in range(400):
        rows.append(dict(processid=f"GBA{i}-24", sampleid=f"OR{i:06d}",
                         inst="Mined from GenBank, NCBI", insdc_acs=f"OR{i:06d}",
                         marker_code="COI-5P", processid_minted_date="2021-03-01",
                         kingdom="Animalia", phylum="Mollusca",
                         **{"class": "Bivalvia", "order": "Ostreida"}))
    for i in range(300):
        rows.append(dict(processid=f"MOLL{i}-14", sampleid=f"S{i}",
                         inst="Centre for Biodiversity Genomics",
                         insdc_acs=f"KX{i:06d}", marker_code="COI-5P",
                         processid_minted_date="2019-01-01",
                         kingdom="Animalia", phylum="Mollusca",
                         **{"class": "Bivalvia", "order": "Ostreida"}))
    for i in range(300):
        rows.append(dict(processid=f"NAT{i}-15", sampleid=f"N{i}",
                         inst="Centre for Biodiversity Genomics", insdc_acs="",
                         marker_code="COI-5P", processid_minted_date="2020-01-01",
                         kingdom="Animalia", phylum="Mollusca",
                         **{"class": "Bivalvia", "order": "Ostreida"}))
    for i in range(100):
        rows.append(dict(processid=f"S16{i}-15", sampleid=f"M{i}",
                         inst="Centre for Biodiversity Genomics", insdc_acs="",
                         marker_code="16S", processid_minted_date="2020-01-01",
                         kingdom="Animalia", phylum="Mollusca",
                         **{"class": "Bivalvia", "order": "Ostreida"}))
    return rows


@pytest.fixture(scope="module")
def package():
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "fixture.parquet")
        make_package(p, fixture_rows())
        yield p, d


def run(script, *args):
    r = subprocess.run([sys.executable, os.path.join(ROOT, script), *args],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r


def read_csv(path, taxon, rank="class"):
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row.get("taxon") == taxon and row.get("rank", rank) == rank:
                return row
    raise AssertionError(f"{taxon} not found in {path}")


def test_bidirectional_partition(package):
    pkg, d = package
    out = os.path.join(d, "bi.csv")
    run("bidirectional.py", "--package", pkg, "--out", out, "--min-records", "10")
    r = read_csv(out, "Bivalvia")
    assert r["total_records"] == "1100"
    assert r["imported_pct"] == "36.36"
    assert r["deposited_pct"] == "27.27"
    assert r["exclusive_pct"] == "36.36"
    assert r["shared_with_insdc_pct"] == "63.64"


def test_coi_restriction_excludes_other_markers(package):
    pkg, d = package
    out = os.path.join(d, "bi_coi.csv")
    run("bidirectional.py", "--package", pkg, "--out", out,
        "--min-records", "10", "--coi-only")
    assert read_csv(out, "Bivalvia")["total_records"] == "1000"


def test_census_counts_and_coi(package):
    pkg, d = package
    out = os.path.join(d, "census.csv")
    run("bcdm_census.py", "--package", pkg, "--out", out,
        "--min-records", "10", "--progress", "0")
    r = read_csv(out, "Bivalvia")
    assert r["total_records"] == "1100"
    assert r["mined_pct"] == "36.36"
    # 400 imported are COI; 1000 records are COI overall
    assert r["coi_records"] == "1000"
    assert r["coi_mined_pct"] == "40.0"


def test_gb_prefix_alone_does_not_mark_a_record_as_imported(package):
    """The conservative criterion must ignore a GB prefix when the institution
    field names a real collection. This is the distinction the audit exists to
    establish, and a regression here would silently inflate every figure."""
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "gb.parquet")
        rows = [dict(processid=f"GBIF{i}-19", sampleid=f"FIELD-{i}",
                     inst="University of Guelph", insdc_acs="",
                     marker_code="COI-5P", processid_minted_date="2019-01-01",
                     kingdom="Animalia", phylum="Mollusca",
                     **{"class": "Bivalvia", "order": "Ostreida"})
                for i in range(50)]
        make_package(p, rows)
        out = os.path.join(d, "bi.csv")
        run("bidirectional.py", "--package", p, "--out", out, "--min-records", "10")
        r = read_csv(out, "Bivalvia")
        assert r["imported_pct"] == "0.0"
        assert r["exclusive_pct"] == "100.0"


def test_audit_separates_the_four_cells(package):
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "audit.parquet")
        rows = []
        for i in range(30):          # both criteria
            rows.append(dict(processid=f"GBA{i}-24", sampleid=f"OR{i:06d}",
                             inst="Mined from GenBank, NCBI",
                             insdc_acs=f"OR{i:06d}", marker_code="COI-5P"))
        for i in range(10):          # institution only
            rows.append(dict(processid=f"ABET{i}-20", sampleid=f"MT{i:06d}",
                             inst="Mined from GenBank, NCBI", insdc_acs="",
                             marker_code="COI-5P"))
        for i in range(20):          # prefix only
            rows.append(dict(processid=f"GBX{i}-04", sampleid=f"{i}",
                             inst="", insdc_acs=f"AY{i:06d}",
                             marker_code="COI-5P"))
        for i in range(40):          # neither
            rows.append(dict(processid=f"CBG{i}-21", sampleid=f"BIOUG{i}",
                             inst="Centre for Biodiversity Genomics",
                             insdc_acs="", marker_code="COI-5P"))
        make_package(p, rows)
        out = os.path.join(d, "audit.json")
        run("audit_mined.py", "--package", p, "--out", out, "--examples", "3")
        with open(out, encoding="utf-8") as fh:
            a = json.load(fh)
        assert a["counts"] == {"both": 30, "inst_only": 10,
                               "prefix_only": 20, "neither": 40}
        assert a["with_insdc_acs"]["prefix_only"] == 20


def test_null_test_reports_the_denominator_free_form():
    """Constructed so the shared-denominator form shows an association and the
    denominator-free form does not — the situation the test exists to detect."""
    import numpy as np
    rng = np.random.default_rng(1)
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "census.csv")
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["rank", "taxon", "total_records", "mined_records",
                        "mined_by_gb_prefix_only", "top_native_share_of_total"])
            for i in range(60):
                total = int(rng.integers(2000, 50000))
                imported = int(total * rng.uniform(0.05, 0.9))
                native = total - imported
                top = int(native * rng.uniform(0.05, 0.95))
                w.writerow(["class", f"T{i}", total, imported, 0,
                            round(100 * top / total, 2)])
        r = run("null_test.py", "--census", path, "--iterations", "300")
        assert "denominator-free form" in r.stdout
        assert "NULL SIMULATION" in r.stdout
        assert "VERDICT" in r.stdout
