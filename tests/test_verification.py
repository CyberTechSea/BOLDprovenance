"""
Tests for the INSDC verification module.

Two of these are regressions on bugs that were found only after a full run, and
that changed results silently rather than failing: an orientation-blind
sequence comparator, and a sample-membership field that one arm could overwrite
for the other. Both are marked below.

    python3 -m pytest tests/ -q

No network: every test here works on constructed inputs.
"""

import importlib.util
import os
import subprocess
import sys
import tempfile

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VERIF = os.path.join(ROOT, "verification")


def load(name):
    spec = importlib.util.spec_from_file_location(
        name, os.path.join(VERIF, name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def verify():
    return load("verify_insdc")


@pytest.fixture(scope="module")
def lca():
    return load("lca_assignment")


@pytest.fixture(scope="module")
def sampler():
    return load("sample_accessions")


# --------------------------------------------------------------------------
# the scripts' own self-tests must pass
# --------------------------------------------------------------------------

@pytest.mark.parametrize("script", ["verify_insdc.py", "lca_assignment.py"])
def test_script_selftest_passes(script):
    r = subprocess.run([sys.executable, os.path.join(VERIF, script),
                        "--selftest"], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    assert "PASSED" in r.stdout


# --------------------------------------------------------------------------
# REGRESSION 1: orientation
# --------------------------------------------------------------------------

def test_reverse_complement_is_not_a_difference(verify):
    """A barcode held on the opposite strand is the same sequence.

    The first comparator tested only the forward orientation and reported these
    as 'differ'. On the real data it inflated the disagreement rate: re-checking
    reclassified 1,448 of 5,748 records, 1,054 of them reverse-complement
    matches. A regression here would overstate the headline result.
    """
    seq = "ACGTTGCA"
    rc = verify.revcomp(seq)
    assert rc == "TGCAACGT"
    out = verify.compare_sequence(seq, rc)
    assert out["seq_relation"] == "identical"
    assert out["orientation"] == "revcomp"


def test_reverse_complement_inside_a_longer_record(verify):
    seq = "ACGTTGCAAATT"
    # The probe must not be its own reverse complement, or the forward test
    # matches first and the orientation claim proves nothing.
    assert verify.revcomp(seq) != seq
    longer = "TTTT" + verify.revcomp(seq) + "GGGG"
    out = verify.compare_sequence(seq, longer)
    assert out["seq_relation"] == "bold_is_substring"
    assert out["orientation"] == "revcomp"


def test_unrelated_sequences_still_differ(verify):
    out = verify.compare_sequence("A" * 200, "C" * 200)
    assert out["seq_relation"] == "differ"


# --------------------------------------------------------------------------
# REGRESSION 2: sample membership
# --------------------------------------------------------------------------

def _tiny_package(path, n=4000):
    """Records whose processid repeats across markers, which is what made the
    two sampling arms collide on one key."""
    rows = {
        "processid": [f"P{i // 3:05d}" for i in range(n)],
        "sampleid": [f"S{i}" for i in range(n)],
        "class": ["Insecta" if i % 2 else "Teleostei" for i in range(n)],
        "order": ["Diptera"] * n,
        "family": ["Culicidae"] * n,
        "species": [f"Genus sp{i % 7}" for i in range(n)],
        "identification": [""] * n,
        "inst": ["Mined from GenBank, NCBI" if i % 5 == 0 else "Some Museum"
                 for i in range(n)],
        "insdc_acs": [f"AB{100000 + i // 3}" for i in range(n)],
        "marker_code": ["COI-5P"] * n,
        "nuc": ["ACGT" * 10] * n,
        "nuc_basecount": [40] * n,
        "sequence_upload_date": ["2020-01-01"] * n,
        "processid_minted_date": ["2020-01-01"] * n,
        "museumid": [""] * n,
        "collection_code": [""] * n,
    }
    pq.write_table(pa.table(rows), path)


def test_uniform_arm_never_exceeds_its_requested_size():
    """The two arms are independent sets, not one overwritten label.

    Membership used to be recorded in a single string field. Because the same
    processid recurs across markers, two different stratified rows could
    collide on the key, and the second marked the first as belonging to both
    arms -- inventing uniform members that were never drawn. The first full run
    reported 5,770 uniform members for --uniform 5000, which is how it was
    caught.
    """
    import csv
    with tempfile.TemporaryDirectory() as d:
        pkg = os.path.join(d, "pkg.parquet")
        out = os.path.join(d, "sample.csv")
        _tiny_package(pkg)
        r = subprocess.run(
            [sys.executable, os.path.join(VERIF, "sample_accessions.py"), pkg,
             "--uniform", "200", "--per-cell", "25",
             "--min-class-records", "10", "--out", out],
            capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
        with open(out, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        uniform = [x for x in rows if x["sample"] in ("uniform", "both")]
        assert len(uniform) <= 200, (
            f"{len(uniform)} uniform members for --uniform 200")
        assert "WARNING" not in r.stderr


# --------------------------------------------------------------------------
# accession field: five things live in it
# --------------------------------------------------------------------------

@pytest.mark.parametrize("raw,accession,category", [
    ("JF840047", "JF840047", "primary"),
    ("HQ543155-SUPPRESSED", "HQ543155", "suppressed"),
    ("NC_035057", "NC_035057", "refseq"),
    ("XR_003306369", "XR_003306369", "refseq"),
    ("Pending (#9989)", "", "pending"),
    ("GRDAV049", "", "unparseable"),
    ("AB123456,CD234567", "AB123456", "primary"),
    ("", "", "none"),
])
def test_accession_categories(sampler, raw, accession, category):
    acs, cat, _ = sampler.classify_accession(raw)
    assert (acs, cat) == (accession, category)


def test_suppressed_accession_stays_queryable(sampler):
    """The bare accession is kept: finding out what INSDC now says about a
    withdrawn record is the point, so it must survive classification."""
    acs, cat, _ = sampler.classify_accession("HM914958-SUPPRESSED")
    assert cat == "suppressed" and acs == "HM914958"


# --------------------------------------------------------------------------
# rank parsing and the lowest common ancestor
# --------------------------------------------------------------------------

INSECT = {"class": "Insecta", "order": "Lepidoptera", "family": "Tortricidae",
          "genus": "", "species": "Clepsis virescana"}


def test_genus_name_is_not_read_as_a_higher_taxon(lca):
    """'-ida' and '-ae' end genus names too, so they are not used as rank
    suffixes. Candida would otherwise be read as an order."""
    assert lca.rank_of("Candida", INSECT) == "genus"
    assert lca.rank_of("Brevicornu", INSECT) == "genus"
    assert lca.rank_of("Tortricidae", INSECT) == "family"
    assert lca.rank_of("Cryptinae", INSECT) == "subfamily"


def test_order_placeholder_costs_three_ranks(lca):
    kind, rank = lca.lca_outcome("Lepidoptera sp. BOLD:AAH5137", INSECT)
    assert (kind, rank) == ("loss", "order")


def test_agreement_is_not_a_loss(lca):
    assert lca.lca_outcome("Clepsis virescana", INSECT) == ("no_loss", "species")


def test_unplaceable_genus_is_not_counted_as_a_loss(lca):
    """A label whose genus is absent from BOLD's lineage cannot be resolved to
    a common ancestor, so it is reported apart rather than counted against."""
    kind, _ = lca.lca_outcome("Chanodichthys dabryi", INSECT)
    assert kind == "cannot_place"


def test_eligibility_excludes_differing_sequences(lca):
    assert "differ" not in lca.SEQ_MATCH
    assert "identical" in lca.SEQ_MATCH
    assert "bold_is_substring" in lca.SEQ_MATCH


# --------------------------------------------------------------------------
# weighting
# --------------------------------------------------------------------------

def test_weighting_corrects_a_deliberately_oversampled_stratum(lca):
    """The small strata are over-sampled on purpose, so an unweighted
    percentage over the pooled sample is an artefact of the design. On the real
    data the raw sequence-disagreement rate is 10.6% and the weighted estimate
    2.8%."""
    frame = {("A", "s", "p"): 1_000, ("B", "s", "p"): 9_000}
    w = lca.Weighted(frame)
    for _ in range(100):
        w.seen(("A", "s", "p")); w.add(("A", "s", "p"), "m", True)
    for i in range(100):
        w.seen(("B", "s", "p")); w.add(("B", "s", "p"), "m", i < 10)
    pct, se, k, n = w.estimate("m")
    assert round(pct, 2) == 19.0          # 1000*1.0 + 9000*0.1 over 10000
    assert round(100 * k / n, 1) == 55.0  # what the raw sample would have said
    assert se > 0
