"""
End-to-end tests: run pangolin on real and deliberately awkward input.
These need minimap2, gofasta, usher and faToVcf (i.e. the conda environment) and are skipped without them.
"""
import gzip
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import (
    REFERENCE_LENGTH, REPO_DIR, TEST_DIR, TEST_SEQS, TEST_SEQS_XZ, TRIM_END, TRIM_START,
    lineages, make_old_datadir, read_fasta, read_report, requires_tools, run_pangolin, write_fasta,
)
from pangolin.utils.config import FINAL_HEADER

pytestmark = requires_tools

TEST_DATA = TEST_DIR / "test-data"


@pytest.fixture(scope="module")
def plain_run(tmp_path_factory):
    outdir = tmp_path_factory.mktemp("plain")
    status, rows = run_pangolin([TEST_SEQS], outdir)
    assert status == 0
    return rows


# ---- the basics ----

def test_cmd_line(tmp_path):
    status, rows = run_pangolin(["--analysis-mode", "usher", TEST_DATA / "sequence1.fasta"], tmp_path)
    assert status == 0
    assert any(row["scorpio_call"] == "Delta (B.1.617.2-like)" for row in rows)


def test_cmd_line_partial_datadir(tmp_path):
    # datadir with just the `constellations` data
    status, rows = run_pangolin(["--datadir", TEST_DATA / "datadir1", "--analysis-mode", "usher",
                                 TEST_DATA / "sequence1.fasta"], tmp_path)
    assert status == 0
    assert any(row["scorpio_call"] == "Delta (B.1.617.2-like-with-bells)" for row in rows)


def test_expected_assignments(plain_run, expected_assignments):
    assert lineages(plain_run) == expected_assignments


def test_report_has_one_row_per_input_in_input_order(plain_run, test_seqs):
    assert [row["taxon"] for row in plain_run] == list(test_seqs)


def test_report_header(plain_run):
    assert list(plain_run[0].keys()) == FINAL_HEADER


def test_failed_qc_sequences_are_unassigned_with_a_reason(plain_run):
    for row in plain_run:
        if row["qc_status"] == "fail":
            assert row["lineage"] == "Unassigned"
            assert row["qc_notes"]


@pytest.mark.parametrize("compression", ["gz", "xz"])
def test_compressed_input_matches_plain(tmp_path, plain_run, compression):
    if compression == "gz":
        query = tmp_path / "test_seqs.fasta.gz"
        with open(TEST_SEQS, "rb") as f, gzip.open(query, "wb") as out:
            shutil.copyfileobj(f, out)
    else:
        query = TEST_SEQS_XZ
    status, rows = run_pangolin([query], tmp_path / "out")
    assert status == 0
    assert lineages(rows) == lineages(plain_run)


# ---- awkward but valid input ----

@pytest.fixture(scope="module")
def awkward_run(tmp_path_factory):
    """
    Variants of real sequences that should give the same calls as the originals, run from a directory
    with spaces in its path (common on shared/cloud drives), writing the alignment too.
    """
    seqs = read_fasta(TEST_SEQS)
    b117, usa = seqs["b117"], seqs["USA_seq"]
    reference = next(iter(read_fasta(REPO_DIR / "pangolin" / "data" / "reference.fasta").values()))
    workdir = tmp_path_factory.mktemp("awkward") / "dir with spaces"
    workdir.mkdir()
    records = [
        ("name with spaces, and commas", b117),
        ("lowercase", b117.lower()),
        ("gapped", "-" * 50 + b117[:1000] + "---" + b117[1000:]),
        ("wrapped", b117),
        ("identical_1", usa),
        ("identical_2", usa),
        ("iupac_codes", usa[:5000] + "RYKMSW" + usa[5006:]),
        ("reference_itself", reference),
        ("b117", b117),
        ("USA_seq", usa),
    ]
    query = workdir / "query file.fasta"
    write_fasta(query, records)
    # rewrite one record wrapped at 60 characters
    text = query.read_text().replace(f">wrapped\n{b117}\n",
                                     ">wrapped\n" + "\n".join(b117[i:i + 60] for i in range(0, len(b117), 60)) + "\n")
    query.write_text(text)
    outdir = workdir / "out dir"
    status, rows = run_pangolin([query, "--alignment"], outdir)
    assert status == 0
    return {"rows": rows, "names": [name for name, _ in records],
            "alignment": read_fasta(outdir / "alignment.fasta"), "reference": reference}


def test_awkward_names_are_kept_in_report(awkward_run):
    assert [row["taxon"] for row in awkward_run["rows"]] == awkward_run["names"]


@pytest.mark.parametrize("variant", ["name with spaces, and commas", "lowercase", "gapped", "wrapped"])
def test_formatting_variants_get_same_call_as_original(awkward_run, variant):
    calls = lineages(awkward_run["rows"])
    assert calls[variant] == calls["b117"] == "B.1.1.7"


def test_identical_sequences_both_assigned(awkward_run):
    calls = lineages(awkward_run["rows"])
    assert calls["identical_1"] == calls["identical_2"] == calls["USA_seq"]


def test_iupac_codes_dont_change_call(awkward_run):
    calls = lineages(awkward_run["rows"])
    assert calls["iupac_codes"] == calls["USA_seq"]


def test_reference_is_lineage_a(awkward_run):
    assert lineages(awkward_run["rows"])["reference_itself"] == "A"


def test_alignment_is_reference_length_and_trimmed(awkward_run):
    alignment = awkward_run["alignment"]
    assert alignment, "no alignment written"
    for name, seq in alignment.items():
        assert len(seq) == REFERENCE_LENGTH, name
        assert set(seq[:TRIM_START - 1]) <= {"N"}, f"{name}: bases kept before position {TRIM_START}"
        assert set(seq[TRIM_END:]) <= {"N"}, f"{name}: bases kept after position {TRIM_END}"


def test_reference_is_masked_outside_trim_window(reference_seq):
    # The reference is N outside the trim window, so nothing can be aligned there and a trim window that is
    # too wide is harmless. A window that is too narrow loses real bases: see the boundary test below.
    assert set(reference_seq[:TRIM_START - 1]) == {"N"}
    assert set(reference_seq[TRIM_END:]) == {"N"}
    assert reference_seq[TRIM_START - 1] != "N" and reference_seq[TRIM_END - 1] != "N"


def test_alignment_trim_boundaries_are_exact(awkward_run):
    # catches trim coordinates that cut off the first or last unmasked reference position
    seq = awkward_run["alignment"]["reference_itself"]
    reference = awkward_run["reference"]
    assert seq[TRIM_START - 1] == reference[TRIM_START - 1] != "N"
    assert seq[TRIM_END - 1] == reference[TRIM_END - 1] != "N"
    kept = seq[TRIM_START - 1:TRIM_END]
    assert all(a == b or a == "N" for a, b in zip(kept, reference[TRIM_START - 1:TRIM_END]))
    assert kept.count("N") < 0.01 * len(kept)


def test_alignment_names_are_sanitised(awkward_run):
    assert "name_with_spaces__and_commas" in awkward_run["alignment"]


def test_windows_line_endings(tmp_path, test_seqs):
    query = write_fasta(tmp_path / "crlf.fasta", [("b117", test_seqs["b117"])], wrap=70, newline="\r\n")
    status, rows = run_pangolin([query], tmp_path / "out")
    assert status == 0
    assert lineages(rows) == {"b117": "B.1.1.7"}


# ---- modes and options ----

@pytest.mark.parametrize("mode", ["fast", "pangolearn"])
def test_removed_modes_exit_with_error(tmp_path, mode):
    with pytest.raises(SystemExit) as e:
        run_pangolin(["--analysis-mode", mode, TEST_SEQS], tmp_path)
    assert e.value.code != 0
    assert not (tmp_path / "lineage_report.csv").exists()


def test_scorpio_mode_only_assigns_vocs(tmp_path):
    status, rows = run_pangolin(["--analysis-mode", "scorpio", TEST_SEQS], tmp_path)
    assert status == 0
    calls = lineages(rows)
    assert calls["b117"] == "B.1.1.7"
    assert calls["USA_seq"] == "Unassigned"


# ---- old data directories (as released alongside pangoLEARN) ----

def test_old_datadir_with_pangolearn_models_warns_and_uses_usher(tmp_path, capsys):
    datadir = make_old_datadir(tmp_path / "old", version="1.21")
    status, rows = run_pangolin(["--datadir", datadir, "--use-old-datadir", TEST_SEQS], tmp_path / "out")
    assert status == 0
    err = capsys.readouterr().err
    assert "ignoring pangoLEARN model files" in err
    assert {row["version"] for row in rows if row["note"].startswith("Usher")} == {"PUSHER-v1.21"}


def test_old_datadir_without_tree_is_an_error(tmp_path):
    datadir = make_old_datadir(tmp_path / "old", include_tree=False)
    with pytest.raises(SystemExit) as e:
        run_pangolin(["--datadir", datadir, "--use-old-datadir", TEST_SEQS], tmp_path / "out")
    assert e.value.code != 0


def test_old_datadir_without_tree_but_usher_tree_given(tmp_path):
    import pangolin_data
    tree = Path(pangolin_data.__path__[0]) / "data" / "lineageTree.pb"
    datadir = make_old_datadir(tmp_path / "old", include_tree=False)
    status, rows = run_pangolin(["--datadir", datadir, "--use-old-datadir", "--usher-tree", tree,
                                 TEST_SEQS], tmp_path / "out")
    assert status == 0
    assert lineages(rows)["b117"] == "B.1.1.7"


def test_older_datadir_ignored_without_use_old_datadir(tmp_path, capsys):
    datadir = make_old_datadir(tmp_path / "old", version="0.0.1", include_tree=False)
    status, rows = run_pangolin(["--datadir", datadir, TEST_SEQS], tmp_path / "out")
    assert status == 0
    assert "Ignoring pangolin_data" in capsys.readouterr().err


# ---- bad input ----

def test_empty_input_gives_empty_report(tmp_path):
    query = tmp_path / "empty.fasta"
    query.write_text("")
    status, rows = run_pangolin([query], tmp_path / "out")
    assert status == 0
    assert rows == []


def test_non_fasta_input_fails(tmp_path):
    query = tmp_path / "notes.txt"
    query.write_text("this is not a fasta file\n")
    with pytest.raises((SystemExit, ValueError)):
        run_pangolin([query], tmp_path / "out")
    assert not (tmp_path / "out" / "lineage_report.csv").exists()


def test_too_many_query_files(tmp_path):
    with pytest.raises(SystemExit) as e:
        run_pangolin([TEST_SEQS, TEST_SEQS], tmp_path)
    assert e.value.code != 0


def test_duplicate_names_keep_first_with_warning(tmp_path, test_seqs, capsys):
    query = write_fasta(tmp_path / "dups.fasta", [
        ("same", test_seqs["b117"]),
        ("USA_seq", test_seqs["USA_seq"]),
        ("same", test_seqs["outgroup_A"]),
        ("same", test_seqs["Japan_seq"]),
    ])
    status, rows = run_pangolin([query, "--alignment"], tmp_path / "out")
    assert status == 0
    err = capsys.readouterr().err
    assert "more than once" in err and "same (3 times)" in err
    # one row per name, in first-seen order, and the call is for the first sequence
    assert [row["taxon"] for row in rows] == ["same", "USA_seq"]
    assert lineages(rows) == {"same": "B.1.1.7", "USA_seq": "B.1.314"}
    assert list(read_fasta(tmp_path / "out" / "alignment.fasta")) == ["same", "USA_seq"]


def test_names_differing_only_by_space_or_comma_count_as_duplicates(tmp_path, test_seqs, capsys):
    query = write_fasta(tmp_path / "dups.fasta", [
        ("seq 1", test_seqs["b117"]),
        ("seq,1", test_seqs["outgroup_A"]),
    ])
    status, rows = run_pangolin([query], tmp_path / "out")
    assert status == 0
    assert "seq_1 (2 times)" in capsys.readouterr().err
    assert lineages(rows) == {"seq 1": "B.1.1.7"}


def test_no_duplicate_warning_for_unique_names(tmp_path, test_seqs, capsys):
    query = write_fasta(tmp_path / "q.fasta", [("a", test_seqs["b117"]), ("b", test_seqs["b117"])])
    status, rows = run_pangolin([query], tmp_path / "out")
    assert status == 0
    assert "more than once" not in capsys.readouterr().err
    assert lineages(rows) == {"a": "B.1.1.7", "b": "B.1.1.7"}


@pytest.mark.xfail(strict=True, reason="unconfirmed whether intended: when stdin is not a terminal (CI, cron, workflow "
                                       "managers), a missing query file is read as empty stdin and pangolin succeeds")
def test_missing_query_file_fails_without_a_terminal(tmp_path):
    result = subprocess.run(
        [sys.executable, "-c", "import sys; from pangolin.command import main; sys.exit(main())",
         str(tmp_path / "does_not_exist.fasta"), "-o", str(tmp_path)],
        stdin=subprocess.DEVNULL, capture_output=True, text=True,
        env=dict(os.environ, PYTHONPATH=str(REPO_DIR) + os.pathsep + os.environ.get("PYTHONPATH", "")))
    assert result.returncode != 0


# ---- gofasta 1.x vs 2.x ----

@pytest.mark.skipif(not os.environ.get("PANGOLIN_TEST_GOFASTA_V1"),
                    reason="set PANGOLIN_TEST_GOFASTA_V1 to the path of a gofasta 1.x binary to compare versions")
def test_gofasta_1_and_2_give_identical_results(tmp_path, monkeypatch, plain_run):
    from pangolin.utils.dependency_checks import gofasta_major_version
    assert gofasta_major_version() >= 2, "default gofasta on PATH should be 2.x for this comparison"
    status, rows_v2 = run_pangolin([TEST_SEQS, "--alignment"], tmp_path / "v2")
    assert status == 0

    bindir = tmp_path / "gofasta1"
    bindir.mkdir()
    os.symlink(os.environ["PANGOLIN_TEST_GOFASTA_V1"], bindir / "gofasta")
    monkeypatch.setenv("PATH", f"{bindir}{os.pathsep}{os.environ['PATH']}")
    assert gofasta_major_version() == 1
    status, rows_v1 = run_pangolin([TEST_SEQS, "--alignment"], tmp_path / "v1")
    assert status == 0

    assert read_fasta(tmp_path / "v1" / "alignment.fasta") == read_fasta(tmp_path / "v2" / "alignment.fasta")
    assert lineages(rows_v1) == lineages(rows_v2) == lineages(plain_run)
