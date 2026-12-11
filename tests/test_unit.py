"""Fast tests that don't need minimap2/gofasta/usher."""
import os
import re
import subprocess
import sys
from types import SimpleNamespace

import pytest

from conftest import REPO_DIR
from pangolin.utils import data_checks, dependency_checks
from pangolin.utils.initialising import set_up_analysis_mode, get_snakefile
from pangolin.utils.config import KEY_USHER_PB, usher_files


# ---- analysis modes ----

@pytest.mark.parametrize("arg,expected", [
    (None, "usher"),
    ("usher", "usher"),
    ("accurate", "usher"),
    ("scorpio", "scorpio"),
])
def test_analysis_mode_accepted(arg, expected):
    assert set_up_analysis_mode(arg, "usher") == expected


@pytest.mark.parametrize("arg", ["fast", "pangolearn"])
def test_pangolearn_modes_rejected_with_clear_message(arg, capsys):
    with pytest.raises(SystemExit) as e:
        set_up_analysis_mode(arg, "usher")
    assert e.value.code != 0
    assert "removed" in capsys.readouterr().err


@pytest.mark.parametrize("arg", ["USHER", "plearn", "", "usher ", "random"])
def test_invalid_analysis_modes_rejected(arg):
    if arg == "":
        # empty string is falsy: treated as "not given"
        assert set_up_analysis_mode(arg, "usher") == "usher"
        return
    with pytest.raises(SystemExit):
        set_up_analysis_mode(arg, "usher")


def test_snakefiles_for_every_mode_exist():
    thisdir = REPO_DIR / "pangolin"
    for mode in ["usher", "preprocessing"]:
        assert os.path.exists(get_snakefile(str(thisdir), mode))
    assert get_snakefile(str(thisdir), "scorpio") == ""


def test_help_has_no_pangolearn(capsys):
    from pangolin import command
    with pytest.raises(SystemExit) as e:
        command.main(sysargs=["--help"])
    assert e.value.code == 0
    assert "pangolearn" not in capsys.readouterr().out.lower()


# ---- gofasta compatibility ----

def test_gofasta_2_options(monkeypatch):
    monkeypatch.setattr(dependency_checks, "gofasta_major_version", lambda: 2)
    opts = dependency_checks.gofasta_toma_options(266, 29674, 4, "/ref.fasta")
    assert opts == "-T 4 --start 266 --end 29674 --pad"


def test_gofasta_1_options_convert_to_0_based_start(monkeypatch):
    monkeypatch.setattr(dependency_checks, "gofasta_major_version", lambda: 1)
    opts = dependency_checks.gofasta_toma_options(266, 29674, 4, "/ref.fasta")
    assert "--trimstart 265 " in opts
    assert "--trimend 29674 " in opts
    assert "-t 4 " in opts and "--trim" in opts and "--pad" in opts
    assert "--start" not in opts and "-T" not in opts


def test_gofasta_1_options_quote_reference_path(monkeypatch):
    monkeypatch.setattr(dependency_checks, "gofasta_major_version", lambda: 1)
    opts = dependency_checks.gofasta_toma_options(266, 29674, 1, "/path with spaces/it's ref.fasta")
    import shlex
    assert shlex.quote("/path with spaces/it's ref.fasta") in opts


def test_gofasta_unknown_version_uses_current_options(monkeypatch):
    monkeypatch.setattr(dependency_checks, "gofasta_major_version", lambda: None)
    assert "--start" in dependency_checks.gofasta_toma_options(266, 29674, 1, "/ref.fasta")


@pytest.mark.parametrize("output,expected", [
    ("gofasta version 2.0.0\n", 2),
    ("gofasta version 1.2.3\n", 1),
    ("gofasta version v3.1.0", 3),
    ("gofasta version 0.0.5", 0),
    ("something unexpected", None),
    ("", None),
])
def test_gofasta_version_parsing(monkeypatch, output, expected):
    monkeypatch.setattr(dependency_checks.subprocess, "run", lambda *a, **k: SimpleNamespace(stdout=output))
    assert dependency_checks.gofasta_major_version() == expected


def test_gofasta_version_when_not_installed(monkeypatch):
    def missing(*a, **k):
        raise FileNotFoundError("gofasta")
    monkeypatch.setattr(dependency_checks.subprocess, "run", missing)
    assert dependency_checks.gofasta_major_version() is None


def test_gofasta_version_when_command_fails(monkeypatch):
    def fails(*a, **k):
        raise subprocess.CalledProcessError(1, "gofasta")
    monkeypatch.setattr(dependency_checks.subprocess, "run", fails)
    assert dependency_checks.gofasta_major_version() is None


# ---- old data directories ----

def test_pangolearn_models_are_reported(tmp_path, capsys):
    (tmp_path / "data").mkdir()
    for fn in ["randomForest_v1.joblib", "randomForestHeaders_v1.joblib", "lineageTree.pb"]:
        (tmp_path / "data" / fn).write_text("x")
    found = data_checks.warn_if_pangolearn_models(str(tmp_path))
    assert sorted(os.path.basename(f) for f in found) == ["randomForestHeaders_v1.joblib", "randomForest_v1.joblib"]
    err = capsys.readouterr().err
    assert "ignoring pangoLEARN" in err and "randomForest_v1.joblib" in err


def test_no_warning_without_pangolearn_models(tmp_path, capsys):
    (tmp_path / "lineageTree.pb").write_text("x")
    assert data_checks.warn_if_pangolearn_models(str(tmp_path)) == []
    assert capsys.readouterr().err == ""


def test_missing_usher_tree_is_an_error(tmp_path):
    (tmp_path / "randomForest_v1.joblib").write_text("x")
    with pytest.raises(SystemExit):
        data_checks.get_datafiles(str(tmp_path), usher_files, {})


def test_usher_tree_found_in_nested_datadir(tmp_path):
    (tmp_path / "a" / "b").mkdir(parents=True)
    (tmp_path / "a" / "b" / "lineageTree.pb").write_text("x")
    config = {}
    data_checks.get_datafiles(str(tmp_path), usher_files, config)
    assert config[KEY_USHER_PB] == str(tmp_path / "a" / "b" / "lineageTree.pb")


# ---- duplicate sequence names ----

def _write(path, text, compression=None):
    import gzip, lzma
    opener = {"gz": gzip.open, "xz": lzma.open}.get(compression, open)
    with opener(path, "wt") as f:
        f.write(text)
    return str(path)


@pytest.mark.parametrize("compression", [None, "gz", "xz"])
def test_find_duplicate_names(tmp_path, compression):
    from pangolin.utils.preprocessing import find_duplicate_names
    suffix = f".{compression}" if compression else ""
    query = _write(tmp_path / f"q.fasta{suffix}",
                   ">a\nACGT\n>b\nACGT\n>a\nTTTT\n>c d\nAC\n>c,d\nAC\n>c_d\nAC\n>e\nAC\n", compression)
    assert find_duplicate_names(query) == {"a": 2, "c_d": 3}


def test_find_duplicate_names_none(tmp_path):
    from pangolin.utils.preprocessing import find_duplicate_names
    assert find_duplicate_names(_write(tmp_path / "q.fasta", ">a\nAC\n>b\nAC\n")) == {}
    assert find_duplicate_names(_write(tmp_path / "e.fasta", "")) == {}


def test_find_duplicate_names_windows_line_endings(tmp_path):
    from pangolin.utils.preprocessing import find_duplicate_names
    query = tmp_path / "q.fasta"
    query.write_bytes(b">a\r\nAC\r\n>a\r\nAC\r\n")
    assert find_duplicate_names(str(query)) == {"a": 2}


# ---- packaging: nothing should pull in or need the pangoLEARN stack ----

REMOVED = ["scikit-learn", "sklearn", "joblib"]


def test_pyproject_has_no_pangolearn_dependencies():
    tomllib = pytest.importorskip("tomllib")
    with open(REPO_DIR / "pyproject.toml", "rb") as f:
        project = tomllib.load(f)["project"]
    deps = list(project.get("dependencies", []))
    for extra in project.get("optional-dependencies", {}).values():
        deps += extra
    names = [re.split(r"[<>=!~ \[;]", d, maxsplit=1)[0].lower() for d in deps]
    assert not set(names) & set(REMOVED)


def test_environment_yml_has_no_pangolearn_dependencies():
    text = (REPO_DIR / "environment.yml").read_text().lower()
    for name in REMOVED:
        assert name not in text


def test_setup_py_scripts_exist():
    text = (REPO_DIR / "setup.py").read_text()
    scripts = re.findall(r"^\s*'([^']+\.smk)'", text, flags=re.M)
    assert scripts, "no snakefiles listed in setup.py"
    for script in scripts:
        assert (REPO_DIR / script).exists(), script


def test_pangolin_imports_without_pangolearn_stack():
    # run in a fresh interpreter with the pangoLEARN stack made unimportable
    # (tabulate and PuLP are not blocked: snakemake needs and installs them itself)
    code = (
        "import sys\n"
        "for m in ['sklearn', 'joblib']:\n"
        "    sys.modules[m] = None\n"
        "import pangolin.command, pangolin.utils.report_collation, pangolin.utils.preprocessing\n"
    )
    env = dict(os.environ, PYTHONPATH=str(REPO_DIR) + os.pathsep + os.environ.get("PYTHONPATH", ""))
    result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=env)
    assert result.returncode == 0, result.stderr
