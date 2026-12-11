import csv
import os
import re
import shutil
from pathlib import Path

import pytest

TEST_DIR = Path(__file__).parent
REPO_DIR = TEST_DIR.parent
PACKAGE_TEST_DIR = REPO_DIR / "pangolin" / "test"
TEST_SEQS = PACKAGE_TEST_DIR / "test_seqs.fasta"
TEST_SEQS_XZ = PACKAGE_TEST_DIR / "test_seqs.fasta.xz"
EXPECTED_ASSIGNMENTS = PACKAGE_TEST_DIR / "test_seqs.assignments.csv"
REFERENCE = REPO_DIR / "pangolin" / "data" / "reference.fasta"

REFERENCE_LENGTH = 29903
# alignment is trimmed to these reference positions (1-based, inclusive) and padded with N outside them
TRIM_START = 266
TRIM_END = 29674

EXTERNAL_TOOLS = ["minimap2", "gofasta", "usher", "faToVcf"]
_missing_tools = [tool for tool in EXTERNAL_TOOLS if shutil.which(tool) is None]

# full pangolin runs need the aligners/placement tools from the conda environment
requires_tools = pytest.mark.skipif(bool(_missing_tools), reason=f"external tools not installed: {_missing_tools}")


def read_fasta(path):
    """Ordered {name: sequence}; a repeated name keeps the last sequence."""
    records = {}
    name = None
    with open(path) as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                name = line[1:]
                records[name] = []
            elif name is not None:
                records[name].append(line)
    return {name: "".join(parts) for name, parts in records.items()}


def write_fasta(path, records, wrap=None, newline="\n"):
    """records: list of (name, sequence) pairs, so duplicate names can be written."""
    with open(path, "w", newline="") as f:
        for name, seq in records:
            f.write(f">{name}{newline}")
            if wrap:
                for i in range(0, len(seq), wrap):
                    f.write(seq[i:i + wrap] + newline)
            else:
                f.write(seq + newline)
    return path


def read_report(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def lineages(rows):
    return {row["taxon"]: row["lineage"] for row in rows}


def run_pangolin(args, outdir):
    """Run pangolin in-process. Returns (return value of main, report rows or None)."""
    from pangolin import command
    outdir = Path(outdir)
    status = command.main(sysargs=[str(a) for a in args] + ["-o", str(outdir)])
    report = outdir / "lineage_report.csv"
    return status, (read_report(report) if report.exists() else None)


@pytest.fixture(scope="session")
def test_seqs():
    return read_fasta(TEST_SEQS)


@pytest.fixture(scope="session")
def reference_seq():
    return next(iter(read_fasta(REFERENCE).values()))


@pytest.fixture(scope="session")
def expected_assignments():
    return {row["taxon"]: row["lineage"] for row in read_report(EXPECTED_ASSIGNMENTS)}


def make_old_datadir(dest, version="1.21", include_tree=True, pangolearn_models=True):
    """
    Build a datadir laid out like an older pangolin-data release: the installed pangolin_data files
    (symlinked, as the tree is large) with an older version number, optionally with pangoLEARN
    model files alongside and/or without the UShER tree.
    """
    import pangolin_data
    src = Path(pangolin_data.__path__[0])
    target = Path(dest) / "pangolin_data"
    for root, dirs, files in os.walk(src):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        out = target / Path(root).relative_to(src)
        out.mkdir(parents=True, exist_ok=True)
        for fn in files:
            if fn == "lineageTree.pb" and not include_tree:
                continue
            if fn == "__init__.py" and Path(root) == src:
                text = (Path(root) / fn).read_text()
                text = re.sub(r'^__version__\s*=.*$', f'__version__ = "{version}"', text, flags=re.M)
                (out / fn).write_text(text)
            else:
                os.symlink(Path(root) / fn, out / fn)
    if pangolearn_models:
        for fn in ["randomForest_v1.joblib", "randomForestHeaders_v1.joblib"]:
            (target / "data" / fn).write_bytes(b"not a real model")
    return Path(dest)
