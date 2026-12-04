"""Checks on the repository itself, rather than on analysis results.

These exist because of mistakes that actually happened here: scripts committed
without an executable bit (the processes invoke them by bare name through the
staged bin directory, so a clean clone failed with "Permission denied"), and
generated test data committed with CRLF endings, which left a fresh clone
permanently dirty.
"""

import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]

# Extensions that are run directly, so they need a shebang and the exec bit.
EXECUTABLE_SUFFIXES = {".py", ".sh", ".Rscript"}
EXECUTABLE_DIRS = ("bin", "tools/dev")


def git_ls_files():
    result = subprocess.run(
        ["git", "ls-files", "--stage"],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=True,
    )
    entries = {}
    for line in result.stdout.splitlines():
        if not line.strip():
            continue
        meta, path = line.split("\t", 1)
        mode = meta.split()[0]
        entries[path] = mode
    return entries


@pytest.fixture(scope="module")
def tracked():
    return git_ls_files()


def test_scripts_are_executable(tracked):
    """Processes call these by bare name, so a non-executable file fails at run time."""
    offenders = [
        path
        for path, mode in tracked.items()
        if path.startswith(EXECUTABLE_DIRS)
        and Path(path).suffix in EXECUTABLE_SUFFIXES
        and mode != "100755"
    ]
    assert not offenders, (
        "these tracked scripts are not executable in git: "
        + ", ".join(sorted(offenders))
        + "\nfix with: git update-index --chmod=+x <path>"
    )


def test_executable_scripts_have_a_shebang(tracked):
    missing = []
    for path in tracked:
        if not path.startswith(EXECUTABLE_DIRS):
            continue
        if Path(path).suffix not in EXECUTABLE_SUFFIXES:
            continue
        first_line = (REPO / path).read_text(encoding="utf-8").splitlines()[:1]
        if not first_line or not first_line[0].startswith("#!"):
            missing.append(path)
    assert not missing, "missing a shebang: " + ", ".join(sorted(missing))


def test_committed_text_files_use_lf():
    """What git stores must be LF, otherwise a fresh clone starts out dirty.

    This checks the index rather than the working tree: a local checkout may
    legitimately hold CRLF, but the stored blob is what everyone else gets.
    """
    suffixes = {".py", ".nf", ".config", ".sh", ".csv", ".tsv", ".json", ".yml", ".md"}
    result = subprocess.run(
        ["git", "ls-files", "--eol"],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=True,
    )
    offenders = []
    for line in result.stdout.splitlines():
        if not line.strip():
            continue
        fields = line.split("\t")
        path = fields[-1].strip()
        if Path(path).suffix not in suffixes:
            continue
        index_eol = next(
            (token for token in fields[0].split() if token.startswith("i/")), "i/none"
        )
        if index_eol == "i/crlf" or index_eol == "i/mixed":
            offenders.append(path)
    assert not offenders, (
        "these files are stored with CRLF: "
        + ", ".join(sorted(offenders))
        + "\nfix with: git add --renormalize <path>"
    )


def test_no_leftover_neutralization_references():
    """The neutralization stage was removed; nothing should still refer to it."""
    tracked = [
        REPO / path
        for path in git_ls_files()
        if Path(path).suffix in {".nf", ".config", ".json"}
    ]
    offenders = []
    for path in tracked:
        text = path.read_text(encoding="utf-8", errors="replace")
        if "neutralization_score" in text or "NEUTRALIZATION_PREDICTION" in text:
            offenders.append(path.relative_to(REPO).as_posix())
    assert not offenders, "still reference the removed stage: " + ", ".join(sorted(offenders))
