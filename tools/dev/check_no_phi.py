#!/usr/bin/env python3
"""Fail if tracked files look like they contain personal data.

The pre-refactor FHIR generator hardcoded a real practitioner's name, national
identity number, date of birth, phone number, e-mail address and licence
number, plus a facility address. This guard exists so that cannot come back
unnoticed. It is deliberately noisy rather than clever: a false positive costs
one narrow exemption, a false negative publishes someone's identity.

In this codebase, names and contact details must only ever arrive at run time
from a metadata CSV, so a *literal* contact value or birth date in source is by
definition a mistake. Building a FHIR ContactPoint whose value comes from
metadata is fine, and is exempted per rule.

Run directly, or via pre-commit:
    python3 tools/dev/check_no_phi.py [path ...]
"""

import re
import subprocess
import sys
from pathlib import Path

# Files that legitimately describe these fields without containing values.
ALLOWED_PATHS = {
    ".gitleaks.toml",
    ".pre-commit-config.yaml",
    "tools/dev/check_no_phi.py",
    "assets/metadata_templates/README.md",
}
ALLOWED_PREFIXES = ("docs/", "tests/")
TEXT_SUFFIXES = {
    ".py", ".nf", ".config", ".sh", ".R", ".Rscript", ".csv", ".tsv",
    ".json", ".yaml", ".yml", ".md", ".txt", ".html", ".tpl",
}

# A value read out of a metadata mapping, rather than written in the source.
FROM_METADATA = re.compile(r"""meta(?:\.get\(|\[)|row(?:\.get\(|\[)|args\.""")

# Generic FHIR display strings that happen to be upper case.
FHIR_VOCABULARY = re.compile(
    r"""\b(?:POS|NEG|MR|SPEC|LOINC|SNOMED|PHIP|SEQ|ONT|CSV|FHIR|UCUM|NAA)\b"""
)

# (label, pattern, exemption applied to the whole line)
PATTERNS = [
    (
        "16-digit national identity number (NIK)",
        re.compile(r"""["'][0-9]{16}["']"""),
        None,
    ),
    (
        "hardcoded telecom entry",
        re.compile(r"""["']system["']\s*:\s*["'](?:phone|email|sms|fax)["']"""),
        FROM_METADATA,
    ),
    (
        "phone number",
        re.compile(r"""["'](?:\+?62|0)[\s\-()]*[0-9][0-9\s().-]{6,}["']"""),
        None,
    ),
    (
        "e-mail address",
        re.compile(
            r"""[a-zA-Z0-9._%+-]+@(?!example\.(?:com|org)|users\.noreply\.github\.com)"""
            r"""[a-zA-Z0-9.-]+\.[a-zA-Z]{2,}"""
        ),
        None,
    ),
    (
        "literal birth date",
        re.compile(
            r"""(?i)["']?(?:birth_?date|date_?of_?birth|dob)["']?\s*[:=]\s*["'][0-9]{4}-[0-9]{2}-[0-9]{2}["']"""
        ),
        None,
    ),
    (
        "practitioner licence/registration number",
        re.compile(
            r"""(?i)\b(?:str|sip|licence|license)[_-]?(?:number|no|num)?\s*[:=]\s*["'][A-Za-z0-9./-]{6,}["']"""
        ),
        FROM_METADATA,
    ),
    (
        "all-caps personal name in a display field",
        re.compile(
            r"""["'](?:display|family|given|name)["']\s*:\s*["'][A-Z][A-Z]+(?:\s+[A-Z]+){1,4}["']"""
        ),
        FHIR_VOCABULARY,
    ),
    (
        "street address literal",
        re.compile(r"""(?i)["'](?:jl\.?|jalan|street|rt\s?0|rw\s?0)\s[^"']{5,}["']"""),
        None,
    ),
]


def tracked_files():
    result = subprocess.run(
        ["git", "ls-files"], capture_output=True, text=True, check=True
    )
    return [Path(line) for line in result.stdout.splitlines() if line]


def is_checkable(path):
    posix = path.as_posix()
    if posix in ALLOWED_PATHS or posix.startswith(ALLOWED_PREFIXES):
        return False
    return path.suffix in TEXT_SUFFIXES


def scan(path):
    findings = []
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError as error:
        print(f"warning: could not read {path}: {error}", file=sys.stderr)
        return findings
    for lineno, line in enumerate(text.splitlines(), start=1):
        for label, pattern, exemption in PATTERNS:
            match = pattern.search(line)
            if not match:
                continue
            if exemption is not None and exemption.search(line):
                continue
            findings.append((lineno, label, match.group(0)[:40]))
    return findings


def main(argv):
    explicit = [Path(a) for a in argv[1:]]
    paths = explicit or tracked_files()
    checked = 0
    failures = 0
    for path in paths:
        if not path.is_file():
            continue
        # An explicitly named path is always scanned, so the guard can be
        # pointed at a file before it is added to the repository.
        if not explicit and not is_checkable(path):
            continue
        checked += 1
        for lineno, label, excerpt in scan(path):
            failures += 1
            print(f"{path}:{lineno}: possible {label}: {excerpt!r}")
    if failures:
        print(
            f"\n{failures} possible personal-data finding(s).\n"
            "Move real values into a metadata CSV outside the repository, or add a\n"
            "narrow exemption to tools/dev/check_no_phi.py if this is a false positive.",
            file=sys.stderr,
        )
        return 1
    print(f"check_no_phi: no personal data found in {checked} file(s)")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
