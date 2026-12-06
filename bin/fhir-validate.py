#!/usr/bin/env python3
"""Check the FHIR bundles before anybody tries to load them.

A bundle that a server rejects halfway through is worse than one that was
never produced, so this runs over everything the pipeline wrote and reports
what is wrong with it. The checks are structural and need no network:

  - the file is JSON and is a Bundle
  - every entry has a resourceType and an id
  - a transaction entry has a request method and url, and the url matches the
    resource it carries
  - every internal reference resolves to a resource in the same bundle, which
    is what a transaction bundle needs to be loadable in one go
  - Observations carry a status, a code, a subject and a value
  - fullUrl values are unique

None of this replaces profile validation against an implementation guide. For
that, pass --validator-jar with the official HL7 validator, which this will
then run as well; it is a separate step because it needs a JVM, a few hundred
megabytes of definitions, and usually network access on first use.
"""

import argparse
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

# Elements FHIR R4 requires on these resource types.
REQUIRED = {
    "Observation": ["status", "code", "subject"],
    "Patient": [],
    "Specimen": ["subject"],
    "Organization": [],
    "Practitioner": [],
    "PractitionerRole": [],
    "DiagnosticReport": ["status", "code", "subject"],
}
VALUE_FIELDS = (
    "valueQuantity", "valueInteger", "valueString", "valueBoolean",
    "valueCodeableConcept", "valueRange", "valueRatio", "valueTime",
    "valueDateTime", "valuePeriod", "valueSampledData", "component",
)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("bundles", nargs="+", help="Bundle JSON files")
    parser.add_argument("--report", required=True, help="Where the JSON report is written")
    parser.add_argument(
        "--validator-jar",
        help="Optional path to the HL7 FHIR validator jar, for profile validation",
    )
    parser.add_argument("--fhir-version", default="4.0.1", help="Passed to the HL7 validator")
    parser.add_argument(
        "--implementation-guide",
        help="Implementation guide for the HL7 validator, for example hl7.fhir.uv.genomics-reporting#3.0.0",
    )
    parser.add_argument(
        "--fail-on-error",
        action="store_true",
        help="Exit non-zero when a bundle has errors, instead of only reporting them",
    )
    return parser.parse_args(argv)


def collect_references(node, found):
    if isinstance(node, dict):
        for key, value in node.items():
            if key == "reference" and isinstance(value, str):
                found.add(value)
            else:
                collect_references(value, found)
    elif isinstance(node, list):
        for item in node:
            collect_references(item, found)


def check_bundle(path):
    """Return (errors, warnings, summary) for one bundle."""
    errors, warnings = [], []
    try:
        bundle = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        return [f"could not be read as JSON: {error}"], [], {}

    if bundle.get("resourceType") != "Bundle":
        errors.append(f"resourceType is {bundle.get('resourceType')!r}, expected 'Bundle'")
    bundle_type = bundle.get("type")
    if not bundle_type:
        errors.append("the bundle has no type")

    entries = bundle.get("entry") or []
    if not entries:
        errors.append("the bundle has no entries")

    present, kinds, full_urls = set(), Counter(), Counter()
    for index, entry in enumerate(entries):
        resource = entry.get("resource")
        where = f"entry[{index}]"
        if not isinstance(resource, dict):
            errors.append(f"{where} has no resource")
            continue

        kind = resource.get("resourceType")
        identifier = resource.get("id")
        if not kind:
            errors.append(f"{where} resource has no resourceType")
            continue
        kinds[kind] += 1
        if not identifier:
            errors.append(f"{where} {kind} has no id")
        else:
            present.add(f"{kind}/{identifier}")

        if entry.get("fullUrl"):
            full_urls[entry["fullUrl"]] += 1

        for field in REQUIRED.get(kind, []):
            if field not in resource:
                errors.append(f"{where} {kind}/{identifier} is missing required element '{field}'")

        if kind == "Observation" and not any(f in resource for f in VALUE_FIELDS):
            errors.append(
                f"{where} Observation/{identifier} has no value; an Observation needs a "
                f"value, a component or dataAbsentReason"
            )

        if bundle_type == "transaction":
            request = entry.get("request") or {}
            method, url = request.get("method"), request.get("url")
            if not method or not url:
                errors.append(f"{where} is in a transaction bundle but has no request method or url")
            elif identifier and method in ("PUT",) and url != f"{kind}/{identifier}":
                errors.append(
                    f"{where} request url {url!r} does not match the resource it carries "
                    f"({kind}/{identifier})"
                )

    duplicated = [url for url, count in full_urls.items() if count > 1]
    if duplicated:
        errors.append(f"{len(duplicated)} fullUrl value(s) appear more than once")

    referenced = set()
    collect_references(entries, referenced)
    dangling = sorted(r for r in referenced if "/" in r and not r.startswith(("http", "urn:")) and r not in present)
    for reference in dangling[:20]:
        errors.append(f"reference {reference!r} does not resolve inside the bundle")
    if len(dangling) > 20:
        errors.append(f"and {len(dangling) - 20} more unresolved reference(s)")

    if bundle_type == "transaction" and not bundle.get("timestamp"):
        warnings.append("the bundle has no timestamp")

    summary = {
        "entries": len(entries),
        "resources": dict(kinds),
        "references": len(referenced),
        "type": bundle_type,
    }
    return errors, warnings, summary


def run_hl7_validator(args, bundles):
    command = ["java", "-jar", args.validator_jar, "-version", args.fhir_version]
    if args.implementation_guide:
        command += ["-ig", args.implementation_guide]
    command += [str(b) for b in bundles]
    print(f"[fhir-validate] running the HL7 validator over {len(bundles)} bundle(s)")
    try:
        finished = subprocess.run(command, capture_output=True, text=True, check=False)
    except OSError as error:
        return {"ran": False, "reason": str(error)}
    tail = (finished.stdout or "")[-4000:]
    return {
        "ran": True,
        "exit_status": finished.returncode,
        "output_tail": tail,
        "stderr_tail": (finished.stderr or "")[-2000:],
    }


def main(argv=None):
    args = parse_args(argv)
    report = {"bundles": {}, "totals": {}}
    total_errors = total_warnings = 0

    for name in sorted(args.bundles):
        errors, warnings, summary = check_bundle(name)
        total_errors += len(errors)
        total_warnings += len(warnings)
        report["bundles"][Path(name).name] = {
            "summary": summary,
            "errors": errors,
            "warnings": warnings,
        }
        status = "ok" if not errors else f"{len(errors)} error(s)"
        resources = ", ".join(f"{k} {v}" for k, v in sorted(summary.get("resources", {}).items()))
        print(f"[fhir-validate] {Path(name).name}: {status}; {resources}")
        for problem in errors[:5]:
            print(f"    error: {problem}", file=sys.stderr)
        for problem in warnings[:3]:
            print(f"    warning: {problem}", file=sys.stderr)

    report["totals"] = {
        "bundles": len(args.bundles),
        "errors": total_errors,
        "warnings": total_warnings,
    }

    if args.validator_jar:
        report["hl7_validator"] = run_hl7_validator(args, args.bundles)

    Path(args.report).write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(
        f"[fhir-validate] {len(args.bundles)} bundle(s): {total_errors} error(s), "
        f"{total_warnings} warning(s) -> {args.report}"
    )

    if total_errors and args.fail_on_error:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
