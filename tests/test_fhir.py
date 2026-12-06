"""Tests for bin/phipseq-fhir.py and bin/fhir-validate.py.

The validator is only worth having if it fails on bad input, so most of these
feed it bundles with a specific defect and check that it is reported.
"""

import importlib.util
import json
from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[1]


def load_script(name):
    spec = importlib.util.spec_from_file_location(name.replace("-", "_"), REPO / "bin" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


fhir = load_script("phipseq-fhir")
validate = load_script("fhir-validate")


# --- generating bundles ---

@pytest.fixture
def inputs(tmp_path):
    peptides = pd.DataFrame(
        {
            "id": [1, 2, 3],
            "Organism": ["SARS_spike", "OC43_spike", "HKU1_nsp"],
            "Protein": ["spike", "spike", "nsp"],
            "Prot_Start": [1, 21, 41],
        }
    )
    peptides.to_csv(tmp_path / "peptides.csv", index=False)
    pd.DataFrame(
        {"neg1": [0.1, 0.2, 0.3], "subj1": [9.0, 4.0, 0.5]},
        index=pd.Index([1, 2, 3], name="peptide_id"),
    ).to_csv(tmp_path / "z.csv")
    pd.DataFrame(
        {"neg1": [False, False, False], "subj1": [True, True, False]},
        index=pd.Index([1, 2, 3], name="peptide_id"),
    ).to_csv(tmp_path / "hits.csv")
    scores = tmp_path / "scores"
    scores.mkdir()
    pd.DataFrame({"Species": ["SARS", "OC43"], "subj1": [2, 1]}).to_csv(
        scores / "subj1.scores.csv", index=False
    )
    return tmp_path


def build(tmp_path, *extra):
    out = tmp_path / "fhir"
    code = fhir.main(
        ["--zscore", str(tmp_path / "z.csv"), "--hits", str(tmp_path / "hits.csv"),
         "--peptide-table", str(tmp_path / "peptides.csv"),
         "--virus-score-dir", str(tmp_path / "scores"),
         "--output-dir", str(out), *extra]
    )
    assert code == 0
    return out


def test_one_bundle_per_sample_with_one_patient_and_specimen(inputs):
    out = build(inputs)
    names = sorted(p.name for p in out.glob("*.fhir.json"))
    assert names == ["neg1.fhir.json", "subj1.fhir.json"]
    bundle = json.loads((out / "subj1.fhir.json").read_text(encoding="utf-8"))
    kinds = [e["resource"]["resourceType"] for e in bundle["entry"]]
    assert kinds.count("Patient") == 1
    assert kinds.count("Specimen") == 1


def test_observations_cover_hits_and_virus_scores(inputs):
    out = build(inputs)
    bundle = json.loads((out / "subj1.fhir.json").read_text(encoding="utf-8"))
    observations = [e["resource"] for e in bundle["entry"] if e["resource"]["resourceType"] == "Observation"]
    peptide_obs = [o for o in observations if "valueQuantity" in o]
    virus_obs = [o for o in observations if "valueInteger" in o]
    assert len(peptide_obs) == 2      # two hits for subj1
    assert len(virus_obs) == 2        # two species at or above the minimum score


def test_no_identifying_or_invented_content_without_metadata(inputs):
    out = build(inputs)
    bundle = json.loads((out / "subj1.fhir.json").read_text(encoding="utf-8"))
    kinds = {e["resource"]["resourceType"] for e in bundle["entry"]}
    assert "Practitioner" not in kinds
    assert "Organization" not in kinds
    specimen = next(e["resource"] for e in bundle["entry"] if e["resource"]["resourceType"] == "Specimen")
    assert "collection" not in specimen          # no invented collection time
    assert "receivedTime" not in specimen
    patient = next(e["resource"] for e in bundle["entry"] if e["resource"]["resourceType"] == "Patient")
    assert "name" not in patient                 # no fabricated name
    assert "meta" not in bundle or "profile" not in bundle.get("meta", {})


def test_supplied_metadata_appears(inputs):
    pd.DataFrame([{"id": "lab-1", "name": "Example Laboratory"}]).to_csv(
        inputs / "org.csv", index=False
    )
    pd.DataFrame([{"sample": "subj1", "collected_date_time": "2026-01-02T10:00:00Z"}]).to_csv(
        inputs / "spec.csv", index=False
    )
    out = build(
        inputs,
        "--organization-metadata", str(inputs / "org.csv"),
        "--specimen-metadata", str(inputs / "spec.csv"),
    )
    bundle = json.loads((out / "subj1.fhir.json").read_text(encoding="utf-8"))
    org = next(e["resource"] for e in bundle["entry"] if e["resource"]["resourceType"] == "Organization")
    assert org["name"] == "Example Laboratory"
    specimen = next(e["resource"] for e in bundle["entry"] if e["resource"]["resourceType"] == "Specimen")
    assert specimen["collection"]["collectedDateTime"] == "2026-01-02T10:00:00Z"


def test_generated_bundles_pass_validation(inputs):
    out = build(inputs)
    report = inputs / "report.json"
    code = validate.main([*(str(p) for p in sorted(out.glob("*.json"))), "--report", str(report),
                          "--fail-on-error"])
    assert code == 0, json.loads(report.read_text(encoding="utf-8"))


# --- the validator must fail on bad input ---

def write_bundle(path, bundle):
    path.write_text(json.dumps(bundle), encoding="utf-8")
    return path


def errors_for(tmp_path, bundle):
    path = write_bundle(tmp_path / "b.fhir.json", bundle)
    report = tmp_path / "r.json"
    code = validate.main([str(path), "--report", str(report), "--fail-on-error"])
    data = json.loads(report.read_text(encoding="utf-8"))
    return code, data["bundles"]["b.fhir.json"]["errors"]


def minimal_observation(identifier="o1"):
    return {
        "fullUrl": f"urn:uuid:{identifier}",
        "resource": {
            "resourceType": "Observation",
            "id": identifier,
            "status": "final",
            "code": {"text": "x"},
            "subject": {"reference": "Patient/p1"},
            "valueInteger": 1,
        },
        "request": {"method": "PUT", "url": f"Observation/{identifier}"},
    }


def minimal_patient():
    return {
        "fullUrl": "urn:uuid:p1",
        "resource": {"resourceType": "Patient", "id": "p1"},
        "request": {"method": "PUT", "url": "Patient/p1"},
    }


def test_dangling_reference_is_reported(tmp_path):
    bundle = {
        "resourceType": "Bundle", "type": "transaction", "timestamp": "2026-01-01T00:00:00Z",
        "entry": [minimal_observation()],   # references Patient/p1, which is absent
    }
    code, errors = errors_for(tmp_path, bundle)
    assert code == 1
    assert any("does not resolve" in e for e in errors)


def test_observation_without_a_value_is_reported(tmp_path):
    entry = minimal_observation()
    del entry["resource"]["valueInteger"]
    bundle = {
        "resourceType": "Bundle", "type": "transaction", "timestamp": "2026-01-01T00:00:00Z",
        "entry": [minimal_patient(), entry],
    }
    code, errors = errors_for(tmp_path, bundle)
    assert code == 1
    assert any("has no value" in e for e in errors)


def test_missing_required_element_is_reported(tmp_path):
    entry = minimal_observation()
    del entry["resource"]["status"]
    bundle = {
        "resourceType": "Bundle", "type": "transaction", "timestamp": "2026-01-01T00:00:00Z",
        "entry": [minimal_patient(), entry],
    }
    code, errors = errors_for(tmp_path, bundle)
    assert code == 1
    assert any("missing required element 'status'" in e for e in errors)


def test_request_url_not_matching_the_resource_is_reported(tmp_path):
    entry = minimal_observation()
    entry["request"]["url"] = "Observation/somethingelse"
    bundle = {
        "resourceType": "Bundle", "type": "transaction", "timestamp": "2026-01-01T00:00:00Z",
        "entry": [minimal_patient(), entry],
    }
    code, errors = errors_for(tmp_path, bundle)
    assert code == 1
    assert any("does not match the resource" in e for e in errors)


def test_duplicate_full_urls_are_reported(tmp_path):
    bundle = {
        "resourceType": "Bundle", "type": "transaction", "timestamp": "2026-01-01T00:00:00Z",
        "entry": [minimal_patient(), minimal_observation("o1"), minimal_observation("o1")],
    }
    code, errors = errors_for(tmp_path, bundle)
    assert code == 1
    assert any("appear more than once" in e for e in errors)


def test_unreadable_file_is_reported(tmp_path):
    path = tmp_path / "b.fhir.json"
    path.write_text("{not json", encoding="utf-8")
    report = tmp_path / "r.json"
    code = validate.main([str(path), "--report", str(report), "--fail-on-error"])
    assert code == 1
    data = json.loads(report.read_text(encoding="utf-8"))
    assert any("JSON" in e for e in data["bundles"]["b.fhir.json"]["errors"])


def test_errors_are_reported_without_failing_unless_asked(tmp_path):
    bundle = {"resourceType": "Bundle", "type": "transaction", "entry": [minimal_observation()]}
    path = write_bundle(tmp_path / "b.fhir.json", bundle)
    report = tmp_path / "r.json"
    code = validate.main([str(path), "--report", str(report)])
    assert code == 0
    assert json.loads(report.read_text(encoding="utf-8"))["totals"]["errors"] > 0
