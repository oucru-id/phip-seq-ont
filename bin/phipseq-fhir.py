#!/usr/bin/env python3
"""Build FHIR R4 Bundles from PhIP-Seq z-scores.

One Bundle per sample. By default the output targets base FHIR R4: no national
implementation-guide profiles are asserted unless --fhir-profile-base is given.

All identifying information (organization, practitioner, patient, specimen
collection details) is supplied at runtime through metadata CSVs. Nothing
identifying is built into this file, and no clinical timestamp is invented:
a field that is not supplied is omitted from the resource rather than guessed.
"""

import argparse
import csv
import json
import os
import sys
import uuid
from datetime import datetime, timezone

import pandas as pd

# NOTE: this LOINC code is carried over from the previous implementation for
# output continuity. It has not been verified as the correct code for
# phage-display epitope binding signal -- override with --observation-loinc.
LOINC_EPITOPE_SIGNAL = "94531-1"
SCT_PHIP_SEQ = "708049000"


def log(message):
    print(f"[phipseq-fhir] {message}", file=sys.stderr)


def now_iso():
    """Timestamp for when this report was generated (not a clinical time)."""
    return datetime.now(timezone.utc).isoformat()


def read_metadata(path, key=None):
    """Read a metadata CSV.

    With key=None, return the single data row as a dict, or None.
    With a key column name, return {key_value: row_dict}.
    Blank values are dropped so that absent fields are omitted downstream.
    """
    if not path:
        return {} if key else None
    with open(path, newline="", encoding="utf-8") as handle:
        rows = [
            {k: v.strip() for k, v in row.items() if v is not None and v.strip() != ""}
            for row in csv.DictReader(handle)
        ]
    rows = [row for row in rows if row]
    if key:
        out = {}
        for row in rows:
            if key not in row:
                raise ValueError(f"{path}: every row needs a non-empty '{key}' column")
            out[row[key]] = row
        return out
    if len(rows) > 1:
        raise ValueError(f"{path}: expected at most one data row, found {len(rows)}")
    return rows[0] if rows else None


def profile_meta(profile_base, resource_type):
    if not profile_base:
        return None
    return {"profile": [f"{profile_base.rstrip('/')}/{resource_type}"]}


def with_meta(resource, profile_base):
    meta = profile_meta(profile_base, resource["resourceType"])
    if meta:
        resource["meta"] = meta
    return resource


def identifier(system_base, kind, value, type_coding=None):
    """Build an Identifier, omitting the system when no base is configured."""
    if value in (None, ""):
        return None
    ident = {"value": str(value)}
    if system_base:
        ident["system"] = f"{system_base.rstrip('/')}/{kind}"
    if type_coding:
        ident["type"] = {"coding": [type_coding]}
    return ident


def explicit_identifier(meta, system_base, kind, fallback_value=None):
    """Prefer an explicit system/value pair from metadata, else derive one."""
    if meta.get("identifier_system") and meta.get("identifier_value"):
        return {"system": meta["identifier_system"], "value": meta["identifier_value"]}
    return identifier(system_base, kind, meta.get("identifier_value") or fallback_value)


def human_name(meta):
    if not meta:
        return None
    family, given = meta.get("family"), meta.get("given")
    if not family and not given:
        return None
    name = {"use": "official"}
    if family:
        name["family"] = family
    if given:
        name["given"] = [g.strip() for g in given.split(";") if g.strip()]
    if meta.get("prefix"):
        name["prefix"] = [p.strip() for p in meta["prefix"].split(";") if p.strip()]
    return name


def contact_points(meta):
    telecom = []
    if meta.get("phone"):
        telecom.append({"system": "phone", "value": meta["phone"]})
    if meta.get("email"):
        telecom.append({"system": "email", "value": meta["email"]})
    return telecom


def postal_address(meta):
    fields = {
        "line": meta.get("address_line"),
        "city": meta.get("address_city"),
        "state": meta.get("address_state"),
        "postalCode": meta.get("address_postal_code"),
        "country": meta.get("address_country"),
    }
    address = {k: v for k, v in fields.items() if v}
    if not address:
        return None
    if "line" in address:
        address["line"] = [p.strip() for p in address["line"].split(";") if p.strip()]
    return address


def build_organization(meta, system_base, profile_base):
    if not meta:
        return None
    org = {
        "resourceType": "Organization",
        "id": meta.get("id") or "reporting-organization",
        "active": True,
    }
    ident = explicit_identifier(meta, system_base, "organization")
    if ident:
        org["identifier"] = [ident]
    if meta.get("name"):
        org["name"] = meta["name"]
    telecom = contact_points(meta)
    if telecom:
        org["telecom"] = telecom
    address = postal_address(meta)
    if address:
        org["address"] = [address]
    return with_meta(org, profile_base)


def build_practitioner(meta, system_base, profile_base):
    if not meta:
        return None
    prac = {
        "resourceType": "Practitioner",
        "id": meta.get("id") or "reporting-practitioner",
        "active": True,
    }
    ident = explicit_identifier(meta, system_base, "practitioner")
    if ident:
        prac["identifier"] = [ident]
    name = human_name(meta)
    if name:
        prac["name"] = [name]
    if meta.get("gender"):
        prac["gender"] = meta["gender"]
    if meta.get("birth_date"):
        prac["birthDate"] = meta["birth_date"]
    telecom = contact_points(meta)
    if telecom:
        prac["telecom"] = telecom
    if meta.get("qualification_code"):
        coding = {"code": meta["qualification_code"]}
        if meta.get("qualification_display"):
            coding["display"] = meta["qualification_display"]
        qualification = {"code": {"coding": [coding]}}
        if meta.get("qualification_issuer"):
            qualification["issuer"] = {"display": meta["qualification_issuer"]}
        prac["qualification"] = [qualification]
    return with_meta(prac, profile_base)


def build_practitioner_role(practitioner, organization, profile_base):
    if not practitioner or not organization:
        return None
    role = {
        "resourceType": "PractitionerRole",
        "id": f"{practitioner['id']}-role",
        "active": True,
        "practitioner": {"reference": f"Practitioner/{practitioner['id']}"},
        "organization": {"reference": f"Organization/{organization['id']}"},
    }
    return with_meta(role, profile_base)


def build_patient(sample_id, meta, system_base, profile_base):
    """Minimal and de-identified by default: only what the metadata supplies."""
    meta = meta or {}
    patient = {
        "resourceType": "Patient",
        "id": f"{sample_id}-patient",
        "active": True,
    }
    ident = explicit_identifier(
        meta,
        system_base,
        "mr",
        fallback_value=sample_id,
    )
    if ident:
        ident.setdefault(
            "type",
            {
                "coding": [
                    {
                        "system": "http://terminology.hl7.org/CodeSystem/v2-0203",
                        "code": "MR",
                        "display": "Medical record number",
                    }
                ]
            },
        )
        patient["identifier"] = [ident]
    name = human_name(meta)
    if name:
        patient["name"] = [name]
    if meta.get("gender"):
        patient["gender"] = meta["gender"]
    if meta.get("birth_date"):
        patient["birthDate"] = meta["birth_date"]
    return with_meta(patient, profile_base)


def build_specimen(sample_id, meta, practitioner, system_base, profile_base):
    """Specimen with no invented times: collection details come from metadata."""
    meta = meta or {}
    specimen = {
        "resourceType": "Specimen",
        "id": f"{sample_id}-specimen",
        "status": "available",
        "subject": {"reference": f"Patient/{sample_id}-patient"},
    }
    ident = identifier(system_base, "specimen", f"SPEC-{sample_id}")
    if ident:
        specimen["identifier"] = [ident]
    if meta.get("type_code") or meta.get("type_display"):
        coding = {"system": "http://snomed.info/sct"}
        if meta.get("type_code"):
            coding["code"] = meta["type_code"]
        if meta.get("type_display"):
            coding["display"] = meta["type_display"]
        specimen["type"] = {"coding": [coding]}
    if meta.get("received_time"):
        specimen["receivedTime"] = meta["received_time"]

    collection = {}
    if meta.get("collected_date_time"):
        collection["collectedDateTime"] = meta["collected_date_time"]
    if meta.get("collection_method_code") or meta.get("collection_method_display"):
        coding = {"system": "http://snomed.info/sct"}
        if meta.get("collection_method_code"):
            coding["code"] = meta["collection_method_code"]
        if meta.get("collection_method_display"):
            coding["display"] = meta["collection_method_display"]
        collection["method"] = {"coding": [coding]}
    if meta.get("quantity_value"):
        quantity = {"value": float(meta["quantity_value"]), "system": "http://unitsofmeasure.org"}
        unit = meta.get("quantity_unit")
        if unit:
            quantity["unit"] = unit
            quantity["code"] = unit
        collection["quantity"] = quantity
    collector_id = meta.get("collector_practitioner_id") or (practitioner or {}).get("id")
    if collector_id:
        collection["collector"] = {"reference": f"Practitioner/{collector_id}"}
    if collection:
        specimen["collection"] = collection
    return with_meta(specimen, profile_base)


def performers(organization, practitioner):
    refs = []
    if organization:
        refs.append({"reference": f"Organization/{organization['id']}"})
    if practitioner:
        refs.append({"reference": f"Practitioner/{practitioner['id']}"})
    return refs


def laboratory_category():
    return [
        {
            "coding": [
                {
                    "system": "http://terminology.hl7.org/CodeSystem/observation-category",
                    "code": "laboratory",
                    "display": "Laboratory",
                }
            ]
        }
    ]


def phip_seq_method():
    return {
        "coding": [
            {
                "system": "http://snomed.info/sct",
                "code": SCT_PHIP_SEQ,
                "display": "Phage immunoprecipitation sequencing",
            }
        ]
    }


def build_peptide_observation(
    sample_id,
    peptide_id,
    zscore,
    obs_index,
    is_hit,
    threshold,
    peptide_meta,
    organization,
    practitioner,
    specimen_meta,
    system_base,
    profile_base,
    loinc_code,
    issued,
):
    code, display = ("POS", "Positive") if is_hit else ("NEG", "Negative")
    obs = {
        "resourceType": "Observation",
        "id": f"{sample_id}-obs-{obs_index}",
        "status": "final",
        "category": laboratory_category(),
        "code": {
            "coding": [{"system": "http://loinc.org", "code": loinc_code}],
            "text": "PhIP-Seq viral epitope binding signal",
        },
        "subject": {"reference": f"Patient/{sample_id}-patient"},
        "specimen": {"reference": f"Specimen/{sample_id}-specimen"},
        "issued": issued,
        "valueQuantity": {
            "value": round(float(zscore), 3),
            "unit": "z-score",
            "system": "http://unitsofmeasure.org",
            "code": "{score}",
        },
        "interpretation": [
            {
                "coding": [
                    {
                        "system": "http://terminology.hl7.org/CodeSystem/v3-ObservationInterpretation",
                        "code": code,
                        "display": display,
                    }
                ]
            }
        ],
        "method": phip_seq_method(),
        "note": [
            {"text": f"Peptide {peptide_id}: z-score {float(zscore):.3f} (threshold {threshold})"}
        ],
    }
    # Only assert a clinical time when the specimen collection time is known.
    collected = (specimen_meta or {}).get("collected_date_time")
    if collected:
        obs["effectiveDateTime"] = collected
    perf = performers(organization, practitioner)
    if perf:
        obs["performer"] = perf

    components = []
    for field, comp_code, comp_display, as_int in (
        ("Organism", "epitope-organism", "Epitope source organism", False),
        ("Protein", "epitope-protein", "Epitope source protein", False),
        ("Prot_Start", "epitope-position", "Epitope start position in protein", True),
    ):
        value = (peptide_meta or {}).get(field)
        if value is None or str(value) in ("", "nan", "NaN"):
            continue
        coding = {"code": comp_code, "display": comp_display}
        if system_base:
            coding["system"] = f"{system_base.rstrip('/')}/phipseq"
        component = {"code": {"coding": [coding]}}
        if as_int:
            try:
                component["valueInteger"] = int(float(value))
            except (TypeError, ValueError):
                continue
        else:
            component["valueString"] = str(value)
        components.append(component)
    if components:
        obs["component"] = components
    return with_meta(obs, profile_base)


def build_virus_score_observation(
    sample_id,
    species,
    score,
    obs_index,
    organization,
    practitioner,
    specimen_meta,
    profile_base,
    issued,
):
    obs = {
        "resourceType": "Observation",
        "id": f"{sample_id}-virusscore-{obs_index}",
        "status": "final",
        "category": laboratory_category(),
        "code": {"text": f"PhIP-Seq virus score: {species}"},
        "subject": {"reference": f"Patient/{sample_id}-patient"},
        "specimen": {"reference": f"Specimen/{sample_id}-specimen"},
        "issued": issued,
        "valueInteger": int(score),
        "method": phip_seq_method(),
        "note": [
            {
                "text": (
                    "Non-overlapping enriched peptides attributed to "
                    f"{species}: {int(score)}"
                )
            }
        ],
    }
    collected = (specimen_meta or {}).get("collected_date_time")
    if collected:
        obs["effectiveDateTime"] = collected
    perf = performers(organization, practitioner)
    if perf:
        obs["performer"] = perf
    return with_meta(obs, profile_base)


def entry(resource):
    return {
        "fullUrl": f"urn:uuid:{uuid.uuid4()}",
        "resource": resource,
        "request": {
            "method": "PUT",
            "url": f"{resource['resourceType']}/{resource['id']}",
        },
    }


def load_peptide_lookup(path):
    if not path:
        return {}
    frame = pd.read_csv(path)
    if "id" not in frame.columns:
        raise ValueError(f"{path}: peptide table must have an 'id' column")
    wanted = [c for c in ("Organism", "Protein", "Prot_Start") if c in frame.columns]
    lookup = {}
    for record in frame[["id"] + wanted].to_dict(orient="records"):
        lookup[str(record.pop("id"))] = record
    log(f"loaded metadata for {len(lookup)} peptides")
    return lookup


def read_matrix(path):
    return pd.read_csv(path, index_col=0, compression="infer")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--zscore", required=True, help="Wide z-score CSV: rows = peptide id, columns = sample"
    )
    parser.add_argument(
        "--hits", help="Wide hits CSV of the same shape (truthy = called hit); preferred over thresholding here"
    )
    parser.add_argument(
        "--zscore-threshold",
        type=float,
        default=3.5,
        help="Used for interpretation, and for hit selection when --hits is absent",
    )
    parser.add_argument(
        "--observations",
        choices=("hits", "all"),
        default="hits",
        help="Emit one Observation per hit peptide (default) or per peptide",
    )
    parser.add_argument("--peptide-table", help="CSV with id, Organism, Protein, Prot_Start")
    parser.add_argument("--virus-score-dir", help="Directory of <sample>.scores.csv files")
    parser.add_argument("--virus-score-min", type=int, default=1, help="Minimum virus score to report")
    parser.add_argument("--organization-metadata")
    parser.add_argument("--practitioner-metadata")
    parser.add_argument("--patient-metadata", help="Keyed by a 'sample' column")
    parser.add_argument("--specimen-metadata", help="Keyed by a 'sample' column")
    parser.add_argument(
        "--fhir-profile-base",
        help="Base URL for IG StructureDefinitions; omit for base FHIR R4",
    )
    parser.add_argument(
        "--identifier-system-base",
        help="Base URL for generated identifier systems; omit to emit identifiers without a system",
    )
    parser.add_argument(
        "--observation-loinc",
        default=LOINC_EPITOPE_SIGNAL,
        help="LOINC code for the peptide Observation (see note in this file)",
    )
    parser.add_argument("--pipeline-version", help="Recorded as a Bundle meta tag")
    parser.add_argument("--output-dir", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    os.makedirs(args.output_dir, exist_ok=True)

    organization = build_organization(
        read_metadata(args.organization_metadata),
        args.identifier_system_base,
        args.fhir_profile_base,
    )
    practitioner = build_practitioner(
        read_metadata(args.practitioner_metadata),
        args.identifier_system_base,
        args.fhir_profile_base,
    )
    role = build_practitioner_role(practitioner, organization, args.fhir_profile_base)
    patient_meta = read_metadata(args.patient_metadata, key="sample")
    specimen_meta = read_metadata(args.specimen_metadata, key="sample")
    peptide_lookup = load_peptide_lookup(args.peptide_table)

    zscores = read_matrix(args.zscore)
    hits = read_matrix(args.hits) if args.hits else None
    if hits is not None:
        missing = set(zscores.columns) - set(hits.columns)
        if missing:
            raise ValueError(
                f"--hits is missing sample columns present in --zscore: {sorted(missing)}"
            )
    log(f"z-score matrix: {zscores.shape[0]} peptides x {zscores.shape[1]} samples")

    issued = now_iso()
    written = 0
    for sample_id in zscores.columns:
        meta = {"lastUpdated": issued}
        if args.fhir_profile_base:
            meta["profile"] = [f"{args.fhir_profile_base.rstrip('/')}/Bundle"]
        if args.pipeline_version:
            meta["tag"] = [{"code": "phip-seq-ont", "display": args.pipeline_version}]
        bundle = {
            "resourceType": "Bundle",
            "id": str(uuid.uuid4()),
            "meta": meta,
            "type": "transaction",
            "timestamp": issued,
            "entry": [],
        }

        this_specimen_meta = specimen_meta.get(sample_id, {})
        for resource in (
            organization,
            practitioner,
            role,
            build_patient(
                sample_id,
                patient_meta.get(sample_id),
                args.identifier_system_base,
                args.fhir_profile_base,
            ),
            build_specimen(
                sample_id,
                this_specimen_meta,
                practitioner,
                args.identifier_system_base,
                args.fhir_profile_base,
            ),
        ):
            if resource:
                bundle["entry"].append(entry(resource))

        column = zscores[sample_id].dropna()
        if hits is not None:
            hit_flags = hits[sample_id].reindex(column.index).fillna(False).astype(bool)
        else:
            hit_flags = column >= args.zscore_threshold
        selected = column if args.observations == "all" else column[hit_flags]

        for obs_index, (peptide_id, zscore) in enumerate(selected.items(), start=1):
            bundle["entry"].append(
                entry(
                    build_peptide_observation(
                        sample_id,
                        peptide_id,
                        zscore,
                        obs_index,
                        bool(hit_flags.get(peptide_id, False)),
                        args.zscore_threshold,
                        peptide_lookup.get(str(peptide_id)),
                        organization,
                        practitioner,
                        this_specimen_meta,
                        args.identifier_system_base,
                        args.fhir_profile_base,
                        args.observation_loinc,
                        issued,
                    )
                )
            )

        virus_obs = 0
        if args.virus_score_dir:
            score_file = os.path.join(args.virus_score_dir, f"{sample_id}.scores.csv")
            if os.path.isfile(score_file):
                scores = pd.read_csv(score_file)
                if scores.shape[1] < 2:
                    raise ValueError(
                        f"{score_file}: expected at least two columns (species, score)"
                    )
                for _, row in scores.iterrows():
                    value = row.iloc[1]
                    if pd.isna(value) or int(value) < args.virus_score_min:
                        continue
                    virus_obs += 1
                    bundle["entry"].append(
                        entry(
                            build_virus_score_observation(
                                sample_id,
                                str(row.iloc[0]),
                                int(value),
                                virus_obs,
                                organization,
                                practitioner,
                                this_specimen_meta,
                                args.fhir_profile_base,
                                issued,
                            )
                        )
                    )
            else:
                log(f"no virus score file for sample {sample_id}; skipping those observations")

        out_path = os.path.join(args.output_dir, f"{sample_id}.fhir.json")
        with open(out_path, "w", encoding="utf-8") as handle:
            json.dump(bundle, handle, indent=2)
        written += 1
        log(
            f"{sample_id}: {len(selected)} peptide + {virus_obs} virus-score "
            f"observations -> {os.path.basename(out_path)}"
        )

    log(f"wrote {written} bundles")
    return 0


if __name__ == "__main__":
    sys.exit(main())
