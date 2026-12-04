# FHIR metadata templates

These files are **header-only on purpose**. They document the columns that
`bin/phipseq-fhir.py` understands. Fill in copies of them outside the
repository and pass the copies at run time:

```
--fhir_organization_metadata /secure/path/organization_metadata.csv
--fhir_practitioner_metadata /secure/path/practitioner_metadata.csv
--fhir_patient_metadata      /secure/path/patient_metadata.csv
--fhir_specimen_metadata     /secure/path/specimen_metadata.csv
```

Rules the generator follows:

- **A column you leave out, or leave blank, is omitted from the FHIR resource.**
  Nothing is invented — in particular there is no default practitioner, no
  default organization, and no guessed specimen collection time.
- `patient_metadata.csv` and `specimen_metadata.csv` are keyed by `sample`,
  which must match the sample IDs used by the pipeline.
- `given` and `prefix` and `address_line` accept several values separated by
  semicolons (`;`).
- Supply `identifier_system` together with `identifier_value` to control the
  identifier namespace exactly; otherwise `--identifier_system_base` is used,
  and if that is unset the identifier is emitted without a system.

**Never commit filled-in copies of these files.** They contain personal data.
`.gitignore` and `tools/dev/check_no_phi.py` are set up to catch that, but the
first line of defence is keeping real values outside the working tree.
