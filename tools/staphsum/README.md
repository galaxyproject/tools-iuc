# StaphSum — 2026 pipeline

Developed by the **Norwegian Veterinary Institute**
(Veterinrinstituttet).

StaphSum combines the results of AMRFinderPlus, spaTyper,
AgrVATE and SCCmec into one Excel workbook.

## Workbook

The workbook contains six worksheets:

1. Summary — 52 columns, one row per isolate
2. AMRFinderPlus — original output
3. spaTyper — original output
4. AgrVATE — original output
5. SCCmec — original output
6. Tool Versions — software and reference provenance

## Approved 2026 versions

| Tool | Version | Database/reference |
|---|---|---|
| AMRFinderPlus | 4.2.7 | V4.2-2026-05-15.1 |
| SCCmec | 1.2.0 | Target/region schemas 1.2.0 |
| AgrVATE | 1.0.2 | Separate DB version not verified |
| spaTyper | 0.3.3 | Ridom references; NVI commit 2e69302 |
| StaphSum engine | 0.4.1 | Not applicable |
| Galaxy wrapper | 0.4.2 | Not applicable |

The spaTyper reference commit date is 2026-06-05.
This is a local NVI Git commit date, not the Ridom
database release date.

The software versions are recorded manually for the
fixed 2026 pipeline. If source TSVs contain versions,
StaphSum compares them against this configuration.

## Requirements

Python 3.11 and its standard library.
Galaxy with XLSX datatype support.

No third-party Python libraries are required.

## Galaxy workflow

Connect the original assembly FASTA and the four
upstream tool results to StaphSum.

The original FASTA dataset name is used as Sample ID.

Each workflow invocation generates one workbook
containing one sample row.

## Local testing

```bash
python3 -m py_compile staph_typing_summary.py
python3 -m unittest discover -s tests -v
bash scripts/verify_package.sh
```

## Galaxy / ToolShed validation

```bash
planemo lint --fail_level error staphsum.xml
planemo shed_lint --tools --fail_level error .
planemo test --engine docker_galaxy staphsum.xml
```

No citations are embedded in staphsum.xml.

Planemo may report a noncritical missing-citations warning.

## Publication

GitHub:
https://github.com/NorwegianVeterinaryInstitute/StaphSum

ToolShed owner for this proposed contribution: iuc


Do not publish real genomic samples, confidential
metadata or API credentials with the tool.

Gene detections must not be interpreted as
phenotypic antimicrobial susceptibility results.



## License

Copyright (c) 2026 Norwegian Veterinary Institute.

StaphSum is distributed under the MIT License.
See LICENSE for details.
