# Serovar Detector - Galaxy tool wrapper

Developed by the Norwegian Veterinary Institute.

Galaxy wrapper for Serovar Detector 1.1.7, a Snakemake
pipeline for molecular serotyping of Actinobacillus
pleuropneumoniae.

Upstream:
https://github.com/KasperThystrup/serovar_detector

## Analytical methods

- Paired-end sequencing reads: KMA.
- Genome assemblies: BLASTn.
- Capsule-gene profiling and serovar prediction:
  upstream R summarization workflow.

## Supported inputs

1. Two paired-end FASTQ datasets.
2. A Galaxy paired FASTQ collection.
3. A list:paired FASTQ collection.
4. A single genome assembly.
5. A list of genome assemblies.
6. Matching paired reads and assembly.
7. Mixed collections of reads and assemblies.

Both compressed and uncompressed FASTQ inputs are
supported.

## Outputs

- serovars.tsv: predicted serovars and matching or
  partially matching capsule genes.
- Run log: dependency checks and workflow execution
  messages.

Dry-run mode produces only the run log.

The literal result "No serovars" represents a valid
upstream no-hit outcome.

## Requirements

The wrapper declares 17 version-pinned Conda requirements.

Galaxy manages the software environment. The upstream
pipeline runs with -c to disable nested Conda environment
creation by Snakemake.

The capsule-gene reference database is supplied by the
Serovar Detector package. An optional custom reference
FASTA can also be provided.

## Upstream compatibility workarounds

### Job-local package copy

Serovar Detector 1.1.7 writes database files and KMA
indexes inside its installed Python package directory.

The wrapper creates a job-local package copy to avoid
modifying shared Conda installations and to isolate jobs.

### Database staging

The reference FASTA is staged under a different basename
to avoid a cyclic database-copy dependency in Snakemake.

### Numeric threshold

Upstream version 1.1.7 parses explicitly supplied
threshold values as strings.

The wrapper converts the threshold to float by applying
a targeted correction to the job-local copy of cli.py.

The installed Conda package is never modified.

### Input staging

Paired reads are normalized to the upstream filename
convention: SAMPLE_R1.fastq.gz and SAMPLE_R2.fastq.gz.

Collection identifiers are sanitized before staging.
Matching identifiers associate reads and assemblies in
mixed collections.

### Error handling

The installed upstream CLI returns a nonzero exit code
when Snakemake fails.

The wrapper also verifies that the expected serovar
output exists and is non-empty for full workflow runs.

## Validation

The analytical implementation passed 13 private Planemo
functional tests on macOS x86_64 using Galaxy release_26.1.

The private validation suite covered all seven input
modes, KMA, BLASTn, compressed and uncompressed FASTQ,
dry-run mode, a custom reference and execution with a
non-default threshold.

Private sequencing datasets are not distributed here.

Functional testing does not constitute independent
biological validation of serovar prediction accuracy.

## Citation

Angen O, Karstensen KT, Vilaro A, et al.
Serotyping of Actinobacillus pleuropneumoniae based on
whole genome sequencing: validation of a bioinformatic tool.
Microbial Genomics. 2025;11(7):001434.

https://doi.org/10.1099/mgen.0.001434

## License

Galaxy wrapper:
Copyright 2026 Norwegian Veterinary Institute.
Apache License, Version 2.0. See LICENSE and NOTICE.

Upstream Serovar Detector:
MIT License.

Test-data redistribution rights must be established
separately from the software license.
